# Nernst–Planck–Poisson system is assembled with VoronoiFVM.jl and the solution is computed
# over a time interval.
# The VoronoiFVM callbacks are defined on single edges and nodes and therefore do not depend on the
# spatial dimension.
#
# The unknowns, calculated at each node are:
# - the pore-water concentrations cᵢ (mol m⁻³) of the N species
# - electric potential φ (V), stored as unknowns 1...N and N+1.
#
# Equations, per unit bulk volume:
#     n ∂cᵢ/∂t + ∇·Jᵢ + rᵢ = 0,    Jᵢ = −(Dᵢ* I + D_D,ᵢ) ∇cᵢ − Dᵢ* zᵢ cᵢ ∇ψ + q cᵢ,
#     Dᵢ* = n τ Dᵢ,  ψ = F φ / (R T)
# where D_D,ᵢ is the mechanical dispersion tensor, with the longitudinal coefficient
# D_D^L = α_L |q| and the transverse coefficient D_D,ᵢ^T. In one dimension, only D_D^L applies.
# In two dimensions, the tensor of each triangle is projected onto its edges (see
# `edge_dispersion`).
# where rᵢ is the rate of the built-in reactions (e.g., r_H = r_OH for water dissociation),
# q is the water flux, i.e., the sum of the Darcy flux −K_h ∇h (pressure-driven flow) and of
# the electroosmotic flow −k_eo ∇φ, and D_D^L the longitudinal mechanical dispersion coefficient.
# Both dispersion models give a coefficient proportional to |q|: α_L is the longitudinal
# dispersivity of `Dispersivity` and half the grain diameter of `CompoundSpecific`. The
# mechanical dispersion acts on the concentration gradient only.
# Each cell is assigned the properties of the medium (n, Dᵢ*, α_L, ε_eff) from those set to 
# the corresponding domain. 
# In two dimensions, the water flux of each triangle is the sum of the Darcy flux, constant in
# time, and of the electroosmotic flow (src/physics/waterflow2d.jl); the water flux along an edge
# is its projection onto the edge, which equals the discrete flux of the flow equation, so that the
# water balance of each control volume is exact.
# In one dimension, the water flux is uniform, and is the sum of a constant Darcy flux q_D and
# of the electroosmotic flow q_eo = Σₑ wₑ (φₑ − φₑ₊₁), where the sum runs over the cells and
# φₑ, φₑ₊₁ are the potentials at the ends of cell e. In a uniform medium, wₑ = k_eo / L, and
# q_eo is the mean of −k_eo ∂φ/∂x over the column (Masi et al., 2017); the weights of
# layered media are derived in `_water_flow` (src/models/model1d.jl).
# At a boundary of area A with an electrode compartment (well-mixed solution of volume V), the
# boundary nodes represent the compartment:
#     (V/A) ∂cᵢ/∂t + Jᵢ·ν + (Q/A + q_out) cᵢ = (Q/A + q_in) cᵢ,ₛ + Rᵢ / A
# with ν the outward normal of the compartment toward the porous medium, Q the rate at which a
# solution of concentrations cᵢ,ₛ is supplied (deionised water by default), q_out ≥ 0 the mean water
# flux into the compartment, which overflows, q_in ≥ 0 the mean water flux out of the compartment,
# which is refilled with the supplied solution, and Rᵢ the production by electrolysis. Rᵢ is computed 
# from the applied current density or, at a fixed potential, from the computed current.
# In two dimensions, all nodes along the compartment boundary have the same concentrations
# as the compartment (see `compartment_equations!`).
# At a solid electrode, the current is transferred across the boundary by pore-water ions
# or by water electrolysis. The corresponding species fluxes are determined from the
# computed current (see `electrode_fluxes!`).
# At an inflow or outflow boundary, the solutes cross the boundary with the water only,
# J·ν = q_out c − q_in c_in, with q_out ≥ 0 and q_in ≥ 0 the water fluxes out of and into the
# domain and c_in the concentrations of the inflowing water (zero at an outflow boundary).
# A no-flux boundary is impermeable to the solutes. The electric current across these
# boundaries is zero. If no boundary fixes the potential, φ = 0 is imposed at a single
# reference node.
# One of the following equations is solved for the potential:
#     −∇·((ε_eff / F) ∇φ) = n Σᵢ zᵢ cᵢ          Poisson equation divided by F
#     ∇·(Σᵢ zᵢ Jᵢ) = 0                         charge conservation divided by F
#     −∇·(∇φ) = 0                              Laplace equation (uniform conductivity)
# The formulation is selected at run time by a field of the callback data, so that all
# formulations share the compiled code of the time integration.
# At steady state (`solve_steady`), the storage terms vanish. With the Electroneutrality
# formulation, the charge conservation of the nodes whose concentrations are computed is then
# replaced by local electroneutrality, Σᵢ zᵢ cᵢ = 0.

# Integer codes identifying the electric-potential formulations in NPPData.
const POISSON = 1
const ELECTRONEUTRALITY = 2
const LAPLACE = 3

formulation_code(::Poisson) = POISSON
formulation_code(::Electroneutrality) = ELECTRONEUTRALITY
formulation_code(::Laplace) = LAPLACE

# Integer codes identifying the boundary-condition types in NPPData
const FIXED_BOUNDARY = 1          # Reservoir: fixed species concentrations
const COMPARTMENT_BOUNDARY = 2    # Compartment: well-mixed electrode compartment
const ADVECTIVE_BOUNDARY = 3      # Inflow or Outflow: advective solute transport
const CLOSED_BOUNDARY = 4         # NoFlux: impermeable to solute transport; Electrode, see `electrode_fluxes!`

boundary_type(::Reservoir) = FIXED_BOUNDARY
boundary_type(::Compartment) = COMPARTMENT_BOUNDARY
boundary_type(::Union{Inflow,Outflow}) = ADVECTIVE_BOUNDARY
boundary_type(::Union{Electrode,NoFlux}) = CLOSED_BOUNDARY

"Parameters of the transport problem that are passed to the VoronoiFVM callback functions."
struct NPPData
    nspecies::Int
    formulation::Int            # POISSON, ELECTRONEUTRALITY or LAPLACE
    # Properties of the medium, per domain (cell region)
    porosity::Vector{Float64}
    Deff::Matrix{Float64}       # n τ D (m² s⁻¹), species × domain
    dispersivity::Vector{Float64}   # α_L (m), with D_D^L = α_L |q| (see `longitudinal_dispersivity`)
    ε_F::Vector{Float64}        # ε_eff / F (mol V⁻¹ m⁻¹)
    z::Vector{Float64}
    f_RT::Float64               # F / (R T) (V⁻¹)
    cell_region::Vector{Int}    # domain of each cell
    # Boundary conditions, per boundary region
    boundary::Vector{Int}           # FIXED_BOUNDARY, COMPARTMENT_BOUNDARY, ADVECTIVE_BOUNDARY or CLOSED_BOUNDARY
    bvalues::Matrix{Float64}        # boundary values (unknown × boundary region), see TransportProblem
    fixed_potential::Vector{Bool}   # potential (true) or current density (false)
    # Electrode compartments, with A the area of the boundary
    depth::Vector{Float64}          # volume per unit area V/A (m)
    flushing::Vector{Float64}       # supply rate per unit area Q/A (m s⁻¹)
    production::Matrix{Float64}     # production by electrolysis R/A (mol m⁻² s⁻¹), species × region
    electrode_current::Vector{Bool} # production from the computed current
    compartments::Vector{Vector{Int}}   # nodes of each compartment, empty for the other boundaries
    # Nodes of each electrode with an applied current in two dimensions, empty for the other boundaries.
    # The potential of these electrodes is uniform.
    electrodes::Vector{Vector{Int}}
    # Solid electrodes
    solid_electrodes::Vector{Vector{Int}}   # nodes of each electrode, empty for the other boundaries
    electrolysis::Vector{Bool}      # current across the surface by water electrolysis
    reference::Int                  # node at which φ = 0 is imposed (0 if a boundary fixes φ)
    # Water flux, set by the flow solution of the model (zero until then). One dimension:
    q_darcy::Base.RefValue{Float64} # Darcy flux (m s⁻¹), constant in time
    eo_weights::Vector{Float64}     # per cell: q_eo = Σₑ wₑ (φₑ − φₑ₊₁) (m V⁻¹ s⁻¹)
    q_water::Base.RefValue{Float64} # water flux q (m s⁻¹), see `update_water_flux!`
    # Two dimensions (empty in one dimension):
    flow::Base.RefValue{Union{WaterFlow2D,Nothing}}     # solution of the flow (nothing until then)
    q_elements::Matrix{Float64}     # water flux of each triangle (m s⁻¹), 2 × cells
    boundary_flux::Matrix{Float64}  # water flux out of the model (m s⁻¹), boundary region × node
    transverse::Matrix{Float64}     # transverse dispersion coefficient D_D^T (m² s⁻¹), species × cells
    D::Vector{Float64}              # aqueous diffusion coefficient of each species (m² s⁻¹)
    dispersion::Vector{Union{DispersionModel,Nothing}}  # dispersion model of each domain
    iH::Int                         # indices of H+ and OH- (0 if absent)
    iOH::Int
    # Ionic product of water K_w = c_H c_OH at each node (mol² m⁻⁶), empty if H+ and OH- are not at
    # equilibrium during transport
    water_Kw::Vector{Float64}
    # Steady state (see `solve_steady`): nodes at which local electroneutrality replaces the
    # charge balance; empty in the transient problem
    electroneutral::Vector{Bool}
end

# Electroosmotic flow q_eo = Σₑ wₑ (φₑ − φₑ₊₁) from the potentials of the state `u`
# (unknowns × nodes)
function electroosmotic_flux(d::NPPData, u::AbstractMatrix)
    q = 0.0
    for (e, w) in enumerate(d.eo_weights)
        iszero(w) || (q += w * (u[end, e] - u[end, e + 1]))
    end
    return q
end

# Water flux q: sum of the Darcy flux and of the electroosmotic flow
water_flux(d::NPPData, u::AbstractMatrix) = d.q_darcy[] + electroosmotic_flux(d, u)

"""
    update_water_flux!(data, u)

Update the water flux stored in the callback data for the state `u`, given as a matrix with
one row per unknown and one column per node, or as the corresponding vector. The water flux
is the sum of the Darcy flux, which is constant, and of the electroosmotic flow. In one dimension,
the electroosmotic flow is computed from the potential differences across the cells; in a uniform
medium, it depends only on the potentials of the two boundary nodes. In two dimensions, it is
computed from the balance of the control volumes, and the transverse dispersion coefficients are
updated with the water flux. The water flux is held constant over each time step and updated at the
end of the step (see [`solve_transport`](@ref)).
"""
function update_water_flux!(d::NPPData, u::AbstractMatrix)
    if isempty(d.q_elements)
        d.q_water[] = water_flux(d, u)
    elseif has_electroosmosis(d)
        set_water_flux!(d, d.flow[], u)
    end
    return d
end

update_water_flux!(d::NPPData, u::AbstractVector) = update_water_flux!(d, reshape(u, d.nspecies + 1, :))

# Whether the water flux of a two-dimensional model includes electroosmosis
has_electroosmosis(d::NPPData) = d.flow[] !== nothing && d.flow[].electroosmosis !== nothing

# Whether the electroosmotic flow depends on the potential computed inside the model. In a uniform
# column (equal weights), it depends only on the potentials of the boundaries, which may be fixed.
function electroosmosis_varies(d::NPPData)
    w = d.eo_weights
    return has_electroosmosis(d) || (any(!iszero, w) && !(all(d.fixed_potential) && allequal(w)))
end

# Set the water flux of each triangle and at the boundaries of a two-dimensional model for the
# state `u`, and the transverse dispersion coefficients
function set_water_flux!(d::NPPData, flow::WaterFlow2D, u::AbstractMatrix)
    d.q_elements .= flow.darcy
    d.boundary_flux .= flow.boundary_flux
    if flow.electroosmosis !== nothing
        eo = _electroosmotic_flow(flow, u[end, :])
        d.q_elements .+= eo.flux
        d.boundary_flux .+= eo.boundary_flux
    end
    # Water can enter a compartment through a part of its boundary and leave it through another
    # part; the overflow is computed from the mean flux
    for (ireg, nodes) in enumerate(d.compartments)
        isempty(nodes) && continue
        lengths = view(flow.boundary_length, ireg, :)
        d.boundary_flux[ireg, :] .= sum(view(d.boundary_flux, ireg, :) .* lengths) / sum(lengths)
    end
    for (r, dispersion) in enumerate(d.dispersion)
        dispersion === nothing || set_transverse_dispersion!(d, r, dispersion)
    end
    return d
end

# Transverse dispersion coefficients of the triangles of domain r
function set_transverse_dispersion!(d::NPPData, r, dispersion::DispersionModel)
    for c in eachindex(d.cell_region)
        d.cell_region[c] == r || continue
        q = hypot(d.q_elements[1, c], d.q_elements[2, c])
        for i in eachindex(d.D)
            d.transverse[i, c] = transverse_dispersion(dispersion, q, d.D[i], d.porosity[r])
        end
    end
    return nothing
end

@doc raw"""
    species_edge_flux(data, i, r, c_k, c_l, Δψ, qh, D_D)

Compute the Nernst–Planck flux of species `i` from node ``k`` to node ``l``, multiplied by
the edge length ``h``, with the properties of the porous medium of domain `r`, to which the
cell of the edge is assigned. The other arguments are the concentrations `c_k` and `c_l`
(mol m⁻³), the difference `Δψ` of the dimensionless potential ``\psi = F \phi / (R T)``,
the product `qh` of the water flux along the edge and the edge length (m² s⁻¹), and the
mechanical dispersion coefficient `D_D` (m² s⁻¹) along the edge. The flux is given by

```math
J_i = -(D_i^* + D_D) \nabla c_i - D_i^* z_i c_i \nabla\psi + q c_i.
```

In one dimension, ``D_D = \alpha_L |q|`` is the longitudinal mechanical dispersion
coefficient, where ``\alpha_L`` (m) is given by [`longitudinal_dispersivity`](@ref); in two
dimensions, ``D_D`` is the projection of the dispersion tensor onto the edge (see
[`edge_dispersion`](@ref)). The mechanical dispersion coefficient is added to the effective
diffusion coefficient in the concentration-gradient term only, and not in the
electromigration term. The flux is computed by [`sg_flux`](@ref) with the hydrodynamic
dispersion coefficient ``D_h = D_i^* + D_D`` and the reduced charge number
``z_i D_i^* / D_h``, so that the electromigration term is unchanged. Without mechanical
dispersion, ``D_h = D_i^*``, and the reduced charge number is equal to ``z_i``.
"""
@inline function species_edge_flux(d::NPPData, i, r, c_k, c_l, Δψ, qh, D_D)
    Dh, z = edge_coefficients(d, i, r, D_D)
    return sg_flux(Dh, z, c_k, c_l, Δψ, qh)
end

# Hydrodynamic dispersion coefficient and reduced charge number of species i in domain r
@inline function edge_coefficients(d::NPPData, i, r, D_D)
    D = d.Deff[i, r]
    Dh = D + D_D
    return Dh, iszero(Dh) ? d.z[i] : d.z[i] * D / Dh
end

@doc raw"""
    edge_dispersion(data, i, r, c, qh, h) -> Float64

Return the mechanical dispersion coefficient (m² s⁻¹) of species `i` along an edge of
length `h` (m) of triangle `c`, which belongs to domain `r`. `qh` is the scalar product
``\mathbf{q} \cdot \mathbf{h}`` (m² s⁻¹) of the water flux of the triangle and the edge
vector. The coefficient is the projection of the mechanical dispersion tensor onto the edge,

```math
D_D = D_{D,i}^T + \left( D_D^L - D_{D,i}^T \right) \cos^2\theta,
\qquad \cos\theta = \frac{\mathbf{q} \cdot \mathbf{h}}{|\mathbf{q}|\, h},
```

where ``\theta`` is the angle between the edge and the flux, ``D_D^L = \alpha_L |\mathbf{q}|``
the longitudinal and ``D_{D,i}^T`` the transverse coefficient. The off-diagonal terms of the
tensor are neglected; the projection is exact on grids whose edges are parallel or
perpendicular to the flux.
"""
@inline function edge_dispersion(d::NPPData, i, r, c, qh, h)
    q² = d.q_elements[1, c]^2 + d.q_elements[2, c]^2
    iszero(q²) && return 0.0
    DL = d.dispersivity[r] * sqrt(q²)
    DT = d.transverse[i, c]
    return DT + (DL - DT) * qh^2 / (q² * h^2)
end

# Fluxes along an edge. In one dimension, the water flux is uniform; in two dimensions, it is
# that of the triangle of the edge.
function npp_flux!(f, u, edge, d::NPPData)
    r = edge.region
    if isempty(d.q_elements)
        q = d.q_water[]
        qh = VoronoiFVM.project(edge, (q,))
        return edge_flux!(f, u, edge.node, r, qh, Returns(d.dispersivity[r] * abs(q)), d)
    end
    c = edge.icell
    qh = VoronoiFVM.project(edge, (d.q_elements[1, c], d.q_elements[2, c]))
    h = VoronoiFVM.meas(edge)
    return edge_flux!(f, u, edge.node, r, qh, i -> edge_dispersion(d, i, r, c, qh, h), d)
end

# Fluxes along an edge of a cell of domain r between two nodes, multiplied by the edge length, with qh
# the product of the water flux and the edge vector, and dispersion(i) the mechanical dispersion
# coefficient of species i along the edge
function edge_flux!(f, u, nodes, r, qh, dispersion, d::NPPData)
    iφ = d.nspecies + 1
    Δψ = d.f_RT * (u[iφ, 2] - u[iφ, 1])
    charge_flux = zero(Δψ)
    u_k, u_l = view(u, :, 1), view(u, :, 2)
    for i in 1:(d.nspecies)
        f[i] = species_edge_flux(
            d,
            i,
            r,
            node_concentration(u_k, i, nodes[1], d),
            node_concentration(u_l, i, nodes[2], d),
            Δψ,
            qh,
            dispersion(i),
        )
        charge_flux += d.z[i] * f[i]
    end
    if d.formulation == POISSON
        f[iφ] = d.ε_F[r] * (u[iφ, 1] - u[iφ, 2])
    elseif d.formulation == ELECTRONEUTRALITY
        f[iφ] = charge_flux
    else
        f[iφ] = u[iφ, 1] - u[iφ, 2]
    end
    return combine_water_balances!(f, d)
end

has_water_dissociation(d::NPPData) = !isempty(d.water_Kw)

# Concentrations of H+ and OH- at equilibrium, c_H c_OH = K_w, with the difference E = c_H − c_OH.
# The larger concentration is computed first, because the other one would be affected by cancellation.
@inline function water_ions(E, Kw)
    c = (abs(E) + sqrt(E^2 + 4 * Kw)) / 2
    return E > 0 ? (c, Kw / c) : (Kw / c, c)
end

# Concentration of species i at node k with the unknowns u
@inline function node_concentration(u, i, k, d::NPPData)
    has_water_dissociation(d) && (i == d.iH || i == d.iOH) || return u[i]
    c_H, c_OH = water_ions(u[d.iH], d.water_Kw[k])
    return i == d.iH ? c_H : c_OH
end

# With water dissociation, replace the terms of the balance of H+ by those of the balance of
# c_H − c_OH, and remove those of OH-
@inline function combine_water_balances!(f, d::NPPData)
    if has_water_dissociation(d)
        f[d.iH] -= f[d.iOH]
        f[d.iOH] = zero(f[d.iOH])
    end
    return nothing
end

# Unknowns of a state, i.e., of the concentrations and the potential (one column per node)
function state_to_unknowns(state::AbstractMatrix, d::NPPData)
    U = Matrix{Float64}(state)
    if has_water_dissociation(d)
        for (k, u) in enumerate(eachcol(U))
            u[d.iH] -= u[d.iOH]
            u[d.iOH] = node_concentration(u, d.iOH, k, d)
        end
    end
    return U
end

# Replace the unknowns by the concentrations and the potential
function unknowns_to_state!(U::AbstractMatrix, d::NPPData)
    if has_water_dissociation(d)
        for (k, u) in enumerate(eachcol(U))
            u[d.iH], u[d.iOH] = water_ions(u[d.iH], d.water_Kw[k])
        end
    end
    return U
end

# Set the ionic product of water at each node from the concentrations of H+ and OH- in `state`, which
# are at equilibrium after the PHREEQC calculations
function update_ionic_product!(d::NPPData, state::AbstractMatrix)
    has_water_dissociation(d) && (d.water_Kw .= state[d.iH, :] .* state[d.iOH, :])
    return d
end

function npp_storage!(f, u, node, d::NPPData)
    storage_terms!(f, u, d.porosity[node.region], d)
    return nothing
end

# Storage terms for the volume of water θ per unit volume or area. The unknown in the position of H+
# is c_H − c_OH with water dissociation, and the equation of OH- then has no storage.
function storage_terms!(f, u, θ, d::NPPData)
    for i in 1:(d.nspecies)
        f[i] = θ * u[i]
    end
    has_water_dissociation(d) && (f[d.iOH] = zero(f[d.iOH]))
    return nothing
end

npp_reaction!(f, u, node, d::NPPData) = node_reaction!(f, u, node.index, node.region, d)

# Terms of node k in a cell of domain r: the equation of c_OH with water dissociation, the charge
# density in the Poisson equation, local electroneutrality at steady state, and the penalty term
# that sets φ = 0 at the reference node
function node_reaction!(f, u, k, r, d::NPPData)
    iφ = d.nspecies + 1
    has_water_dissociation(d) && (f[d.iOH] = u[d.iOH] - node_concentration(u, d.iOH, k, d))
    if d.formulation == POISSON
        f[iφ] = -d.porosity[r] * charge_density(u, k, d)
    elseif !isempty(d.electroneutral) && d.electroneutral[k]
        # The penalty factor makes the charge balance of the node negligible, so that
        # electroneutrality replaces it, as the fixed values replace the equations at the
        # boundaries
        f[iφ] += PENALTY * charge_density(u, k, d)
    end
    k == d.reference && (f[iφ] += PENALTY * u[iφ])
    return nothing
end

# Charge density Σᵢ zᵢ cᵢ of the pore water, divided by F (mol m⁻³), at node k with the unknowns u
charge_density(u, k, d::NPPData) = sum(d.z[i] * node_concentration(u, i, k, d) for i in 1:(d.nspecies))

function npp_bstorage!(f, u, bnode, d::NPPData)
    ireg = bnode.region
    d.boundary[ireg] == COMPARTMENT_BOUNDARY && storage_terms!(f, u, d.depth[ireg], d)
    return nothing
end

function npp_bcondition!(f, u, bnode, d::NPPData)
    ireg = bnode.region
    return boundary_terms!(f, u, bnode.index, ireg, outward_water_flux(d, ireg, bnode.index), d)
end

# Water flux out of the model at node k of boundary region ireg: in one dimension, the
# uniform water flux (region 1 at the left end, region 2 at the right end of the column); in
# two dimensions, the flux computed by the flow solution
function outward_water_flux(d::NPPData, ireg, k)
    isempty(d.boundary_flux) || return d.boundary_flux[ireg, k]
    return ireg == 1 ? -d.q_water[] : d.q_water[]
end

# Whether the equations of the compartments and electrodes differ from those of single nodes: a
# compartment with several nodes, or with a production that follows from the computed current, a solid
# electrode, or an electrode with an applied current in two dimensions
function has_compartment_equations(d::NPPData)
    return any(nodes -> length(nodes) > 1, d.compartments) ||
           any(d.electrode_current) ||
           any(!isempty, d.solid_electrodes) ||
           has_applied_current(d)
end

# Whether a two-dimensional model has an electrode with an applied current
has_applied_current(d::NPPData) = any(!isempty, d.electrodes)

@doc raw"""
    compartment_equations!(R, U, data)

Replace the mass balances of the nodes of each electrode compartment in the residual `R` by the
equations of a well-mixed solution, for the state `U` (both with one row per unknown and one column
per node). The mass balances of all nodes ``k`` of the compartment are added to that of the first
node ``m``, and the equations of the other nodes become ``c_{i,k} - c_{i,m} = 0``.

At a fixed potential, the production by water electrolysis follows from the net ionic current from
the compartment into the porous medium, ``I = F \sum_i z_i \sum_k r_{i,k}``, where ``r_{i,k}`` are the
residuals of the mass balances. H⁺ is produced at the rate ``I / F`` if ``I > 0`` (anode), and OH⁻ at
the rate ``-I / F`` if ``I < 0`` (cathode), so that the compartment remains electroneutral. With water
dissociation, the production in the balance of ``c_\mathrm{H} - c_\mathrm{OH}`` is ``I / F`` in both
cases.

The potential equations of an electrode with an applied current in two dimensions are combined in the
same way: their sum is the balance of the total current of the electrode, and the equations of the other
nodes become ``\phi_k - \phi_m = 0``.

The species fluxes across electrode and soil are are added by [`electrode_fluxes!`](@ref).
"""
function compartment_equations!(R, U, d::NPPData)
    for (nodes, electrolysis) in zip(d.compartments, d.electrode_current)
        isempty(nodes) && continue
        current = electrolysis ? compartment_current(R, nodes, d) : 0.0
        m = first(nodes)
        for k in nodes, i in 1:(d.nspecies)
            k == m && continue
            R[i, m] += R[i, k]
            R[i, k] = U[i, k] - U[i, m]
        end
        if electrolysis && has_water_dissociation(d)
            R[d.iH, m] -= current
        elseif electrolysis
            R[d.iH, m] -= max(current, 0.0)
            R[d.iOH, m] -= max(-current, 0.0)
        end
    end
    iφ = d.nspecies + 1
    for nodes in d.electrodes, k in Iterators.drop(nodes, 1)
        m = first(nodes)
        R[iφ, m] += R[iφ, k]
        R[iφ, k] = U[iφ, k] - U[iφ, m]
    end
    return electrode_fluxes!(R, U, d)
end

@doc raw"""
    electrode_fluxes!(R, U, data)

Add the fluxes of the species across the surface of the solid electrodes to the mass balances in the
residual `R`, for the state `U`. At each node ``k`` of an electrode, the net ionic current from the
electrode into the porous medium, ``I_k = F \sum_i z_i r_{i,k}``, follows from the residuals
``r_{i,k}`` of the mass balances. The flux of species ``i`` is ``s_i I_k / F``, where the factors
``s_i`` are given by [`electrode_factors`](@ref).
"""
function electrode_fluxes!(R, U, d::NPPData)
    for (nodes, electrolysis) in zip(d.solid_electrodes, d.electrolysis), k in nodes
        current = compartment_current(R, k, d)
        s, _ = electrode_factors(U, k, current, electrolysis, d)
        for i in 1:(d.nspecies)
            row, sign = balance_equation(i, d)
            R[row, k] -= sign * s[i] * current
        end
    end
    return R
end

@doc raw"""
    electrode_factors(U, k, current, electrolysis, data) -> (s, S)

Return the factors ``s_i`` that relate the flux of each species across the surface of a solid
electrode to the current, ``J_i = s_i I / F``, at node `k`. Since the species carry the whole current,
``\sum_i z_i s_i = 1``.

With electrolysis, the only non-zero factor is ``s_\mathrm{H} = 1`` at the anode (``I > 0``) and
``s_\mathrm{OH} = -1`` at the cathode. Without electrolysis, the factors are proportional to the
contributions of the species to the conductivity,

```math
s_i = \frac{z_i D_i c_i}{S}, \qquad S = \sum_j z_j^2 D_j c_j.
```

The sum ``S`` is used for the derivatives of the factors, and it is zero with electrolysis.
"""
function electrode_factors(U, k, current, electrolysis, d::NPPData)
    electrolysis && return [current > 0 ? Float64(i == d.iH) : -Float64(i == d.iOH) for i in 1:(d.nspecies)], 0.0
    s = [d.z[i] * d.D[i] * node_concentration(view(U, :, k), i, k, d) for i in 1:(d.nspecies)]
    S = sum(d.z .* s)
    S > 0 && (s ./= S)
    return s, S
end

# Net ionic current from a compartment or a solid electrode into the porous medium, divided by F, from
# the residual `R` of the mass balances of its nodes
compartment_current(R, nodes, d::NPPData) = sum(balance_charge(i, d) * R[i, k] for i in 1:(d.nspecies), k in nodes)

# Charge number of the mass balance i. With water dissociation, the balance of c_H − c_OH contains the
# charge of both ions, and the equation in the position of OH- is not a balance.
balance_charge(i, d::NPPData) = has_water_dissociation(d) && i == d.iOH ? 0.0 : d.z[i]

"""
    compartment_matrices(R, U, data) -> (P, C)

Return the matrices ``P`` and ``C`` that give the Jacobian of the equations modified by
[`compartment_equations!`](@ref), ``P A + C``, from the Jacobian ``A`` of the mass balances. The matrix
``P`` contains the combinations of the balances. The matrix ``C`` contains the equations that impose
equal concentrations or potentials, and the derivatives of the factors of [`electrode_factors`](@ref).
`R` contains the residuals of the mass balances, from which the currents of the electrodes are computed,
and `U` the state.
"""
function compartment_matrices(R, U, d::NPPData)
    n, nnodes = size(U)
    water = has_water_dissociation(d)
    dof(i, k) = (k - 1) * n + i
    unchanged = trues(n, nnodes)
    rows, cols, values = Int[], Int[], Float64[]        # P
    add!(row, col, value) = (push!(rows, row); push!(cols, col); push!(values, value))
    constraints = (Int[], Int[], Float64[])             # C
    for (nodes, electrolysis) in zip(d.compartments, d.electrode_current)
        isempty(nodes) && continue
        m = first(nodes)
        current = electrolysis ? compartment_current(R, nodes, d) : 0.0
        unchanged[1:(d.nspecies), nodes] .= false
        for k in nodes, i in 1:(d.nspecies)
            add!(dof(i, m), dof(i, k), 1.0)
            if electrolysis
                z = balance_charge(i, d)
                add!(dof(d.iH, m), dof(i, k), water || current > 0 ? -z : 0.0)
                add!(dof(d.iOH, m), dof(i, k), !water && current < 0 ? z : 0.0)
            end
            k == m && continue
            append!.(constraints, ((dof(i, k), dof(i, k)), (dof(i, k), dof(i, m)), (1.0, -1.0)))
        end
    end
    for nodes in d.electrodes, k in nodes
        m = first(nodes)
        unchanged[n, k] = false
        add!(dof(n, m), dof(n, k), 1.0)
        k == m || append!.(constraints, ((dof(n, k), dof(n, k)), (dof(n, k), dof(n, m)), (1.0, -1.0)))
    end
    for j in findall(vec(unchanged))
        add!(j, j, 1.0)
    end
    for (nodes, electrolysis) in zip(d.solid_electrodes, d.electrolysis), k in nodes
        current = compartment_current(R, k, d)
        s, S = electrode_factors(U, k, current, electrolysis, d)
        for i in 1:(d.nspecies)
            row, sign = balance_equation(i, d)
            for l in 1:(d.nspecies)
                add!(dof(row, k), dof(l, k), -sign * s[i] * balance_charge(l, d))
                S > 0 || continue
                _, j, dc = concentration_derivative(view(U, :, k), l, k, d)
                ds = ((i == l) * d.z[i] * d.D[i] - s[i] * d.z[l]^2 * d.D[l]) / S
                append!.(constraints, (dof(row, k), dof(j, k), -sign * current * ds * dc))
            end
        end
    end
    N = n * nnodes
    return sparse(rows, cols, values, N, N), sparse(constraints..., N, N)
end

# Terms of the boundary region `ireg` at node k, with q_normal the water flux out of the model. Fixed
# values (Dirichlet conditions) are imposed by a penalty, as in VoronoiFVM.
function boundary_terms!(f, u, k, ireg, q_normal, d::NPPData)
    q_out, q_in = max(q_normal, 0.0), max(-q_normal, 0.0)
    btype = d.boundary[ireg]
    for i in 1:(d.nspecies)
        c = node_concentration(u, i, k, d)
        if btype == FIXED_BOUNDARY
            f[i] += PENALTY * (c - d.bvalues[i, ireg])
        elseif btype == COMPARTMENT_BOUNDARY
            Q = d.flushing[ireg]
            f[i] += (Q + q_out) * c - (Q + q_in) * d.bvalues[i, ireg] - d.production[i, ireg]
        elseif btype == ADVECTIVE_BOUNDARY
            f[i] += q_out * c - q_in * d.bvalues[i, ireg]
        end
    end
    combine_water_balances!(f, d)
    iφ = d.nspecies + 1
    if d.fixed_potential[ireg]
        f[iφ] += PENALTY * (u[iφ] - d.bvalues[iφ, ireg])
    else
        # Applied current density i: inflow i / F of the charge equation
        f[iφ] -= d.bvalues[iφ, ireg] / FARADAY
    end
    return nothing
end

# Derivative of the boundary term of a species with respect to its concentration (see `boundary_terms!`)
function boundary_coefficient(d::NPPData, ireg, q_normal)
    btype = d.boundary[ireg]
    btype == FIXED_BOUNDARY && return PENALTY
    btype == COMPARTMENT_BOUNDARY && return d.flushing[ireg] + max(q_normal, 0.0)
    btype == ADVECTIVE_BOUNDARY && return max(q_normal, 0.0)
    return 0.0
end

const PENALTY = VoronoiFVM.Dirichlet(Float64)

"""
Transport problem on a one- or two-dimensional grid. The structure contains the VoronoiFVM
system, the parameters passed to the callback functions, the characteristic scale of each
unknown, which defines the absolute error tolerances of the time integration, and the
geometry of the grid used by [`residual!`](@ref): the node coordinates in one dimension, and
the arrays of [`residual_geometry`](@ref) in two dimensions.
"""
struct TransportProblem{G}
    system::VoronoiFVM.System
    data::NPPData
    scales::Vector{Float64}
    geometry::G
end

"""
    residual_geometry(grid) -> NamedTuple

Return the arrays of a two-dimensional grid used by [`residual!`](@ref): the coordinates,
the nodes and domains of the triangles, their Voronoi factors (see `_voronoi_factors`), and
the nodes, regions and lengths of the boundary edges.
"""
function residual_geometry(grid::ExtendableGrid)
    coord, bfacenodes = grid[Coordinates], grid[BFaceNodes]
    edgefactors, nodefactors = _voronoi_factors(grid)
    bfacelengths = [_distance(coord, bfacenodes[1, f], bfacenodes[2, f]) for f in axes(bfacenodes, 2)]
    return (;
        coord=Matrix{Float64}(coord),
        cells=Matrix{Int}(grid[CellNodes]),
        regions=Vector{Int}(grid[CellRegions]),
        edgefactors,
        nodefactors,
        bfacenodes=Matrix{Int}(bfacenodes),
        bfaceregions=Vector{Int}(grid[BFaceRegions]),
        bfacelengths,
    )
end

@doc raw"""
    TransportProblem(grid, species, media, potential, conditions, bvalues, scales;
                     temperature, depth, flushing, production, electrode_current,
                     reference=0, ionic_product=Float64[])

Assemble the Nernst–Planck system of the `species` on the one- or two-dimensional `grid`,
using the formulation `potential` for the electric potential. The vector `media` contains the porous
medium properties of each domain. The vector `scales` contains the characteristic scale of each unknown.

The vector `conditions` contains the boundary condition of each boundary region, and
`bvalues` the corresponding boundary values, as a matrix with one row per unknown (the
``N`` concentrations and the potential) and one column per boundary region. Each column
contains the concentrations of the reservoir, of the inflowing water or of the solution supplied to
the compartment, and either the potential (V) or the mean current density applied at the boundary
(A m⁻²). The concentrations are not used at the other types of boundaries, and the current density is
zero at the electrically insulating boundaries (inflow, outflow and impermeable boundaries).

At electrode compartments, `depth` is the ratio ``V/A`` (m) of the volume ``V`` (m³) of the
compartment to the area ``A`` (m²) of the boundary, `flushing` is the supply rate per
unit area ``Q/A`` (m s⁻¹), and `production` is the production by electrolysis per unit area
``R/A`` (mol m⁻² s⁻¹), given as a matrix with one row per species and one column per
region. In the regions where `electrode_current` is true, the production is instead computed
from the current (see [`compartment_equations!`](@ref)). At solid electrodes, the fluxes across the
surface are always computed from the current (see [`electrode_fluxes!`](@ref)).

The water flux is uniform on the one-dimensional grid. It is the sum of the Darcy flux
`data.q_darcy[]` (m s⁻¹), positive in the ``+x`` direction and constant in time, and of the
electroosmotic flow ``\sum_e w_e (\phi_e - \phi_{e+1})``, where the weights ``w_e``
(m V⁻¹ s⁻¹) of the cells are stored in `data.eo_weights`, and ``\phi_e`` and
``\phi_{e+1}`` are the potentials at the two ends of cell ``e``. On a two-dimensional grid,
the water flux of each triangle is stored in `data.q_elements`, and the water flux out of
the model at the boundary nodes in `data.boundary_flux`, with the transverse
dispersion coefficients of the triangles in `data.transverse`. These values are zero when
the problem is assembled, and they are set when the flow of the model is solved (see
[`solve_flow!`](@ref)). If `reference` is positive, the potential is set to zero at the node
with this index.

If the ionic product of water at each node (mol² m⁻⁶) is specified by `ionic_product`, H⁺ and OH⁻ are
at equilibrium at every node and in the electrode compartments. The unknown stored in the position of
H⁺ is then ``c_\mathrm{H} - c_\mathrm{OH}``. Both H+ and OH- must be included in `species`.
"""
function TransportProblem(
    grid::ExtendableGrid,
    species::AbstractVector{Species},
    media::AbstractVector{PorousMedium},
    potential::PotentialModel,
    conditions::AbstractVector{<:BoundaryCondition},
    bvalues::AbstractMatrix,
    scales::AbstractVector;
    temperature::Real,
    depth::AbstractVector=zeros(length(conditions)),
    flushing::AbstractVector=zeros(length(conditions)),
    production::AbstractMatrix=zeros(length(species), length(conditions)),
    electrode_current::AbstractVector{Bool}=falses(length(conditions)),
    reference::Integer=0,
    ionic_product::AbstractVector=Float64[],
)
    nspecies, ncells, nnodes = length(species), num_cells(grid), size(grid[Coordinates], 2)
    one_dimensional = dim_space(grid) == 1
    x = one_dimensional ? vec(grid[Coordinates]) : Float64[]
    index(name) = something(findfirst(s -> s.name == name, species), 0)
    isempty(ionic_product) ||
        index("H+") > 0 && index("OH-") > 0 ||
        throw(ArgumentError("WaterDissociation requires the species H+ and OH-"))
    any(b -> b isa Electrode && b.electrolysis, conditions) &&
        (index("H+") == 0 || index("OH-") == 0) &&
        throw(ArgumentError("Water electrolysis at an Electrode requires the species H+ and OH-"))
    data = NPPData(
        nspecies,
        formulation_code(potential),
        [m.porosity for m in media],
        [effective_diffusion(m, s) for s in species, m in media],
        [longitudinal_dispersivity(m.dispersion) for m in media],
        [effective_permittivity(m) / FARADAY for m in media],
        [Float64(s.z) for s in species],
        FARADAY / (GAS_CONSTANT * temperature),
        Vector{Int}(grid[CellRegions]),
        [boundary_type(b) for b in conditions],
        Matrix{Float64}(bvalues),
        [fixed_potential(b) for b in conditions],
        Vector{Float64}(depth),
        Vector{Float64}(flushing),
        Matrix{Float64}(production),
        Vector{Bool}(electrode_current),
        [b isa Compartment ? _boundary_nodes(grid, j) : Int[] for (j, b) in enumerate(conditions)],
        [
            !one_dimensional && _has_applied_current(b) ? _boundary_nodes(grid, j) : Int[] for
            (j, b) in enumerate(conditions)
        ],
        [
            b isa Electrode && (fixed_potential(b) || _has_applied_current(b)) ? _boundary_nodes(grid, j) : Int[] for
            (j, b) in enumerate(conditions)
        ],
        [b isa Electrode && b.electrolysis for b in conditions],
        Int(reference),
        Ref(0.0),
        one_dimensional ? zeros(ncells) : Float64[],
        Ref(0.0),
        Base.RefValue{Union{WaterFlow2D,Nothing}}(nothing),
        one_dimensional ? zeros(0, 0) : zeros(2, ncells),
        one_dimensional ? zeros(0, 0) : zeros(length(conditions), nnodes),
        one_dimensional ? zeros(0, 0) : zeros(nspecies, ncells),
        [s.D for s in species],
        [m.dispersion for m in media],
        index("H+"),
        index("OH-"),
        Vector{Float64}(ionic_product),
        Bool[],
    )
    geometry = one_dimensional ? x : residual_geometry(grid)
    scales = Vector{Float64}(scales)
    if has_water_dissociation(data)
        ions = [data.iH, data.iOH]
        scales[ions] .= max(maximum(scales[ions]), sqrt(maximum(data.water_Kw)))
    end
    return TransportProblem(npp_system(grid, data), data, scales, geometry)
end

# Nodes of the boundary region `region`, in ascending order
function _boundary_nodes(grid::ExtendableGrid, region)
    bnodes, bregions = grid[BFaceNodes], grid[BFaceRegions]
    return sort(unique(Int(k) for f in eachindex(bregions) if bregions[f] == region for k in view(bnodes, :, f)))
end

# VoronoiFVM system of the Nernst–Planck equations with the callback data `data`. It contains the
# balances of all nodes; the equations of the compartments and electrodes are modified by `ode_function`
# and `steady_newton!`.
function npp_system(grid::ExtendableGrid, data::NPPData)
    return VoronoiFVM.System(
        grid;
        species=collect(1:(data.nspecies + 1)),
        flux=npp_flux!,
        storage=npp_storage!,
        reaction=npp_reaction!,
        bcondition=npp_bcondition!,
        bstorage=npp_bstorage!,
        data=data,
        unknown_storage=:dense,
    )
end

# Callback after each accepted time step: progress report and update of the water flux.
# The water flux is held fixed over each step; under current control, it changes with the
# potential of the boundary. The update is not declared as a discontinuity of the derivative:
# the water flux changes continuously with the potential, and FBDF would otherwise restart at
# first order after each step, discarding the history of the multistep method.
function step_callback(p::Progress, data::NPPData; progress::Bool, water_update::Bool)
    function affect!(integrator)
        progress && show_progress!(p, integrator.t)
        water_update && update_water_flux!(data, integrator.u)
        SciMLBase.derivative_discontinuity!(integrator, false)
        return nothing
    end
    return SciMLBase.DiscreteCallback((u, t, integrator) -> true, affect!; save_positions=(false, false))
end

"Time integration methods available for the transport equations."
const SOLVERS = (:Rodas5P, :FBDF)

# UMFPACK is selected explicitly: the default sparse factorisation of LinearSolve.jl requires
# a fixed sparsity pattern, which the VoronoiFVM matrix does not guarantee.
function time_integrator(solver::Symbol, linear_solver::Symbol, problem::TransportProblem)
    linear_solver in LINEAR_SOLVERS || throw(
        ArgumentError(
            "Unknown linear solver :$linear_solver; the available solvers are $(join(repr.(LINEAR_SOLVERS), ", "))"
        ),
    )
    linear_solver === :iterative &&
        problem.data.formulation == POISSON &&
        throw(ArgumentError("The iterative linear solver is not available with the Poisson formulation"))
    linsolve = linear_solver === :direct ? UMFPACKFactorization() : IterativeSolver(problem.scales)
    solver === :Rodas5P && return Rodas5P(; linsolve)
    solver === :FBDF && return FBDF(; linsolve)
    return throw(ArgumentError("Unknown solver :$solver; the available solvers are $(join(repr.(SOLVERS), ", "))"))
end

"""
    ode_function(problem, u0, t0) -> (state, f)

Create the VoronoiFVM system state and the ODE function of the semi-discrete transport
problem. The ODE function provides the right-hand side, the Jacobian and the mass matrix.

In one dimension, the Jacobian is computed by VoronoiFVM, and its sparsity pattern is determined from
the state `u0` at time `t0`. In two dimensions, it is computed by [`jacobian!`](@ref).
"""
function ode_function(problem::TransportProblem{Vector{Float64}}, u0::AbstractMatrix, t0)
    nunknowns = size(u0, 1)
    state = VoronoiFVM.SystemState(problem.system)
    # Detect the Jacobian sparsity pattern at a state with positive concentrations. Where all
    # concentrations vanish, the flux derivatives with respect to the potential also vanish,
    # and the corresponding nonzero entries would be missed.
    jacval = Matrix{Float64}(u0)
    jacval[1:(nunknowns - 1), :] .= problem.scales[1:(nunknowns - 1)]
    vfvm = SciMLBase.ODEFunction(state; jacval=vec(jacval), tjac=t0)
    # VoronoiFVM computes the Jacobian whenever it evaluates the right-hand side. Since
    # Rosenbrock and BDF methods require more frequent right-hand-side evaluations than
    # Jacobian evaluations, the residual is computed separately (see `residual!`).
    rhs! = right_hand_side(problem)
    if !has_compartment_equations(problem.data)
        f = SciMLBase.ODEFunction(
            rhs!; jac=vfvm.jac, jac_prototype=vfvm.jac_prototype, mass_matrix=vfvm.mass_matrix, tgrad=zero_tgrad!
        )
        return state, f
    end
    A = copy(vfvm.jac_prototype.cscmatrix)
    function balances(u, t)
        vfvm.jac(A, u, state, t)            # Jacobian with the opposite sign
        return -A, reshape(VoronoiFVM.dofs(state.residual), nunknowns, :)
    end
    return state, compartment_ode_function(rhs!, balances, A, vfvm.mass_matrix, problem)
end

function ode_function(problem::TransportProblem{<:NamedTuple}, u0::AbstractMatrix, t0)
    d = problem.data
    state = VoronoiFVM.SystemState(problem.system)
    mass_matrix = VoronoiFVM.mass_matrix(state)
    J_balances = BalanceJacobian(problem)
    rhs! = right_hand_side(problem)
    if !has_compartment_equations(d)
        jac!(J, u, p, t) = (nonzeros(J).=.-nonzeros(jacobian!(J_balances, u, problem)); nothing)
        f = SciMLBase.ODEFunction(rhs!; jac=jac!, jac_prototype=copy(J_balances.matrix), mass_matrix, tgrad=zero_tgrad!)
        return state, f
    end
    workspace = ResidualWorkspace(size(u0, 1))
    R = zeros(size(u0))
    function balances(u, t)
        balances!(vec(R), u, problem, workspace)
        return jacobian!(J_balances, u, problem), R
    end
    return state, compartment_ode_function(rhs!, balances, J_balances.matrix, mass_matrix, problem)
end

# Right-hand side of the ODE function: the residual with the opposite sign
function right_hand_side(problem::TransportProblem)
    workspace = ResidualWorkspace(problem.data.nspecies + 1)
    return (du, u, p, t) -> (residual!(du, u, problem, workspace); du .*= -1; nothing)
end

# Derivative of the right-hand side with respect to time: the equations do not depend explicitly on time
zero_tgrad!(dT, u, p, t) = (fill!(dT, 0.0); nothing)

# ODE function with the equations of the compartments (see `compartment_equations!`). The function
# `balances(u, t)` returns the Jacobian and the residual of the mass balances, and `A` is a matrix with
# the entries of this Jacobian.
function compartment_ode_function(rhs!, balances, A, mass_matrix, problem::TransportProblem)
    d = problem.data
    function jac!(J, u, p, t)
        J_balances, R = balances(u, t)
        P, C = compartment_matrices(R, reshape(u, size(R)), d)
        J .= .-(P * J_balances + C)
        return nothing
    end
    # Entries of the Jacobian for both directions of the current, without cancellation of terms
    pattern = copy(A)
    fill!(nonzeros(pattern), 1.0)
    U = repeat(problem.scales, 1, size(A, 1) ÷ length(problem.scales))
    prototype = sum((1.0, -1.0)) do direction
        P, C = compartment_matrices(repeat(direction .* [d.z; 0.0], 1, size(U, 2)), U, d)
        return abs.(P) * pattern + abs.(C)
    end
    # The storage terms of the nodes of each compartment are added, as their mass balances
    storage = reshape(copy(diag(mass_matrix)), d.nspecies + 1, :)
    for nodes in d.compartments, k in Iterators.drop(nodes, 1), i in 1:(d.nspecies)
        storage[i, first(nodes)] += storage[i, k]
        storage[i, k] = 0.0
    end
    return SciMLBase.ODEFunction(
        rhs!; jac=jac!, jac_prototype=prototype, mass_matrix=Diagonal(vec(storage)), tgrad=zero_tgrad!
    )
end

struct ResidualWorkspace
    u::Matrix{Float64}      # unknowns at the two nodes of an edge
    f::Vector{Float64}
end

ResidualWorkspace(n) = ResidualWorkspace(zeros(n, 2), zeros(n))

@doc raw"""
    residual!(r, u, problem, workspace)

Compute the residual `r` of the semi-discrete equations, excluding the storage terms, for
the state vector `u` on the grid of the problem. The entries of `u` are arranged node by node, 
with the unknowns at each node stored consecutively.

The residual is assembled cell by cell, following the VoronoiFVM approach: edge fluxes
are weighted by the edge factors ``\sigma/h`` (``1/h`` in one dimension), reaction terms 
by the portions of the nodal control volumes within each cell, and boundary terms by the 
portions of the boundary associated with each node. Each cell uses the medium properties 
assigned to its domain. Unlike VoronoiFVM, this function does not compute derivatives.
"""
function residual!(r, u, problem::TransportProblem, w::ResidualWorkspace)
    n = size(w.u, 1)
    balances!(r, u, problem, w)
    compartment_equations!(reshape(r, n, :), reshape(u, n, :), problem.data)
    return r
end

"""
    balances!(r, u, problem, workspace)

Compute the residual `r` as [`residual!`](@ref), but with the balances of the single nodes of the
electrode compartments and electrodes instead of the equations of [`compartment_equations!`](@ref).
"""
function balances!(r, u, problem::TransportProblem{Vector{Float64}}, w::ResidualWorkspace)
    d, x = problem.data, problem.geometry
    n = size(w.u, 1)
    U = reshape(u, n, :)
    R = reshape(r, n, :)
    fill!(R, 0.0)
    q = d.q_water[]
    for k in 1:(length(x) - 1)
        h = x[k + 1] - x[k]
        reg = d.cell_region[k]
        @views w.u[:, 1] .= U[:, k]
        @views w.u[:, 2] .= U[:, k + 1]
        fill!(w.f, 0.0)
        edge_flux!(w.f, w.u, (k, k + 1), reg, q * h, Returns(d.dispersivity[reg] * abs(q)), d)
        @views R[:, k] .+= w.f ./ h
        @views R[:, k + 1] .-= w.f ./ h
        # Reaction terms over the two halves of the cell (parts of the Voronoi volumes)
        for j in (k, k + 1)
            fill!(w.f, 0.0)
            @views node_reaction!(w.f, U[:, j], j, reg, d)
            @views R[:, j] .+= w.f .* (h / 2)
        end
    end
    for (j, ireg) in ((1, 1), (length(x), 2))
        fill!(w.f, 0.0)
        @views boundary_terms!(w.f, U[:, j], j, ireg, outward_water_flux(d, ireg, j), d)
        @views R[:, j] .+= w.f
    end
    return r
end

function balances!(r, u, problem::TransportProblem{<:NamedTuple}, w::ResidualWorkspace)
    d = problem.data
    (; coord, cells, regions, edgefactors, nodefactors, bfacenodes, bfaceregions, bfacelengths) = problem.geometry
    en = ExtendableGrids.local_celledgenodes(ExtendableGrids.Triangle2D)
    n = size(w.u, 1)
    U = reshape(u, n, :)
    R = reshape(r, n, :)
    fill!(R, 0.0)
    for c in axes(cells, 2)
        reg = regions[c]
        for e in 1:3
            iszero(edgefactors[e, c]) && continue
            k, l = cells[en[1, e], c], cells[en[2, e], c]
            dx, dy = coord[1, l] - coord[1, k], coord[2, l] - coord[2, k]
            qh = d.q_elements[1, c] * dx + d.q_elements[2, c] * dy
            h = hypot(dx, dy)
            @views w.u[:, 1] .= U[:, k]
            @views w.u[:, 2] .= U[:, l]
            fill!(w.f, 0.0)
            edge_flux!(w.f, w.u, (k, l), reg, qh, i -> edge_dispersion(d, i, reg, c, qh, h), d)
            @views R[:, k] .+= edgefactors[e, c] .* w.f
            @views R[:, l] .-= edgefactors[e, c] .* w.f
        end
        for i in 1:3
            k = cells[i, c]
            fill!(w.f, 0.0)
            @views node_reaction!(w.f, U[:, k], k, reg, d)
            @views R[:, k] .+= nodefactors[i, c] .* w.f
        end
    end
    # Boundary terms over the halves of the boundary edges
    for f in axes(bfacenodes, 2), k in (bfacenodes[1, f], bfacenodes[2, f])
        ireg = bfaceregions[f]
        fill!(w.f, 0.0)
        @views boundary_terms!(w.f, U[:, k], k, ireg, d.boundary_flux[ireg, k], d)
        @views R[:, k] .+= (bfacelengths[f] / 2) .* w.f
    end
    return r
end

"""
    solve_potential(problem, u0, t0=0.0; ode=ode_function(problem, u0, t0)) -> Matrix{Float64}

Return a copy of the state `u0` (one row per unknown, one column per node) in which the
potential is computed by [`solve_potential!`](@ref) at time `t0`.
"""
function solve_potential(problem::TransportProblem, u0::AbstractMatrix, t0=0.0; ode=ode_function(problem, u0, t0))
    U = state_to_unknowns(u0, problem.data)
    state, f = ode
    solve_potential!(vec(U), problem, f, state, t0)
    return unknowns_to_state!(U, problem.data)
end

"""
    solve_potential!(u, problem, f, state, t) -> u

Solve the potential equation by Newton iteration for the concentrations given by the vector of
unknowns `u`, and replace the potential in `u` by the solution. With the Poisson formulation, the
equation is not solved, and the potential computed by the time integration is retained.

The Jacobian matrix is computed at the first iteration, and again only if the largest change of the
potential decreases by less than a factor of 10 from one iteration to the next.
"""
function solve_potential!(u, problem::TransportProblem, f, state, t; maxiters=50)
    # With the Poisson formulation, the potential is set by charge imbalances far below the
    # tolerances, which this solution would amplify.
    update_water_flux!(problem.data, u)
    problem.data.formulation == POISSON && return u
    nunknowns = problem.data.nspecies + 1
    scale = problem.scales[end]
    iφ = nunknowns:nunknowns:length(u)
    rhs = similar(u)
    jac = copy(f.jac_prototype)
    local factorization
    update_jacobian, δprevious = true, Inf
    for _ in 1:maxiters
        f.f(rhs, u, state, t)       # rhs = −residual, which vanishes in the rows of the potential
        if update_jacobian
            f.jac(jac, u, state, t)
            factorization = lu(jac[iφ, iφ])
        end
        δ = factorization \ rhs[iφ]
        # Damping limits the change of the potential to 10 thermal voltages per iteration
        δmax = maximum(abs, δ; init=0.0)
        damping = min(1.0, 10 * scale / δmax)
        u[iφ] .-= damping .* δ
        damping == 1 && δmax <= 1.0e-10 * scale && return u
        update_jacobian = damping < 1 || δmax > 0.1 * δprevious
        δprevious = δmax
    end
    return error("The potential equation could not be solved at t = $t s (no convergence in $maxiters iterations)")
end

@doc raw"""
    solve_transport(problem, u0, times; solver=:Rodas5P, linear_solver=:direct, reltol=1e-4, abstol=1e-6,
                    progress=false, first_step=nothing, final_potential=true,
                    ode=ode_function(problem, u0, times[1])) -> (Vector{Matrix{Float64}}, Float64)

Integrate the transport problem from the state `u0` (one row per unknown, one column per
node) at `times[1]`, and return the states at all `times`, the first of which corresponds
to `u0`, and the mean time step (s).

The size of the first time step (s) can be specified by `first_step`. By default, it is chosen by
OrdinaryDiffEq.jl, which starts from a very small step (10⁻⁶ s).

The semi-discrete system is a differential-algebraic system in mass-matrix form, because
the potential equation has no storage term. It is integrated by the method `solver` of
OrdinaryDiffEq.jl (one of [`SOLVERS`](@ref)) with adaptive time steps and error control,
and the time steps are set to end exactly at `times`. The relative error tolerance is
`reltol`, and the absolute tolerance of each species is `abstol` multiplied by its
largest concentration. The linear systems are solved by UMFPACK (`linear_solver=:direct`) or by
GMRES (`:iterative`, see [`IterativeSolver`](@ref)).

The potential is excluded from the error control. As an algebraic variable, it is
determined at each instant by the concentrations, and its accuracy therefore depends on
theirs. With the Poisson formulation, where the Debye length is much smaller than the grid
spacing, the potential responds to charge imbalances on the time scale
``\varepsilon / \sigma`` (see [`charge_relaxation_time`](@ref)), of the order of
``10^{-9}`` s. The inclusion of the potential in the error estimate would therefore force
time steps of this size after any perturbation. With the other formulations, the potential
equation is solved only approximately by the time integration, and the current density is
sensitive to the remaining error. The potential of the initial and returned states is
therefore computed by [`solve_potential!`](@ref). In models coupled with PhreeqcRM, the
concentrations are changed by the reactions after each integration, and the potential of the
returned states is not needed (`final_potential=false`).

The time integration does not guarantee non-negative concentrations. Negative values whose
magnitude is smaller than the absolute tolerance are accepted, whereas time steps that
produce larger negative concentrations are rejected and repeated with a smaller step.

The water flux is held constant over each time step, and the electroosmotic flow is
computed from the potentials at the start of the step (see [`update_water_flux!`](@ref)).
In a uniform column under voltage control, the electroosmotic flow depends only on the
fixed potentials of the boundaries, and this procedure is exact. Under current control, in a
column whose layers differ in hydraulic conductivity or electroosmotic permeability, or in two
dimensions, the error of the electroosmotic flow is of first order in the time step, and it is
small where the potential changes slowly over a time step.

The ODE function `ode` (see [`ode_function`](@ref)) can be reused in successive integrations of the
same problem.

With `progress=true`, the simulated fraction of the period and the elapsed time are
printed at intervals of [`PROGRESS_INTERVAL`](@ref) seconds.
"""
function solve_transport(
    problem::TransportProblem,
    u0::AbstractMatrix,
    times;
    solver::Symbol=:Rodas5P,
    linear_solver::Symbol=:direct,
    reltol=1.0e-4,
    abstol=1.0e-6,
    progress::Bool=false,
    first_step::Union{Real,Nothing}=nothing,
    final_potential::Bool=true,
    ode=ode_function(problem, u0, first(times)),
)
    algorithm = time_integrator(solver, linear_solver, problem)
    t = collect(Float64, times)
    nunknowns, nnodes = size(u0)
    U = state_to_unknowns(u0, problem.data)
    update_water_flux!(problem.data, U)
    state, f = ode
    u_start = solve_potential!(vec(U), problem, f, state, t[1])
    update_water_flux!(problem.data, u_start)
    water_update = electroosmosis_varies(problem.data)
    prob = SciMLBase.ODEProblem(f, u_start, (t[1], t[end]), state)
    atol = repeat(problem.scales .* abstol, nnodes)
    # The potential is excluded from the error control. With water dissociation, the unknown in the
    # position of OH- is also excluded, because c_OH is computed from c_H − c_OH.
    atol[nunknowns:nunknowns:end] .= Inf
    has_water_dissociation(problem.data) && (atol[(problem.data.iOH):nunknowns:end] .= Inf)
    # Lower bound of each unknown: −abstol for the concentrations, none for c_H − c_OH and for the
    # unknowns excluded from the error control
    lower = -atol
    has_water_dissociation(problem.data) && (lower[(problem.data.iH):nunknowns:end] .= -Inf)
    outofdomain(u, p, t) = any(u[k] < lower[k] for k in eachindex(u))
    report = Progress(t[1], t[end])
    sol = SciMLBase.solve(
        prob,
        algorithm;
        reltol=reltol,
        abstol=atol,
        isoutofdomain=outofdomain,
        saveat=t,
        tstops=t,
        callback=progress || water_update ? step_callback(report, problem.data; progress, water_update) : nothing,
        # The initial potential is computed above; the default check would compare
        # the residuals of the Dirichlet rows (penalty method) with the tolerances.
        initializealg=SciMLBase.NoInit(),
        (first_step === nothing ? (;) : (; dt=first_step))...,
    )
    @debug @sprintf(
        "Time integration from t = %.6g s to %.6g s: %d time steps, %d rejected steps, %d Jacobian evaluations",
        t[1],
        sol.t[end],
        sol.stats.naccept,
        sol.stats.nreject,
        sol.stats.njacs
    )
    SciMLBase.successful_retcode(sol) ||
        error("The time integration stopped at t = $(sol.t[end]) s (return code $(sol.retcode))")
    # The first state is u_start, for which the potential has been computed
    if final_potential
        for k in 2:length(sol.u)
            solve_potential!(sol.u[k], problem, f, state, sol.t[k])
        end
    end
    states = [unknowns_to_state!(reshape(u, nunknowns, nnodes), problem.data) for u in sol.u]
    return states, (t[end] - t[1]) / sol.stats.naccept
end

@doc raw"""
    solve_steady(problem, u0, electroneutral; progress=false) -> Matrix{Float64}

Compute the steady state of the transport problem by Newton's method, starting from the
state `u0` (one row per unknown, one column per node), and return it in the same form.
`electroneutral` has one value per node; `progress=true` shows the progress of the
continuation.

With the Electroneutrality formulation, the potential equation at steady state is the sum of
the mass balances weighted by the charge numbers, and the system is singular. At the nodes
where `electroneutral` is true, this equation is therefore replaced by local
electroneutrality, ``\sum_i z_i c_i = 0``, imposed by a penalty term.

Newton's method is combined with a continuation in the effective diffusion coefficients,
``D_i^*(\lambda) = (1 - \lambda) \bar{D}^* + \lambda D_i^*``, where ``\bar{D}^*`` is the mean
coefficient of the species in each domain and ``\lambda`` increases from 0 to 1. In two
dimensions, the transverse dispersion coefficients of each triangle, which may depend on the
species, are changed in the same way. The solution
for ``\lambda = 0`` starts from `u0` with negative concentrations set to zero, and its first
updates are damped; each further step starts from the previous solution. The step of
``\lambda`` is doubled after convergence and halved otherwise (see [`steady_newton!`](@ref)).
An error is raised if Newton's method does not converge for ``\lambda = 0`` or if the step
falls below ``10^{-4}``.

The water flux is held at its value for `u0` during the continuation. If the electroosmotic flow
depends on the potential inside the model, the flow and the potential are then computed by Picard
iteration: the water flux is updated from the computed potential, and the transport equations are
solved again, until the solution no longer changes.
"""
function solve_steady(
    problem::TransportProblem, u0::AbstractMatrix, electroneutral::AbstractVector{Bool}; progress::Bool=false
)
    d = problem.data
    update_water_flux!(d, u0)
    data = steady_data(d, electroneutral)
    nunknowns, nnodes = size(u0)
    # Mean effective diffusion coefficient of each domain and mean transverse dispersion
    # coefficient of each triangle
    Deff_mean = sum(d.Deff; dims=1) ./ d.nspecies
    DT_mean = sum(d.transverse; dims=1) ./ d.nspecies
    function set_coefficients!(λ)
        data.Deff .= (1 - λ) .* Deff_mean .+ λ .* d.Deff
        isempty(d.transverse) || (data.transverse .= (1 - λ) .* DT_mean .+ λ .* d.transverse)
        return nothing
    end
    newton = SteadyNewton(npp_system(problem.system.grid, data), data, problem.scales, nnodes)
    # c_H − c_OH may be negative, and c_OH is computed from it (water dissociation)
    has_water_dissociation(d) && (reshape(newton.concentration, nunknowns, :)[[d.iH, d.iOH], :] .= false)
    # Initial state, without negative concentrations
    u = vec(state_to_unknowns(u0, d))
    u[newton.concentration] .= max.(u[newton.concentration], 0.0)
    report = Progress(0.0, 1.0)
    set_coefficients!(0.0)
    # The initial state may be far from the steady state, for example across a front of H+
    # and OH-; the first steps of Newton's method are therefore damped
    iterations = steady_newton!(u, newton; damping=0.5)
    iterations > 0 || error("The steady state could not be computed: no convergence for equal diffusion coefficients")
    λ, Δλ, steps = 0.0, 0.1, 0
    while λ < 1
        λ_next = min(λ + Δλ, 1.0)
        set_coefficients!(λ_next)
        trial = copy(u)
        n = steady_newton!(trial, newton)
        if n > 0
            u, λ, steps, iterations = trial, λ_next, steps + 1, iterations + n
            Δλ *= 2
            @debug @sprintf("Continuation step completed: λ = %.4g, %d Newton iterations", λ, n)
        else
            Δλ /= 2
            @debug @sprintf("No convergence at λ = %.4g: continuation step reduced to %.4g", λ_next, Δλ)
            Δλ >= 1.0e-4 || error(
                "The steady state could not be computed: no convergence of the continuation in the diffusion " *
                "coefficients beyond λ = $λ (0 to 1)",
            )
        end
        progress && show_continuation!(report, λ, steps, iterations)
    end
    # Picard iteration for the electroosmotic flow, which depends on the computed potential
    updates, converged = 0, !electroosmosis_varies(d)
    while !converged
        updates < 50 || error("The steady state could not be computed: the electroosmotic flow does not converge")
        previous = copy(u)
        update_water_flux!(data, u)
        n = steady_newton!(u, newton)
        n > 0 || error("The steady state could not be computed: no convergence with the updated electroosmotic flow")
        updates, iterations = updates + 1, iterations + n
        change = maximum(k -> abs(u[k] - previous[k]) / newton.scale[k], eachindex(u))
        @debug @sprintf(
            "Electroosmotic flow updated (%d): largest relative change of the solution %.3g", updates, change
        )
        converged = change <= 1.0e-8
    end
    @info @sprintf(
        "Steady-state simulation completed: %d continuation steps, %d Newton iterations, %.1f s elapsed",
        steps,
        iterations,
        time() - report.start
    )
    return unknowns_to_state!(reshape(u, nunknowns, nnodes), d)
end

# Data required by Newton's method for the steady-state solution: the VoronoiFVM system, its
# callback data for the steady state, the linear solver (UMFPACK), a characteristic scale for
# each unknown, and a mask identifying the unknowns that are required to be non-negative (the
# concentrations).
struct SteadyNewton{S,C}
    system::S
    data::NPPData
    linear::C
    scale::Vector{Float64}
    concentration::Vector{Bool}
end

function SteadyNewton(system, data, scales, nnodes)
    nunknowns = length(scales)
    n = nunknowns * nnodes
    linear = LinearSolve.init(
        LinearSolve.LinearProblem(sparse(1:n, 1:n, ones(n)), zeros(n)), UMFPACKFactorization(); verbose=false
    )
    concentration = [mod1(k, nunknowns) < nunknowns for k in 1:n]
    return SteadyNewton(system, data, linear, repeat(scales, nnodes), concentration)
end

@doc raw"""
    steady_newton!(u, newton; damping=1.0, maxiters=30, tolerance=1e-10) -> Int

Solve the steady equations by Newton's method, starting from the state vector `u`, which is
replaced by the solution. Return the number of iterations, or 0 if the method does not
converge in `maxiters` iterations.

The step of each iteration is the Newton update multiplied by a factor ``\alpha \le 1``.
The factor is reduced so that no concentration falls below ``-\epsilon s_k``, where
``s_k`` is the characteristic scale of the unknown and ``\epsilon = 10^{-10}``: each
concentration moves at most 99 % of the way to this bound (fraction to the boundary). The
equations can have non-physical solutions with negative concentrations; starting from
non-negative concentrations, the iteration remains on the physical branch. With water
dissociation, the limit does not apply to H⁺ and OH⁻, whose concentrations are computed from
their difference and are always positive. The factor is further limited by `damping`, which is
multiplied by 1.5 at each iteration up to 1. The iteration has converged when the full
Newton update is smaller than `tolerance` times the scales of all unknowns.
"""
function steady_newton!(u, newton::SteadyNewton; damping=1.0, maxiters=30, tolerance=1.0e-10)
    (; system, data, linear, scale, concentration) = newton
    ϵ = 1.0e-10
    for iteration in 1:maxiters
        residual, jacobian = VoronoiFVM.evaluate_residual_and_jacobian(system, reshape(u, system))
        A, b = sparse(jacobian), VoronoiFVM.dofs(residual)
        if has_applied_current(data)
            n = data.nspecies + 1
            R, U = reshape(b, n, :), reshape(u, n, :)
            P, C = compartment_matrices(R, U, data)
            compartment_equations!(R, U, data)
            A = P * A + C
        end
        linear.A, linear.b = A, b
        solution = LinearSolve.solve!(linear)
        SciMLBase.successful_retcode(solution) || return 0
        δ = solution.u                  # u − δ is the Newton iterate
        α = damping
        for k in eachindex(u)
            concentration[k] && δ[k] > 0 || continue
            α = min(α, 0.99 * (u[k] + ϵ * scale[k]) / δ[k])
        end
        update = maximum(k -> abs(δ[k]) / scale[k], eachindex(δ))
        isfinite(update) || return 0
        u .-= α .* δ
        α == 1 && update <= tolerance && return iteration
        damping = min(1.0, 1.5 * damping)
    end
    return 0
end

# Contains a copy of `d` with independent effective diffusion and transverse dispersion
# coefficients, updated during continuation, and the nodes at which local electroneutrality
# is enforced. The water flux is shared with `d`.
function steady_data(d::NPPData, electroneutral::AbstractVector{Bool})
    replaced = Dict(
        :Deff => copy(d.Deff), :transverse => copy(d.transverse), :electroneutral => Vector{Bool}(electroneutral)
    )
    return NPPData((get(replaced, name, getfield(d, name)) for name in fieldnames(NPPData))...)
end
