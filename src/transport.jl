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
# where rᵢ is the rate of the built-in reactions. With water dissociation, the rate
# r = n k (c_H c_OH − K_w) is subtracted from the mass balances of H+ and OH-; rᵢ = 0 for the
# other species. The reactions computed by PhreeqcRM are not part of these equations (see
# src/coupling.jl).
# where q is the water flux, i.e., the sum of the Darcy flux −K_h ∇h (pressure-driven flow) and of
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
# At a boundary with an electrode compartment (well-mixed solution of volume V per
# cross-sectional area A), the boundary node represents the compartment:
#     (V/A) ∂cᵢ/∂t + Jᵢ·ν + (Q/A + q_out) cᵢ = Rᵢ / A
# with ν the outward normal of the compartment toward the column, Q the flushing rate, q_out
# the water flux into the compartment (which overflows; the compartment
# upstream is refilled with deionised water) and Rᵢ the production by electrolysis. Under
# current control, Rᵢ follows from the applied current; under voltage control, from the
# current through the edge next to the compartment (see `electrode_production!`).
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
const CLOSED_BOUNDARY = 4         # NoFlux: impermeable to solute transport

boundary_type(::Reservoir) = FIXED_BOUNDARY
boundary_type(::Compartment) = COMPARTMENT_BOUNDARY
boundary_type(::Union{Inflow,Outflow}) = ADVECTIVE_BOUNDARY
boundary_type(::NoFlux) = CLOSED_BOUNDARY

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
    depth::Vector{Float64}          # compartment volume per cross-sectional area V/A (m)
    flushing::Vector{Float64}       # flushing rate per cross-sectional area Q/A (m s⁻¹)
    production::Matrix{Float64}     # production by electrolysis R/A (mol m⁻² s⁻¹), species × region
    electrode_current::Vector{Bool} # production from the current of the adjacent edge
    h_boundary::Vector{Float64}     # length of the edge next to each boundary region (m)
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
    # Water dissociation (see `WaterDissociation`)
    water_rate::Float64             # rate constant k (m³ mol⁻¹ s⁻¹), zero without the reaction
    water_Kw::Float64               # ionic product of water K_w (mol² m⁻⁶)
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
    D = d.Deff[i, r]
    Dh = D + D_D
    z = iszero(Dh) ? d.z[i] : d.z[i] * D / Dh
    return sg_flux(Dh, z, c_k, c_l, Δψ, qh)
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
        return edge_flux!(f, u, r, VoronoiFVM.project(edge, (q,)), Returns(d.dispersivity[r] * abs(q)), d)
    end
    c = edge.icell
    qh = VoronoiFVM.project(edge, (d.q_elements[1, c], d.q_elements[2, c]))
    h = VoronoiFVM.meas(edge)
    return edge_flux!(f, u, r, qh, i -> edge_dispersion(d, i, r, c, qh, h), d)
end

# Fluxes along an edge of a cell of domain r, multiplied by the edge length, with qh the
# product of the water flux and the edge vector, and dispersion(i) the mechanical dispersion
# coefficient of species i along the edge
function edge_flux!(f, u, r, qh, dispersion, d::NPPData)
    iφ = d.nspecies + 1
    Δψ = d.f_RT * (u[iφ, 2] - u[iφ, 1])
    charge_flux = zero(Δψ)
    for i in 1:(d.nspecies)
        f[i] = species_edge_flux(d, i, r, u[i, 1], u[i, 2], Δψ, qh, dispersion(i))
        charge_flux += d.z[i] * f[i]
    end
    if d.formulation == POISSON
        f[iφ] = d.ε_F[r] * (u[iφ, 1] - u[iφ, 2])
    elseif d.formulation == ELECTRONEUTRALITY
        f[iφ] = charge_flux
    else
        f[iφ] = u[iφ, 1] - u[iφ, 2]
    end
    return nothing
end

function npp_storage!(f, u, node, d::NPPData)
    n = d.porosity[node.region]
    for i in 1:(d.nspecies)
        f[i] = n * u[i]
    end
    return nothing
end

npp_reaction!(f, u, node, d::NPPData) = node_reaction!(f, u, node.index, node.region, d)

# Reaction terms of node k in a cell of domain r: the rate of water dissociation in the mass
# balances of H+ and OH-, the charge density in the Poisson equation, local electroneutrality
# at steady state, and the penalty term that sets φ = 0 at the reference node
function node_reaction!(f, u, k, r, d::NPPData)
    iφ = d.nspecies + 1
    if d.water_rate > 0
        rate = d.porosity[r] * water_dissociation_rate(u, d)
        f[d.iH] += rate
        f[d.iOH] += rate
    end
    if d.formulation == POISSON
        f[iφ] = -d.porosity[r] * sum(d.z[i] * u[i] for i in 1:(d.nspecies))
    elseif !isempty(d.electroneutral) && d.electroneutral[k]
        # The penalty factor makes the charge balance of the node negligible, so that
        # electroneutrality replaces it, as the fixed values replace the equations at the
        # boundaries
        f[iφ] += PENALTY * sum(d.z[i] * u[i] for i in 1:(d.nspecies))
    end
    k == d.reference && (f[iφ] += PENALTY * u[iφ])
    return nothing
end

# Rate of water dissociation per unit volume of water, k (c_H c_OH − K_w) (mol m⁻³ s⁻¹),
# positive for the recombination of H+ and OH-
water_dissociation_rate(u, d::NPPData) = d.water_rate * (u[d.iH] * u[d.iOH] - d.water_Kw)

function npp_bstorage!(f, u, bnode, d::NPPData)
    ireg = bnode.region
    if d.boundary[ireg] == COMPARTMENT_BOUNDARY
        for i in 1:(d.nspecies)
            f[i] = d.depth[ireg] * u[i]
        end
    end
    return nothing
end

function npp_bcondition!(f, u, bnode, d::NPPData)
    ireg = bnode.region
    return boundary_terms!(f, u, ireg, outward_water_flux(d, ireg, bnode.index), d)
end

# Water flux out of the model at node k of boundary region ireg: in one dimension, the
# uniform water flux (region 1 at the left end, region 2 at the right end of the column); in
# two dimensions, the flux computed by the flow solution
function outward_water_flux(d::NPPData, ireg, k)
    isempty(d.boundary_flux) || return d.boundary_flux[ireg, k]
    return ireg == 1 ? -d.q_water[] : d.q_water[]
end

@doc raw"""
    electrode_production!(f, u, data)

Add to the residual vector `f` the production of H⁺ at the anode and of OH⁻ at the
cathode by water electrolysis, for the electrode compartments under voltage control and the
state vector `u`. The electrode current density is set equal to the ionic current density
through the edge adjacent to the compartment node, ``i = F \sum_j z_j J_j``, so that the
compartment remains electroneutral. The current density is positive at the anode, where
the current enters the column.
"""
function electrode_production!(f, u, d::NPPData)
    n = d.nspecies + 1
    nnodes = length(u) ÷ n
    for ireg in 1:2
        d.electrode_current[ireg] || continue
        k, l = ireg == 1 ? (1, 2) : (nnodes - 1, nnodes)   # edge from k to l
        h = d.h_boundary[ireg]
        r = d.cell_region[k]
        uk(s) = u[(k - 1) * n + s]
        ul(s) = u[(l - 1) * n + s]
        Δψ = d.f_RT * (ul(n) - uk(n))
        qh = d.q_water[] * h
        D_D = d.dispersivity[r] * abs(d.q_water[])
        current = sum(d.z[s] * species_edge_flux(d, s, r, uk(s), ul(s), Δψ, qh, D_D) for s in 1:(d.nspecies)) / h
        # Current from the electrode into the column (mol m⁻² s⁻¹ of charge)
        i = ireg == 1 ? current : -current
        node = ireg == 1 ? k : l
        f[(node - 1) * n + d.iH] -= max(i, zero(i))
        f[(node - 1) * n + d.iOH] -= max(-i, zero(i))
    end
    return f
end

function npp_generic!(f, u, system, d::NPPData)
    fill!(f, zero(eltype(f)))
    return electrode_production!(f, u, d)
end

# Sparsity of `electrode_production!`: rows of H+ and OH- of the compartment node, columns of
# all unknowns of the two nodes of the adjacent edge
function npp_generic_sparsity(system)
    d = system.physics.data
    n = d.nspecies + 1
    nnodes = VoronoiFVM.num_dof(system) ÷ n
    rows, cols = Int[], Int[]
    for ireg in 1:2
        d.electrode_current[ireg] || continue
        k, l = ireg == 1 ? (1, 2) : (nnodes - 1, nnodes)
        node = ireg == 1 ? k : l
        for s in (d.iH, d.iOH), j in (k, l), r in 1:n
            push!(rows, (node - 1) * n + s)
            push!(cols, (j - 1) * n + r)
        end
    end
    return sparse(rows, cols, trues(length(rows)), n * nnodes, n * nnodes)
end

# Terms of the boundary region `ireg`, with q_normal the water flux out of the model. Fixed
# values (Dirichlet conditions) are imposed by a penalty, as in VoronoiFVM.
function boundary_terms!(f, u, ireg, q_normal, d::NPPData)
    q_out, q_in = max(q_normal, 0.0), max(-q_normal, 0.0)
    btype = d.boundary[ireg]
    for i in 1:(d.nspecies)
        if btype == FIXED_BOUNDARY
            f[i] += PENALTY * (u[i] - d.bvalues[i, ireg])
        elseif btype == COMPARTMENT_BOUNDARY
            f[i] += (d.flushing[ireg] + q_out) * u[i] - d.production[i, ireg]
        elseif btype == ADVECTIVE_BOUNDARY
            f[i] += q_out * u[i] - q_in * d.bvalues[i, ireg]
        end
    end
    # Water dissociation in the solution of an electrode compartment
    if btype == COMPARTMENT_BOUNDARY && d.water_rate > 0
        rate = d.depth[ireg] * water_dissociation_rate(u, d)
        f[d.iH] += rate
        f[d.iOH] += rate
    end
    iφ = d.nspecies + 1
    if d.fixed_potential[ireg]
        f[iφ] += PENALTY * (u[iφ] - d.bvalues[iφ, ireg])
    else
        # Applied current density i: inflow i / F of the charge equation
        f[iφ] -= d.bvalues[iφ, ireg] / FARADAY
    end
    return nothing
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
                     reference=0, water_dissociation=nothing)

Assemble the Nernst–Planck system of the `species` on the one- or two-dimensional `grid`,
using the formulation `potential` for the electric potential. The vector `media` contains the porous
medium properties of each domain. The vector `scales` contains the characteristic scale of each unknown.

The vector `conditions` contains the boundary condition of each boundary region, and
`bvalues` the corresponding boundary values, as a matrix with one row per unknown (the
``N`` concentrations and the potential) and one column per boundary region. Each column
contains the concentrations of the reservoir or of the inflowing water, and either the
potential (V) or the current density applied at the boundary (A m⁻²). The concentrations
are not used at the other types of boundaries, and the current density is zero at the
electrically insulating boundaries (inflow, outflow and impermeable boundaries).

At electrode compartments, `depth` is the ratio ``V/A`` (m) of the volume ``V`` (m³) of the
compartment to the cross-sectional area ``A`` (m²), `flushing` is the flushing rate per
unit area ``Q/A`` (m s⁻¹), and `production` is the production by electrolysis per unit area
``R/A`` (mol m⁻² s⁻¹), given as a matrix with one row per species and one column per
region. In the regions where `electrode_current` is true, which correspond to compartments
under voltage control, the production is instead computed from the current (see
[`electrode_production!`](@ref)).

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
with this index. Electrode compartments are implemented on one-dimensional grids only.

If `water_dissociation` is specified using [`WaterDissociation`](@ref), the reaction rate is 
included as a source term in the mass balances of H⁺ and OH⁻ at every node and in the electrode 
compartments. Both H+ and OH- must therefore be included in `species`.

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
    water_dissociation::Union{WaterDissociation,Nothing}=nothing,
)
    nspecies, ncells, nnodes = length(species), num_cells(grid), size(grid[Coordinates], 2)
    one_dimensional = dim_space(grid) == 1
    x = one_dimensional ? vec(grid[Coordinates]) : Float64[]
    index(name) = something(findfirst(s -> s.name == name, species), 0)
    water_dissociation === nothing ||
        index("H+") > 0 && index("OH-") > 0 ||
        throw(ArgumentError("WaterDissociation requires the species H+ and OH-"))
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
        one_dimensional ? [x[2] - x[1], x[end] - x[end - 1]] : Float64[],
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
        water_dissociation === nothing ? 0.0 : water_dissociation.rate,
        water_dissociation === nothing ? 0.0 : ionic_product(water_dissociation),
        Bool[],
    )
    geometry = one_dimensional ? x : residual_geometry(grid)
    return TransportProblem(npp_system(grid, data), data, Vector{Float64}(scales), geometry)
end

# VoronoiFVM system of the Nernst–Planck equations with the callback data `data`. The
# production at compartments under voltage control couples the compartment node with its
# neighbour; it is assembled by VoronoiFVM as a generic operator.
function npp_system(grid::ExtendableGrid, data::NPPData)
    generic = any(data.electrode_current) ? (; generic=npp_generic!, generic_sparsity=npp_generic_sparsity) : (;)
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
        generic...,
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
function time_integrator(solver::Symbol)
    solver === :Rodas5P && return Rodas5P(; linsolve=UMFPACKFactorization())
    solver === :FBDF && return FBDF(; linsolve=UMFPACKFactorization())
    return throw(ArgumentError("Unknown solver :$solver; the available solvers are $(join(repr.(SOLVERS), ", "))"))
end

"""
    ode_function(problem, u0, t0) -> (state, f)

Create the VoronoiFVM system state and the ODE function of the semi-discrete transport
problem. The ODE function provides the right-hand side, the Jacobian and the mass matrix;
the sparsity pattern of the Jacobian is determined from the state `u0` at time `t0`.
"""
function ode_function(problem::TransportProblem, u0::AbstractMatrix, t0)
    nunknowns = size(u0, 1)
    # Only the warnings of VoronoiFVM are shown: with voltage-controlled compartments, it
    # also reports the time required to prepare the generic operator
    state = with_logger(MinLevelLogger(current_logger(), Logging.Warn)) do
        return VoronoiFVM.SystemState(problem.system)
    end
    # Detect the Jacobian sparsity pattern at a state with positive concentrations. Where all
    # concentrations vanish, the flux derivatives with respect to the potential also vanish,
    # and the corresponding nonzero entries would be missed.
    jacval = Matrix{Float64}(u0)
    jacval[1:(nunknowns - 1), :] .= problem.scales[1:(nunknowns - 1)]
    vfvm = SciMLBase.ODEFunction(state; jacval=vec(jacval), tjac=t0)
    # VoronoiFVM computes the Jacobian whenever it evaluates the right-hand side. Since
    # Rosenbrock and BDF methods require more frequent right-hand-side evaluations than
    # Jacobian evaluations, the residual is computed separately (see `residual!`).
    workspace = ResidualWorkspace(nunknowns)
    rhs!(du, u, p, t) = (residual!(du, u, problem, workspace); du .*= -1; nothing)
    f = SciMLBase.ODEFunction(rhs!; jac=vfvm.jac, jac_prototype=vfvm.jac_prototype, mass_matrix=vfvm.mass_matrix)
    return state, f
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
function residual!(r, u, problem::TransportProblem{Vector{Float64}}, w::ResidualWorkspace)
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
        edge_flux!(w.f, w.u, reg, q * h, Returns(d.dispersivity[reg] * abs(q)), d)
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
        @views boundary_terms!(w.f, U[:, j], ireg, outward_water_flux(d, ireg, j), d)
        @views R[:, j] .+= w.f
    end
    electrode_production!(r, u, d)
    return r
end

function residual!(r, u, problem::TransportProblem{<:NamedTuple}, w::ResidualWorkspace)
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
            k, l = cells[en[1, e], c], cells[en[2, e], c]
            dx, dy = coord[1, l] - coord[1, k], coord[2, l] - coord[2, k]
            qh = d.q_elements[1, c] * dx + d.q_elements[2, c] * dy
            h = hypot(dx, dy)
            @views w.u[:, 1] .= U[:, k]
            @views w.u[:, 2] .= U[:, l]
            fill!(w.f, 0.0)
            edge_flux!(w.f, w.u, reg, qh, i -> edge_dispersion(d, i, reg, c, qh, h), d)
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
        @views boundary_terms!(w.f, U[:, k], ireg, d.boundary_flux[ireg, k], d)
        @views R[:, k] .+= (bfacelengths[f] / 2) .* w.f
    end
    return r
end

"""
    solve_potential(problem, u0, t0=0.0) -> Matrix{Float64}

Return a copy of the state `u0` (one row per unknown, one column per node) in which the
potential is computed by [`solve_potential!`](@ref) at time `t0`.
"""
function solve_potential(problem::TransportProblem, u0::AbstractMatrix, t0=0.0)
    state, f = ode_function(problem, u0, t0)
    u = solve_potential!(vec(Matrix{Float64}(u0)), problem, f, state, t0)
    return reshape(u, size(u0))
end

"""
    solve_potential!(u, problem, f, state, t) -> u

Solve the potential equation by Newton iteration for the concentrations in the state vector
`u`, and replace the potential in `u` by the solution. With the Poisson formulation, the
equation is not solved, and the potential computed by the time integration is retained.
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
    for _ in 1:maxiters
        f.f(rhs, u, state, t)       # rhs = −residual, which vanishes in the rows of the potential
        f.jac(jac, u, state, t)
        δ = jac[iφ, iφ] \ rhs[iφ]
        # Damping limits the change of the potential to 10 thermal voltages per iteration
        δmax = maximum(abs, δ; init=0.0)
        damping = min(1.0, 10 * scale / δmax)
        u[iφ] .-= damping .* δ
        damping == 1 && δmax <= 1.0e-10 * scale && return u
    end
    return error("The potential equation could not be solved at t = $t s (no convergence in $maxiters iterations)")
end

@doc raw"""
    solve_transport(problem, u0, times; solver=:Rodas5P, reltol=1e-4, abstol=1e-6, progress=false)
        -> Vector{Matrix{Float64}}

Integrate the transport problem from the state `u0` (one row per unknown, one column per
node) at `times[1]`, and return the states at all `times`, the first of which corresponds
to `u0`.

The semi-discrete system is a differential-algebraic system in mass-matrix form, because
the potential equation has no storage term. It is integrated by the method `solver` of
OrdinaryDiffEq.jl (one of [`SOLVERS`](@ref)) with adaptive time steps and error control,
and the time steps are set to end exactly at `times`. The relative error tolerance is
`reltol`, and the absolute tolerance of each species is `abstol` multiplied by its
largest concentration.

The potential is excluded from the error control. As an algebraic variable, it is
determined at each instant by the concentrations, and its accuracy therefore depends on
theirs. With the Poisson formulation, where the Debye length is much smaller than the grid
spacing, the potential responds to charge imbalances on the time scale
``\varepsilon / \sigma`` (see [`charge_relaxation_time`](@ref)), of the order of
``10^{-9}`` s. The inclusion of the potential in the error estimate would therefore force
time steps of this size after any perturbation. With the other formulations, the potential
equation is solved only approximately by the time integration, and the current density is
sensitive to the remaining error. The potential of the initial and returned states is
therefore computed by [`solve_potential!`](@ref).

The time integration does not guarantee non-negative concentrations. Negative values whose
magnitude is smaller than the absolute tolerance are accepted, whereas time steps that
produce larger negative concentrations are rejected and repeated with a smaller step.

The water flux is held constant over each time step, and the electroosmotic flow is
computed from the potentials at the start of the step (see [`update_water_flux!`](@ref)).
In a uniform column under voltage control, the electroosmotic flow depends only on the
fixed potentials of the boundaries, and this procedure is exact. Under current control, in a
column whose layers differ in hydraulic conductivity or electroosmotic permeability, or in two
dimensions,
the error of the electroosmotic flow is of first order in the time step, and it is small
where the potential changes slowly over a time step.

With `progress=true`, the simulated fraction of the period and the elapsed time are
printed at intervals of [`PROGRESS_INTERVAL`](@ref) seconds.
"""
function solve_transport(
    problem::TransportProblem,
    u0::AbstractMatrix,
    times;
    solver::Symbol=:Rodas5P,
    reltol=1.0e-4,
    abstol=1.0e-6,
    progress::Bool=false,
)
    algorithm = time_integrator(solver)
    t = collect(Float64, times)
    nunknowns, nnodes = size(u0)
    update_water_flux!(problem.data, u0)
    state, f = ode_function(problem, u0, t[1])
    u_start = solve_potential!(vec(Matrix{Float64}(u0)), problem, f, state, t[1])
    update_water_flux!(problem.data, u_start)
    water_update = electroosmosis_varies(problem.data)
    prob = SciMLBase.ODEProblem(f, u_start, (t[1], t[end]), state)
    atol = repeat(problem.scales .* abstol, nnodes)
    atol[nunknowns:nunknowns:end] .= Inf   # potential excluded from the error control
    # Lower bound of each unknown: −abstol for the concentrations, none for the potential
    lower = [mod1(k, nunknowns) < nunknowns ? -atol[k] : -Inf for k in eachindex(atol)]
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
    return [reshape(solve_potential!(u, problem, f, state, tk), nunknowns, nnodes) for (u, tk) in zip(sol.u, sol.t)]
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
    newton = SteadyNewton(npp_system(problem.system.grid, data), problem.scales, nnodes)
    # Initial state, without negative concentrations
    u = vec(Matrix{Float64}(u0))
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
    return reshape(u, nunknowns, nnodes)
end

# Data required by Newton's method for the steady-state solution: the VoronoiFVM system
# with the steady-state callback data, the linear solver (UMFPACK), a characteristic
# scale for each unknown, and a mask identifying the concentrations in the
# state vector.
struct SteadyNewton{S,C}
    system::S
    linear::C
    scale::Vector{Float64}
    concentration::Vector{Bool}
end

function SteadyNewton(system, scales, nnodes)
    nunknowns = length(scales)
    n = nunknowns * nnodes
    linear = LinearSolve.init(
        LinearSolve.LinearProblem(sparse(1:n, 1:n, ones(n)), zeros(n)), UMFPACKFactorization(); verbose=false
    )
    concentration = [mod1(k, nunknowns) < nunknowns for k in 1:n]
    return SteadyNewton(system, linear, repeat(scales, nnodes), concentration)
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
equations have non-physical solutions with negative concentrations; for example, the
equilibrium of water dissociation, ``c_\mathrm{H} c_\mathrm{OH} = K_w``, is also satisfied
by two negative concentrations. Starting from non-negative concentrations, the iteration
remains on the physical branch. The factor is further limited by `damping`, which is
multiplied by 1.5 at each iteration up to 1. The iteration has converged when the full
Newton update is smaller than `tolerance` times the scales of all unknowns.
"""
function steady_newton!(u, newton::SteadyNewton; damping=1.0, maxiters=30, tolerance=1.0e-10)
    (; system, linear, scale, concentration) = newton
    ϵ = 1.0e-10
    for iteration in 1:maxiters
        residual, jacobian = VoronoiFVM.evaluate_residual_and_jacobian(system, reshape(u, system))
        linear.A = sparse(jacobian)
        linear.b = VoronoiFVM.dofs(residual)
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
