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
#     n ∂cᵢ/∂t + ∇·Jᵢ = 0,    Jᵢ = −(Dᵢ* + D_D^L) ∇cᵢ − Dᵢ* zᵢ cᵢ ∇ψ + q cᵢ,
#     Dᵢ* = n τ Dᵢ,  ψ = F φ / (R T),  D_D^L = α_L |q|
# where q is the water flux, i.e., the sum of the Darcy flux −K_h ∇h (pressure-driven flow) and of
# the electroosmotic flux −k_eo ∇φ, and D_D^L the longitudinal mechanical dispersion coefficient.
# Both dispersion models give a coefficient proportional to |q|: α_L is the longitudinal
# dispersivity of `Dispersivity` and half the grain diameter of `CompoundSpecific`. The
# mechanical dispersion acts on the concentration gradient only.
# In one dimension, the water flux is uniform, and its
# integration over the column gives
#     q = [K_h (h(0) − h(L)) + k_eo (φ(0) − φ(L))] / L
# The Darcy flux is constant; the electroosmotic flux is the mean of −k_eo ∂φ/∂x over the
# column (Masi et al., 2017, Eq. 8).
# At a boundary with an electrode compartment (well-mixed solution of volume V per
# cross-sectional area A), the boundary node represents the compartment:
#     (V/A) ∂cᵢ/∂t + Jᵢ·ν + (Q/A + q_out) cᵢ = Rᵢ / A
# with ν the outward normal of the compartment toward the column, Q the flushing rate, q_out
# the water flux into the compartment (which overflows; the compartment
# upstream is refilled with deionised water) and Rᵢ the production by electrolysis. Under
# current control, Rᵢ follows from the applied current; under voltage control, from the
# current through the edge next to the compartment (see `electrode_production!`).
# When an outflow boundary is present, the solutes leave the domain with the water only, J·ν = q_out c,
# with q_out ≥ 0 the water flux out of the domain; the electric current across the boundary is zero.
# One of the following equations is solved for the potential:
#     −∇·((ε_eff / F) ∇φ) = n Σᵢ zᵢ cᵢ          Poisson equation divided by F
#     ∇·(Σᵢ zᵢ Jᵢ) = 0                         charge conservation divided by F
#     −∇·(∇φ) = 0                              Laplace equation (uniform conductivity)
# The formulation is selected at run time by a field of the callback data, so that all
# formulations share the compiled code of the time integration.

"""
    PROGRESS_INTERVAL

Minimum wall-clock time (s) between two successive updates of the progress line, which is
shown during a run when `progress=true`. The default value is 0.5 s; it can be changed by
assignment, for example `SimEK.PROGRESS_INTERVAL[] = 5.0`.
"""
const PROGRESS_INTERVAL = Ref(0.5)

# Codes of the formulations of the potential equation in NPPData
const POISSON = 1
const ELECTRONEUTRALITY = 2
const LAPLACE = 3

formulation_code(::Poisson) = POISSON
formulation_code(::Electroneutrality) = ELECTRONEUTRALITY
formulation_code(::Laplace) = LAPLACE

"Parameters of the transport problem that are passed to the VoronoiFVM callback functions."
struct NPPData
    nspecies::Int
    formulation::Int            # POISSON, ELECTRONEUTRALITY or LAPLACE
    porosity::Float64
    Deff::Vector{Float64}       # n τ D (m² s⁻¹)
    dispersivity::Float64       # α_L (m), with D_D^L = α_L |q| (see `longitudinal_dispersivity`)
    z::Vector{Float64}
    f_RT::Float64               # F / (R T) (V⁻¹)
    ε_F::Float64                # ε_eff / F (mol V⁻¹ m⁻¹)
    bvalues::Matrix{Float64}    # boundary values (unknown × boundary region), see TransportProblem
    fixed_potential::Vector{Bool}   # per boundary region: potential (true) or current density (false)
    compartment::Vector{Bool}       # per boundary region: electrode compartment
    outflow::Vector{Bool}           # per boundary region: outflow boundary
    depth::Vector{Float64}          # compartment volume per cross-sectional area V/A (m)
    flushing::Vector{Float64}       # flushing rate per cross-sectional area Q/A (m s⁻¹)
    production::Matrix{Float64}     # production by electrolysis R/A (mol m⁻² s⁻¹), species × region
    keo_L::Float64                  # electroosmotic permeability / column length (m V⁻¹ s⁻¹)
    q_darcy::Float64                # Darcy flux K_h (h(0) − h(L)) / L (m s⁻¹)
    q_water::Base.RefValue{Float64} # water flux q (m s⁻¹), see `update_water_flux!`
    electrode_current::Vector{Bool} # per region: production from the current of the adjacent edge
    h_boundary::Vector{Float64}     # length of the edge next to each boundary region (m)
    iH::Int                         # indices of H+ and OH- (0 if absent)
    iOH::Int
end

# Electroosmotic flux from the boundary potentials of the state `u` (unknowns × nodes)
electroosmotic_flux(d::NPPData, u::AbstractMatrix) = d.keo_L * (u[end, 1] - u[end, end])

# Water flux q: sum of the Darcy flux and of the electroosmotic flux
water_flux(d::NPPData, u::AbstractMatrix) = d.q_darcy + electroosmotic_flux(d, u)

"""
    update_water_flux!(data, u)

Update the water flux stored in the callback data for the state `u`, given as a matrix with
one row per unknown and one column per node, or as the corresponding vector. The water flux
is the sum of the Darcy flux, which is constant, and of the electroosmotic flux, which is
computed from the potentials of the two boundary nodes. The water flux is held constant
over each time step and updated at the end of the step (see [`solve_transport`](@ref)).
"""
function update_water_flux!(d::NPPData, u::AbstractVector)
    d.q_water[] = water_flux(d, reshape(u, d.nspecies + 1, :))
    return d
end

update_water_flux!(d::NPPData, u::AbstractMatrix) = update_water_flux!(d, vec(u))

# Product of the water flux and the edge vector from node k to node l (VoronoiFVM edge, or
# the edge length on the one-dimensional grid of `residual!`)
edge_water_flux(edge::VoronoiFVM.Edge, d::NPPData) = VoronoiFVM.project(edge, (d.q_water[],))
edge_water_flux(h::Real, d::NPPData) = d.q_water[] * h

@doc raw"""
    species_edge_flux(data, i, c_k, c_l, Δψ, qh, q)

Compute the Nernst–Planck flux of species `i` from node ``k`` to node ``l``, multiplied by
the edge length ``h``. The arguments are the concentrations `c_k` and `c_l` (mol m⁻³), the
difference `Δψ` of the dimensionless potential ``\psi = F \phi / (R T)``, the product `qh`
of the water flux and the edge length (m² s⁻¹), and the water flux `q` (m s⁻¹). The flux
is given by

```math
J_i = -(D_i^* + D_D^L) \nabla c_i - D_i^* z_i c_i \nabla\psi + q c_i,
```

where ``D_D^L = \alpha_L |q|`` (m² s⁻¹) is the longitudinal mechanical dispersion
coefficient, and ``\alpha_L`` (m) is given by [`longitudinal_dispersivity`](@ref) for the
dispersion model of the medium. The mechanical dispersion coefficient is added to the
effective diffusion coefficient in the concentration-gradient term only, and not in the
electromigration term. The flux is computed by [`sg_flux`](@ref) with the hydrodynamic
dispersion coefficient ``D_h = D_i^* + D_D^L`` and the reduced charge number
``z_i D_i^* / D_h``, so that the electromigration term is unchanged. Without mechanical
dispersion, ``D_h = D_i^*``, and the reduced charge number is equal to ``z_i``.
"""
@inline function species_edge_flux(d::NPPData, i, c_k, c_l, Δψ, qh, q)
    Dh = d.Deff[i] + d.dispersivity * abs(q)
    z = iszero(Dh) ? d.z[i] : d.z[i] * d.Deff[i] / Dh
    return sg_flux(Dh, z, c_k, c_l, Δψ, qh)
end

function npp_flux!(f, u, edge, d::NPPData)
    iφ = d.nspecies + 1
    Δψ = d.f_RT * (u[iφ, 2] - u[iφ, 1])
    qh = edge_water_flux(edge, d)
    charge_flux = zero(Δψ)
    for i in 1:(d.nspecies)
        f[i] = species_edge_flux(d, i, u[i, 1], u[i, 2], Δψ, qh, d.q_water[])
        charge_flux += d.z[i] * f[i]
    end
    if d.formulation == POISSON
        f[iφ] = d.ε_F * (u[iφ, 1] - u[iφ, 2])
    elseif d.formulation == ELECTRONEUTRALITY
        f[iφ] = charge_flux
    else
        f[iφ] = u[iφ, 1] - u[iφ, 2]
    end
    return nothing
end

function npp_storage!(f, u, node, d::NPPData)
    for i in 1:(d.nspecies)
        f[i] = d.porosity * u[i]
    end
    return nothing
end

function npp_reaction!(f, u, node, d::NPPData)
    if d.formulation == POISSON
        f[d.nspecies + 1] = -d.porosity * sum(d.z[i] * u[i] for i in 1:(d.nspecies))
    end
    return nothing
end

function npp_bstorage!(f, u, bnode, d::NPPData)
    ireg = bnode.region
    if d.compartment[ireg]
        for i in 1:(d.nspecies)
            f[i] = d.depth[ireg] * u[i]
        end
    end
    return nothing
end

npp_bcondition!(f, u, bnode, d::NPPData) = boundary_terms!(f, u, bnode.region, d)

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
        uk(s) = u[(k - 1) * n + s]
        ul(s) = u[(l - 1) * n + s]
        Δψ = d.f_RT * (ul(n) - uk(n))
        qh = d.q_water[] * h
        current = sum(d.z[s] * species_edge_flux(d, s, uk(s), ul(s), Δψ, qh, d.q_water[]) for s in 1:(d.nspecies)) / h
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

# Terms of the boundary region `ireg`. Fixed values (Dirichlet conditions) are imposed by a
# penalty, as in VoronoiFVM.
function boundary_terms!(f, u, ireg, d::NPPData)
    # Water flux out of the domain (region 1 at x = 0, region 2 at x = L)
    q_out = max(ireg == 1 ? -d.q_water[] : d.q_water[], 0.0)
    for i in 1:(d.nspecies)
        if d.compartment[ireg]
            f[i] += (d.flushing[ireg] + q_out) * u[i] - d.production[i, ireg]
        elseif d.outflow[ireg]
            f[i] += q_out * u[i]
        else
            f[i] += PENALTY * (u[i] - d.bvalues[i, ireg])
        end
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
Transport problem on a one-dimensional grid. The structure contains the VoronoiFVM system,
the parameters passed to the callback functions, the characteristic scale of each unknown,
which defines the absolute error tolerances of the time integration, and the node
coordinates of the grid.
"""
struct TransportProblem
    system::VoronoiFVM.System
    data::NPPData
    scales::Vector{Float64}
    x::Vector{Float64}
end

@doc raw"""
    TransportProblem(grid, species, medium, potential, bvalues, fixed_potential, scales;
                     temperature, depth, flushing, production, electrode_current,
                     outflow, darcy_flux=0.0)

Assemble the Nernst–Planck system of the `species` in the porous `medium`, with the
formulation `potential` of the potential equation. The boundary values are given by
`bvalues`, a matrix with one row per unknown (the ``N`` concentrations and the potential)
and one column per boundary region. Each column contains the prescribed concentrations
and, as indicated by the vector `fixed_potential`, either the potential (V) or the current
density applied at the boundary (A m⁻²). The vector `scales` contains the characteristic
scale of each unknown.

The boundary regions with a positive `depth` ``V/A`` (m), where ``V`` (m³) is the volume
of the compartment and ``A`` (m²) the cross-sectional area, represent electrode
compartments, and their concentrations are not prescribed. In these regions, `flushing` is
the flushing rate per unit area ``Q/A`` (m s⁻¹), and `production` is the production by
electrolysis per unit area ``R/A`` (mol m⁻² s⁻¹), given as a matrix with one row per
species and one column per region. In the regions where `electrode_current` is true, which
correspond to compartments under voltage control, the production is instead computed from
the current (see [`electrode_production!`](@ref)).

In the regions where `outflow` is true, the concentrations are not prescribed, and the
solutes leave the domain with the water at the rate ``q_\mathrm{out} c_i``, where
``q_\mathrm{out} \ge 0`` (m s⁻¹) is the water flux out of the domain. The applied current
density in `bvalues` is zero in these regions.

The Darcy flux `darcy_flux` (m s⁻¹), positive in the ``+x`` direction, is uniform and
constant on the one-dimensional grid. The water flux is obtained by adding the
electroosmotic flux to the Darcy flux.
"""
function TransportProblem(
    grid::ExtendableGrid,
    species::AbstractVector{Species},
    medium::PorousMedium,
    potential::PotentialModel,
    bvalues::AbstractMatrix,
    fixed_potential::AbstractVector{Bool},
    scales::AbstractVector;
    temperature::Real,
    depth::AbstractVector=zeros(size(bvalues, 2)),
    flushing::AbstractVector=zeros(size(bvalues, 2)),
    production::AbstractMatrix=zeros(length(species), size(bvalues, 2)),
    electrode_current::AbstractVector{Bool}=falses(size(bvalues, 2)),
    outflow::AbstractVector{Bool}=falses(size(bvalues, 2)),
    darcy_flux::Real=0.0,
)
    nspecies = length(species)
    x = vec(grid[ExtendableGrids.Coordinates])
    index(name) = something(findfirst(s -> s.name == name, species), 0)
    data = NPPData(
        nspecies,
        formulation_code(potential),
        medium.porosity,
        [effective_diffusion(medium, s) for s in species],
        longitudinal_dispersivity(medium.dispersion),
        [Float64(s.z) for s in species],
        FARADAY / (GAS_CONSTANT * temperature),
        effective_permittivity(medium) / FARADAY,
        Matrix{Float64}(bvalues),
        Vector{Bool}(fixed_potential),
        depth .> 0,
        Vector{Bool}(outflow),
        Vector{Float64}(depth),
        Vector{Float64}(flushing),
        Matrix{Float64}(production),
        medium.electroosmotic_permeability / (x[end] - x[1]),
        Float64(darcy_flux),
        Ref(Float64(darcy_flux)),
        Vector{Bool}(electrode_current),
        [x[2] - x[1], x[end] - x[end - 1]],
        index("H+"),
        index("OH-"),
    )
    # The production at compartments under voltage control couples the compartment node with
    # its neighbour; it is assembled by VoronoiFVM as a generic operator.
    generic = any(electrode_current) ? (; generic=npp_generic!, generic_sparsity=npp_generic_sparsity) : (;)
    system = VoronoiFVM.System(
        grid;
        species=collect(1:(nspecies + 1)),
        flux=npp_flux!,
        storage=npp_storage!,
        reaction=npp_reaction!,
        bcondition=npp_bcondition!,
        bstorage=npp_bstorage!,
        data=data,
        unknown_storage=:dense,
        generic...,
    )
    return TransportProblem(system, data, Vector{Float64}(scales), x)
end

# Progress report
mutable struct Progress
    t0::Float64
    t1::Float64
    start::Float64
    last::Float64
    interval::Float64
    io::IO
end

Progress(t0, t1; io::IO=stdout, interval::Real=PROGRESS_INTERVAL[]) = Progress(t0, t1, time(), 0.0, interval, io)

function show_progress!(p::Progress, t; final=false)
    elapsed = time() - p.start
    final || elapsed - p.last >= p.interval || return nothing
    percent = 100 * (t - p.t0) / (p.t1 - p.t0)
    message = @sprintf("  Simulated %3.0f %% (t = %.4g s of %.4g s), %.1f s elapsed", percent, t, p.t1, elapsed)
    print(p.io, "\r", rpad(message, 72))
    final && println(p.io)
    flush(p.io)
    p.last = elapsed
    return nothing
end

# Callback after each accepted time step: progress report and update of the water flux.
# The water flux is held fixed over each step; under current control, it changes with the
# potential of the boundary.
function step_callback(p::Progress, data::NPPData; progress::Bool, water_update::Bool)
    function affect!(integrator)
        progress && show_progress!(p, integrator.t)
        water_update && update_water_flux!(data, integrator.u)
        SciMLBase.u_modified!(integrator, false)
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
    state = VoronoiFVM.SystemState(problem.system)
    # The sparsity pattern of the Jacobian is detected at a state with positive
    # concentrations: where all concentrations vanish, the derivatives of the fluxes with
    # respect to the potential vanish too, and the pattern would be incomplete.
    jacval = Matrix{Float64}(u0)
    jacval[1:(nunknowns - 1), :] .= problem.scales[1:(nunknowns - 1)]
    vfvm = SciMLBase.ODEFunction(state; jacval=vec(jacval), tjac=t0)
    # VoronoiFVM evaluates the Jacobian with every right-hand side; the Rosenbrock and BDF
    # methods need the right-hand side more often than the Jacobian, so the residual is
    # evaluated separately (see `residual!`).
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
the state vector `u` on the one-dimensional grid of the problem. The state vector contains
the unknowns of each node in turn. The residual is assembled as in VoronoiFVM: the edge
fluxes are divided by the edge length ``h``, the reaction terms are multiplied by the
Voronoi volumes of the nodes, and the boundary terms are added. Unlike VoronoiFVM, the
function does not compute derivatives.
"""
function residual!(r, u, problem::TransportProblem, w::ResidualWorkspace)
    d, x = problem.data, problem.x
    n = size(w.u, 1)
    U = reshape(u, n, :)
    R = reshape(r, n, :)
    fill!(R, 0.0)
    for k in 1:(length(x) - 1)
        h = x[k + 1] - x[k]
        @views w.u[:, 1] .= U[:, k]
        @views w.u[:, 2] .= U[:, k + 1]
        fill!(w.f, 0.0)
        npp_flux!(w.f, w.u, h, d)
        @views R[:, k] .+= w.f ./ h
        @views R[:, k + 1] .-= w.f ./ h
        # Reaction terms over the two halves of the edge (Voronoi volumes)
        for j in (k, k + 1)
            fill!(w.f, 0.0)
            @views npp_reaction!(w.f, U[:, j], nothing, d)
            @views R[:, j] .+= w.f .* (h / 2)
        end
    end
    for (j, ireg) in ((1, 1), (length(x), 2))
        fill!(w.f, 0.0)
        @views boundary_terms!(w.f, U[:, j], ireg, d)
        @views R[:, j] .+= w.f
    end
    electrode_production!(r, u, d)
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

The water flux is held constant over each time step, and the electroosmotic flux is
computed from the boundary potentials at the start of the step (see
[`update_water_flux!`](@ref)). Under voltage control, this procedure is exact. Under
current control, the error of the electroosmotic flux is of first order in the time step,
and it is small where the voltage changes slowly over a time step.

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
    # The water flux changes only if the potential of a boundary is not fixed
    water_update = problem.data.keo_L != 0 && !all(problem.data.fixed_potential)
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
    if !SciMLBase.successful_retcode(sol)
        progress && report.last > 0 && println(report.io)
        error("The time integration stopped at t = $(sol.t[end]) s (return code $(sol.retcode))")
    end
    progress && show_progress!(report, sol.t[end]; final=true)
    return [reshape(solve_potential!(u, problem, f, state, tk), nunknowns, nnodes) for (u, tk) in zip(sol.u, sol.t)]
end
