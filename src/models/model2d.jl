# Two-dimensional model

@doc raw"""
    Model2D(grid; species, initial, medium=PorousMedium(), boundaries=(;),
            potential=Electroneutrality(), temperature=298.15, reference=nothing,
            reactions=nothing)

Creates a two-dimensional model on the grid `grid`, generated from a [`Geometry2D`](@ref).
The keywords have the same meaning as in [`Model1D`](@ref). `boundaries` specifies one boundary 
condition for each boundary name in the grid. `reference` specifies a point ``(x, y)`` (m) 
whose nearest grid node is assigned zero potential if no boundary condition fixes the potential. 
By default, the reference node is the first node of the first `Outflow` boundary or, 
if no outflow boundary is defined, the first node of the first boundary.

The coupling with PhreeqcRM is not implemented in two dimensions.

# Electrodes
Electrodes can be modelled using [`Reservoir`](@ref) or [`Compartment`](@ref) boundary conditions, 
that can be assigned to segments of the outer boundary or to internal boundaries 
(see [`add_boundary!`](@ref)). The composition of the electrolyte, the hydraulic head and 
either the potential or the current density are assumed uniform along the boundary. The composition 
remains constant with time in a `Reservoir`, whereas it evolves over time in a `Compartment`.

# Water flow
The steady water flow is computed from
``\nabla \cdot (K_h \nabla h + k_{eo} \nabla \phi) = 0``, where ``K_h`` (m s⁻¹) is the hydraulic
conductivity and ``k_{eo}`` (m² V⁻¹ s⁻¹) the electroosmotic permeability of each domain, and
``h`` (m) is the piezometric head. The Darcy flow, driven by the heads and water fluxes specified
at the boundaries, is computed by [`solve_flow!`](@ref). The electroosmotic flow depends on the
potential and is updated during the transport simulation. The head can be specified when using the
[`Reservoir`](@ref) and [`Outflow`](@ref) boundary conditions, and at [`Inflow`](@ref) boundaries
using `head` keyword; the water flux can be specified when using [`Inflow`](@ref) boundary condition
using the keyword `water_flux`, and is zero at [`NoFlux`](@ref) boundaries. 
When `water_flux` is specified, there must be at least one boundary with a specified `head`, 
and ``K_h > 0`` in all domains. Electroosmotic flow also requires ``K_h > 0`` in all domains.

# Mechanical dispersion
For each element (triangle), the mechanical dispersion tensor, defined by the longitudinal and transverse 
dispersion coefficients (see [Mechanical dispersion](@ref dispersion)), is projected onto 
the element's edges. The off-diagonal components of the tensor are neglected. This projection is 
exact when the grid edges are aligned with the principal directions of dispersion, as in a tensor-product 
grid with uniform flow along ``x`` or ``y``.


# Results
The transport is computed by [`run!`](@ref) or [`steady_state!`](@ref). The concentrations
and the potential are returned at the nodes, or at given points, by [`concentration`](@ref)
and [`electric_potential`](@ref), and the fluxes in each element by
[`species_flux`](@ref), [`current_density`](@ref), [`water_flow`](@ref) and
[`electroosmotic_flow`](@ref). The results are
written to VTK files by [`write_vtk`](@ref). When Plots.jl is loaded, `plot(model, values)`
draws a field as a colour map on a regular raster of `resolution=(400, 400)` points along
``x`` and ``y``. Values at the nodes are interpolated linearly, and values per element, such
as a component of [`species_flux`](@ref), are drawn as constant within each element;
`contourf(model, values)` draws filled contours.

# Example
A vertical section in which a tracer solution enters through the part `:source` of the left
boundary:
```julia
species = [Species("Na+", 1, 1.33e-9), Species("Cl-", -1, 2.03e-9)]
nacl(c) = Dict("Na+" => c, "Cl-" => c)
geometry = Geometry2D(; thickness=0.01)
add_domain!(geometry, :sand, Rectangle(; width=1.0, height=0.12))
add_boundary!(geometry, :source, Segment((0.0, 0.0525), (0.0, 0.0625)))
grid = mesh(geometry; h=(0.01, 2.5e-4))
q = 4.7e-6                                       # Darcy flux (m s⁻¹)
model = Model2D(grid; species, initial=nacl(1.0),
    medium=PorousMedium(; porosity=0.41, tortuosity=0.41, hydraulic_conductivity=1.27e-2),
    boundaries=(source=Inflow(nacl(10.0); water_flux=q), left=Inflow(nacl(1.0); water_flux=q),
                right=Outflow()))
solve_flow!(model)
h_D = darcy_head(model)                          # m at the nodes
q_D = darcy_flow(model)                          # m s⁻¹ in each triangle
run!(model, [86400.0])                           # output after 1 d
c = concentration(model, "Na+", 86400.0)         # mol m⁻³ at the nodes
c_out = concentration(model, "Na+", 86400.0; at=[(1.0, 0.0575)])   # at a point of the outlet
J = species_flux(model, "Na+", 86400.0).total    # mol m⁻² s⁻¹ in each element
```
"""
mutable struct Model2D <: AbstractModel
    grid::Grid{Geometry2D}
    species::Vector{Species}
    media::Vector{PorousMedium}
    temperature::Float64
    potential::PotentialModel
    boundaries::Vector{BoundaryCondition}
    reactions::Union{Nothing,Vector{BuiltInReaction}}
    problem::TransportProblem
    state::Matrix{Float64}
    time::Float64
    times::Vector{Float64}
    results::Vector{Matrix{Float64}}
    flow::Union{Nothing,WaterFlow2D}        # nothing until the flow is solved
    steady::Union{Matrix{Float64},Nothing}  # steady state (unknowns × nodes); nothing until it is computed
end

function Model2D(
    grid::Grid{Geometry2D};
    species::AbstractVector{Species},
    initial::Union{AbstractDict,NamedTuple},
    medium::Union{PorousMedium,NamedTuple}=PorousMedium(),
    boundaries::NamedTuple=(;),
    potential::PotentialModel=Electroneutrality(),
    temperature::Real=298.15,
    reference::Union{Tuple{Real,Real},Nothing}=nothing,
    reactions=nothing,
)
    0 < temperature < Inf || throw(ArgumentError("The temperature must be finite and positive, got $temperature K"))
    reactions = _reactions(reactions)
    reactions isa PhreeqcRM && throw(ArgumentError("The coupling with PhreeqcRM is not implemented in Model2D"))
    names = [s.name for s in species]
    allunique(names) || throw(ArgumentError("Species names must be unique"))
    media = _domain_values(medium, grid, "medium")
    all(m -> m isa PorousMedium, media) ||
        throw(ArgumentError("`medium` must be a PorousMedium or a named tuple of PorousMedium, one per domain"))
    conditions = _boundary_conditions(boundaries, grid)
    any(_phreeqc_boundary, conditions) &&
        throw(ArgumentError("Boundaries given by PHREEQC definitions are not implemented in Model2D"))
    _check_electric_conditions(potential, conditions)
    _check_water_flow(media, conditions)
    _check_compartments(grid, conditions)
    ref = _reference_node(conditions, reference, grid)

    # Concentrations at the nodes: the initial composition of the domain of each node, and the
    # composition of the boundary at the nodes of a Reservoir or Compartment
    compositions = _initial_compositions(initial, grid)
    for (name, composition) in zip(grid.domains, compositions)
        _check_electroneutral(species, composition, "initial composition of the domain $(repr(name))")
    end
    for (name, b) in zip(grid.boundaries, conditions)
        b isa Union{Reservoir,Compartment,Inflow} &&
            _check_electroneutral(species, b.concentrations, "composition of the boundary $(repr(name))")
        b isa Compartment &&
            _check_electroneutral(species, b.supply, "composition of the supply at the boundary $(repr(name))")
    end
    domains = _node_domains(grid)
    c = reduce(hcat, [concentration_vector(species, compositions[r]) for r in domains])
    bnodes, bregions = grid.grid[BFaceNodes], grid.grid[BFaceRegions]
    for f in eachindex(bregions), k in view(bnodes, :, f)
        b = conditions[bregions[f]]
        b isa Union{Reservoir,Compartment} && (c[:, k] = concentration_vector(species, b.concentrations))
    end

    inflow = [concentration_vector(species, supplied_concentrations(b)) for b in conditions]
    areas = vec(sum(_boundary_lengths(grid.grid, length(conditions)); dims=2)) .* grid.geometry.thickness
    depth, flushing, production, electrode_current = _compartments(species, conditions, areas)
    problem = TransportProblem(
        grid.grid,
        species,
        media,
        potential,
        conditions,
        _boundary_values(species, conditions, inflow),
        _scales(c, inflow, temperature);
        temperature,
        depth,
        flushing,
        production,
        electrode_current,
        reference=ref,
        water_dissociation=_water_dissociation(reactions),
    )
    φ0 = _initial_potential(grid, conditions, problem.data, c, temperature)
    state = solve_potential(problem, vcat(c, transpose(φ0)))

    model = Model2D(
        grid,
        [copy(s) for s in species],
        media,
        Float64(temperature),
        potential,
        conditions,
        reactions,
        problem,
        state,
        0.0,
        [0.0],
        [copy(state)],
        nothing,
        nothing,
    )
    # Without hydraulic conductivity, water cannot flow, and the flow is set without a flow
    # step
    _water_can_flow(media) || solve_flow!(model)
    return model
end

function _check_electroneutral(species, composition, label)
    imbalance = charge_imbalance(species, concentration_vector(species, composition))
    imbalance <= 1.0e-8 ||
        throw(ArgumentError("The $label is not electroneutral (relative charge imbalance $imbalance)"))
    return nothing
end

# Check that the composition at the nodes of each compartment is not specified by another boundary
function _check_compartments(grid::Grid{Geometry2D}, conditions)
    specified = findall(b -> b isa Union{Reservoir,Compartment}, conditions)
    nodes = Dict(j => _boundary_nodes(grid.grid, j) for j in specified)
    for j in specified, k in specified
        conditions[j] isa Compartment && j != k && !isdisjoint(nodes[j], nodes[k]) || continue
        name, other = repr(grid.boundaries[j]), repr(grid.boundaries[k])
        throw(ArgumentError("The compartment $name is in contact with the reservoir or compartment $other"))
    end
    return nothing
end

# Check that the boundary conditions and the media determine the water flow: a specified
# water flux requires a boundary with a specified head, and Darcy or electroosmotic flow requires
# a positive hydraulic conductivity in all domains. The direction of the flow at inflow and outflow
# boundaries is checked when the flow is solved.
function _check_water_flow(media, conditions::AbstractVector{BoundaryCondition})
    water = water_condition.(conditions)
    heads = [value for (kind, value) in water if kind === :head]
    fluxes = [value for (kind, value) in water if kind === :flux]
    isempty(heads) &&
        any(!iszero, fluxes) &&
        throw(
            ArgumentError(
                "A water flux boundary condition requires a boundary with a specified head (Reservoir, Outflow, " *
                "or Inflow with `head`).",
            ),
        )
    flows = any(!iszero, fluxes) || !allequal(heads) || any(m -> !iszero(m.electroosmotic_permeability), media)
    flows &&
        any(m -> m.hydraulic_conductivity <= 0, media) &&
        throw(ArgumentError("Water flow requires `hydraulic_conductivity` > 0 in all domains"))
    return nothing
end

# Node at which φ = 0 is imposed if no boundary fixes the potential (0 otherwise): the node
# nearest to the point `reference` or, by default, the first node of the first outflow
# boundary or, if there is none, of the first boundary
function _reference_node(conditions, reference, grid::Grid{Geometry2D})
    if any(fixed_potential, conditions)
        reference === nothing ||
            throw(ArgumentError("The keyword `reference` applies only if the potential is not fixed at any boundary"))
        return 0
    end
    coord = grid.grid[Coordinates]
    if reference === nothing
        region = something(findfirst(b -> b isa Outflow, conditions), 1)
        bnodes, bregions = grid.grid[BFaceNodes], grid.grid[BFaceRegions]
        return minimum(minimum(view(bnodes, :, f)) for f in eachindex(bregions) if bregions[f] == region)
    end
    (xmin, xmax), (ymin, ymax) = extrema(view(coord, 1, :)), extrema(view(coord, 2, :))
    x, y = reference
    xmin <= x <= xmax && ymin <= y <= ymax || throw(
        ArgumentError(
            "The reference point ($x, $y) lies outside the model, from x = $xmin to $xmax and y = $ymin to $ymax"
        ),
    )
    return argmin((coord[1, k] - x)^2 + (coord[2, k] - y)^2 for k in axes(coord, 2))
end

@doc raw"""
    solve_flow!(model::Model2D) -> model

Solve the steady Darcy flow of a two-dimensional model (see the section Water flow of
[`Model2D`](@ref)) by the finite-volume method on the grid of the model. The head at the
nodes and the Darcy flux in each triangle, ``\mathbf{q}_D = -K_h \nabla h``, are returned
by [`darcy_head`](@ref) and [`darcy_flow`](@ref). The water flux through the boundaries with a
specified head is computed from the water balance of the control volumes of their nodes,
so that the outflow equals the inflow to round-off. An error is raised if water enters the
model through an [`Outflow`](@ref) boundary, or leaves it through an [`Inflow`](@ref)
boundary; this check does not include the electroosmotic flow. If the flow is solved before the
first transport simulation, the initial potential is recomputed with the resulting water flux, and
the electroosmotic flow is computed from this potential.
"""
function solve_flow!(model::Model2D)
    # The flow is solved by `_solve_flow!`; `with_messages` handles the simulation messages and log file
    return with_messages(() -> _solve_flow!(model))
end

function _solve_flow!(model::Model2D)
    start = time()
    flow = _water_flow(model.grid, model.media, model.boundaries)
    model.flow = flow
    model.problem.data.flow[] = flow
    set_water_flux!(model.problem.data, flow, model.state)
    if model.time == 0 && _water_flows(model)
        model.state = solve_potential(model.problem, model.state)
        model.results[1] = copy(model.state)
    end
    _water_flows(model) && @info @sprintf("Water flow solved in %.2f s", time() - start)
    return model
end

# Whether water flows in a model whose flow has been solved, by Darcy flow or by electroosmosis
_water_flows(model::Model2D) = _darcy_flows(model) || model.flow.electroosmosis !== nothing
_darcy_flows(model::Model2D) = any(!iszero, model.flow.darcy)

# Solution of the flow before the transport (`run!`, `steady_state!`), if it has not been
# solved
function _solve_flow_first!(model::Model2D)
    model.flow === nothing && _solve_flow!(model)
    return nothing
end

"""
    run!(model::Model2D, times; solver=:Rodas5P, reltol=1e-4, abstol=1e-6) -> model

Run a two-dimensional model from its current time to the largest of `times` (s), with the
keywords of the one-dimensional method.
"""
function run!(model::Model2D, times; solver::Symbol=:Rodas5P, reltol::Real=1.0e-4, abstol::Real=1.0e-6)
    return with_messages(model) do
        t = sort(unique(collect(Float64, times)))
        t[1] > model.time || throw(ArgumentError("Output times must be later than the current time $(model.time) s"))
        _solve_flow_first!(model)
        @info "Transport started: $(_unknowns(model)), solver: $solver"
        start = time()
        states = solve_transport(
            model.problem, model.state, vcat(model.time, t); solver, reltol, abstol, progress=LOG.progress
        )
        for (k, tk) in enumerate(t)
            push!(model.times, tk)
            push!(model.results, copy(states[k + 1]))
        end
        @info @sprintf("Transport completed: t = %.4g s, %.1f s elapsed", t[end], time() - start)
        model.state = copy(model.results[end])
        model.time = model.times[end]
        return model
    end
end

"""
    steady_state!(model::Model2D) -> model

Compute the steady state of a two-dimensional model, as described for the one-dimensional
method. The steady state requires a [`Reservoir`](@ref) boundary or water flow through the
model, and is not computed for models with electrode compartments ([`Compartment`](@ref)).
"""
function steady_state!(model::Model2D)
    return with_messages(model) do
        any(b -> b isa Compartment, model.boundaries) &&
            throw(ArgumentError("The steady state of a model with electrode compartments is not computed; use run!"))
        _solve_flow_first!(model)
        _darcy_flows(model) ||
            any(b -> b isa Reservoir, model.boundaries) ||
            throw(
                ArgumentError(
                    "The steady state of a closed model (no reservoir and no water flow) is not unique; use run!"
                ),
            )
        _water_flows(model) ||
            all(>(0), model.problem.data.Deff) ||
            throw(
                ArgumentError(
                    "Without water flow, the steady state requires a positive effective diffusion coefficient of all " *
                    "species in all domains",
                ),
            )
        @info "Steady-state simulation started: $(_unknowns(model))"
        model.steady = solve_steady(model.problem, model.state, _electroneutral_nodes(model); progress=LOG.progress)
        return model
    end
end

# Nodes at which local electroneutrality replaces the potential equation at steady state
# (Electroneutrality formulation): all nodes except those of reservoirs and the reference node
function _electroneutral_nodes(model::Model2D)
    g = model.grid.grid
    nodes = fill(model.potential isa Electroneutrality, size(g[Coordinates], 2))
    bnodes, bregions = g[BFaceNodes], g[BFaceRegions]
    for f in eachindex(bregions), k in view(bnodes, :, f)
        model.boundaries[bregions[f]] isa Reservoir && (nodes[k] = false)
    end
    reference = model.problem.data.reference
    reference > 0 && (nodes[reference] = false)
    return nodes
end

"""
    amount(model::Model2D, name, t) -> Float64
    amount(model::Model2D, name) -> Float64

Amount of species `name` (mol per m of thickness) dissolved in the pore water and in the electrode
compartments of a two-dimensional model, at output time `t` (s) or, without `t`, at steady state.
"""
function amount(model::Model2D, name::AbstractString, t::Union{Real,Nothing}=nothing)
    c = concentration(model, name, t)
    (; cells, regions, nodefactors) = model.problem.geometry
    porosity = model.problem.data.porosity
    pore_water = sum(porosity[regions[e]] * nodefactors[i, e] * c[cells[i, e]] for e in axes(cells, 2), i in 1:3)
    compartments = sum(
        b isa Compartment ? b.volume / model.grid.geometry.thickness * c[first(nodes)] : 0.0 for
        (b, nodes) in zip(model.boundaries, model.problem.data.compartments)
    )
    return pore_water + compartments
end

# Values interpolated linearly at the points `at` (x, y)
function _at(model::Model2D, values, at::AbstractVector)
    outside(p) = throw(ArgumentError("The point ($(p[1]), $(p[2])) lies outside the model"))
    return _interpolate(outside, model.grid, values, at)
end

# Linear interpolation of the values at the nodes of a two-dimensional grid at the points
# (x, y), or, with `perelement`, the value of the element that contains each point;
# `outside(p)` gives the value at a point outside the grid. The element that contains each
# point is found by the cell finder of ExtendableGrids, which starts from the element of the
# previous point. The tolerance on the barycentric coordinates is larger than the default of
# the cell finder (1e-14), which round-off exceeds for some points on the boundary. The cell
# finder checks all elements before a point is considered outside the grid; the points inside
# internal boundaries are therefore identified first.
function _interpolate(outside, grid::Grid{Geometry2D}, values, points; perelement::Bool=false)
    g = grid.grid
    cells = g[CellNodes]
    finder = ExtendableGrids.CellFinder(g)
    xref, point = zeros(3), zeros(2)
    result = zeros(length(points))
    internal = last.(grid.geometry.internal)
    start = 1
    for (j, p) in enumerate(points)
        length(p) == 2 || throw(ArgumentError("Each point must have two coordinates (x, y), got $p"))
        point .= (p[1], p[2])
        if any(s -> _in_interior(s, p[1], p[2]), internal)
            result[j] = outside(p)
            continue
        end
        e = ExtendableGrids.gFindLocal!(xref, finder, point; icellstart=start, eps=1.0e-10)
        if e == 0
            result[j] = outside(p)
            continue
        end
        # Value of the element, or barycentric weights of the local nodes 1, 2 and 3
        result[j] = if perelement
            values[e]
        else
            xref[3] * values[cells[1, e]] + xref[1] * values[cells[2, e]] + xref[2] * values[cells[3, e]]
        end
        start = e
    end
    return result
end

# Whether a point lies in the interior of an internal boundary. A circle is represented by a
# polygon of at least 24 sides: the points between its sides and the circle, which belong to the
# grid, are farther from the centre than 0.99 times the radius.
_in_interior(s::Rectangle, x, y) = s.x1 < x < s.x2 && s.y1 < y < s.y2
_in_interior(c::Circle2D, x, y) = hypot(x - c.x, y - c.y) < 0.99 * c.radius

# Fluxes of species s in each element (2 × elements), with the components defined on
# the edges as in one dimension. The vector of an element T is reconstructed from the fluxes
# along its edges e, multiplied by the edge length (fₑ), as
#     J = (1/|T|) Σₑ ωₑ fₑ dₑ,
# where ωₑ is the edge factor σ/h of the element and dₑ the edge vector. Because
# Σₑ ωₑ dₑ dₑᵀ = |T| I, the reconstruction is exact for a uniform flux, and edges with zero
# factor (the diagonals of tensor-product grids) do not contribute.
function _element_fluxes(model::Model2D, u, s)
    d = model.problem.data
    update_water_flux!(d, u)
    (; coord, cells, regions, edgefactors, nodefactors) = model.problem.geometry
    en = ExtendableGrids.local_celledgenodes(ExtendableGrids.Triangle2D)
    iφ = d.nspecies + 1
    q_D = model.flow.darcy
    total, darcy, electroosmosis, electromigration, dispersion = (zeros(2, size(cells, 2)) for _ in 1:5)
    for c in axes(cells, 2)
        r = regions[c]
        area = nodefactors[1, c] + nodefactors[2, c] + nodefactors[3, c]
        for e in 1:3
            k, l = cells[en[1, e], c], cells[en[2, e], c]
            dx, dy = coord[1, l] - coord[1, k], coord[2, l] - coord[2, k]
            h = hypot(dx, dy)
            qh = d.q_elements[1, c] * dx + d.q_elements[2, c] * dy
            qh_D = q_D[1, c] * dx + q_D[2, c] * dy
            Δφ = u[iφ, l] - u[iφ, k]
            D_D = edge_dispersion(d, s, r, c, qh, h)
            cm = (u[s, k] + u[s, l]) / 2
            w = edgefactors[e, c] / area
            f_total = species_edge_flux(d, s, r, u[s, k], u[s, l], d.f_RT * Δφ, qh, D_D)
            f_darcy = qh_D * cm
            f_eo = (qh - qh_D) * cm
            f_em = -d.Deff[s, r] * d.z[s] * d.f_RT * cm * Δφ
            f_dispersion = -D_D * (u[s, l] - u[s, k])
            for (J, f) in (
                (total, f_total),
                (darcy, f_darcy),
                (electroosmosis, f_eo),
                (electromigration, f_em),
                (dispersion, f_dispersion),
            )
                J[1, c] += w * f * dx
                J[2, c] += w * f * dy
            end
        end
    end
    return (; total, darcy, electroosmosis, electromigration, dispersion)
end

@doc raw"""
    species_flux(model::Model2D, name, t) -> NamedTuple
    species_flux(model::Model2D, name) -> NamedTuple

Flux of species `name` (mol m⁻² s⁻¹) in each element of a two-dimensional model, at
output time `t` (s) or, without `t`, at steady state. The named tuple contains the
components `total`, `darcy`, `electroosmosis`, `electromigration`, `dispersion` and `diffusion`,
each as a matrix with two rows, the components along ``x`` and ``y``, and one column per element.

The components are defined along the edges as in one dimension (see the method for
[`Model1D`](@ref)), with the mechanical dispersion coefficient projected onto each edge.
The vector of an element ``T`` is reconstructed from the fluxes along its edges,
``\mathbf{J} = |T|^{-1} \sum_e (\sigma_e / h_e)\, h_e J_e\, \mathbf{h}_e``, where ``J_e`` is
the flux along edge ``e``, ``\mathbf{h}_e`` the edge vector and ``\sigma_e / h_e`` the edge
factor of the element; the reconstruction is exact for a uniform flux. The diffusive flux is
the remainder of the total flux.
"""
function species_flux(model::Model2D, name::AbstractString, t::Union{Real,Nothing}=nothing)
    s = findfirst(sp -> sp.name == name, model.species)
    s === nothing && throw(ArgumentError("Unknown species \"$name\""))
    _check_flow(model)
    (; total, darcy, electroosmosis, electromigration, dispersion) = _element_fluxes(model, _state(model, t), s)
    diffusion = total .- darcy .- electroosmosis .- electromigration .- dispersion
    return (; total, darcy, electroosmosis, electromigration, dispersion, diffusion)
end

@doc raw"""
    current_density(model::Model2D, t) -> Matrix{Float64}
    current_density(model::Model2D) -> Matrix{Float64}

Electric current density ``\mathbf{i} = F \sum_i z_i \mathbf{J}_i`` (A m⁻²) in each element
of a two-dimensional model, at output time `t` (s) or, without `t`, at steady state, as a
matrix with two rows (``x`` and ``y``) and one column per element. The fluxes are
those of [`species_flux`](@ref).
"""
function current_density(model::Model2D, t::Union{Real,Nothing}=nothing)
    _check_flow(model)
    u = _state(model, t)
    z = model.problem.data.z
    return FARADAY .* sum(z[s] .* _element_fluxes(model, u, s).total for s in eachindex(model.species))
end

@doc raw"""
    water_flow(model::Model2D, t) -> Matrix{Float64}
    water_flow(model::Model2D) -> Matrix{Float64}

Water flux (m s⁻¹) in each element of a two-dimensional model at output time `t` (s) or, without
`t`, at steady state, as a matrix with two rows (``x`` and ``y``) and one column per element. It is
the sum of the Darcy flux ([`darcy_flow`](@ref)) and of the electroosmotic flow
([`electroosmotic_flow`](@ref)).
"""
function water_flow(model::Model2D, t::Union{Real,Nothing}=nothing)
    _check_flow(model)
    d = model.problem.data
    update_water_flux!(d, _state(model, t))
    return copy(d.q_elements)
end

@doc raw"""
    electroosmotic_flow(model::Model2D, t) -> Matrix{Float64}
    electroosmotic_flow(model::Model2D) -> Matrix{Float64}

Electroosmotic flow (m s⁻¹) in each element of a two-dimensional model at output time `t` (s) or,
without `t`, at steady state, as a matrix with two rows (``x`` and ``y``) and one column per
element. The flow is ``-k_{eo} \nabla\phi - K_h \nabla h_{eo}``, where ``h_{eo}`` (m) is the head
induced by electroosmosis (see [Water flow in two dimensions](@ref water-flow-2d)).
"""
function electroosmotic_flow(model::Model2D, t::Union{Real,Nothing}=nothing)
    return water_flow(model, t) .- model.flow.darcy
end

"""
    write_vtk(model::Model2D, path, t) -> Vector{String}
    write_vtk(model::Model2D, path, times::AbstractVector) -> Vector{String}
    write_vtk(model::Model2D, path) -> Vector{String}

Write the results of a two-dimensional model to VTK files, which can be opened with
ParaView, and return the names of the files. The results at output time `t` (s), or at
steady state without a time argument, are written to `path.vtu`. For a vector of output
times, the results at the k-th time are written to `path_k.vtu`, and the collection
`path.pvd` gives the time of each file.

Each file contains the concentration of each species (mol m⁻³), the electric potential (V)
and, once the flow has been solved, the piezometric head (m) at the nodes. It also contains
the domain number and, once the flow has been solved, the water flux (m s⁻¹), the current
density (A m⁻²) and the total flux of each species (mol m⁻² s⁻¹) in each element; these
vectors have a zero ``z`` component.
"""
function write_vtk(model::Model2D, path::AbstractString, t::Union{Real,Nothing}=nothing)
    return _vtk_file(vtk -> nothing, model, path, t)
end

function write_vtk(model::Model2D, path::AbstractString, times::AbstractVector{<:Real})
    return paraview_collection(path) do pvd
        for (k, t) in enumerate(times)
            _vtk_file(vtk -> (pvd[t] = vtk), model, "$(path)_$k", t)
        end
    end
end

# VTK file of the results at time t (steady state for t = nothing); `add!(vtk)` is called
# before the file is saved
function _vtk_file(add!, model::Model2D, path, t)
    u = _state(model, t)
    g = model.grid.grid
    cells = g[CellNodes]
    triangles = [MeshCell(VTKCellTypes.VTK_TRIANGLE, cells[:, c]) for c in axes(cells, 2)]
    # Vectors with two rows (x, y) per element, completed by a zero z component
    vector3(v) = vcat(v, zeros(1, size(v, 2)))
    return vtk_grid(path, g[Coordinates], triangles) do vtk
        for (i, s) in enumerate(model.species)
            vtk[s.name, VTKPointData()] = u[i, :]
        end
        vtk["potential", VTKPointData()] = u[end, :]
        vtk["domain", VTKCellData()] = g[CellRegions]
        if model.flow !== nothing
            vtk["head", VTKPointData()] = head(model, t)
            vtk["water flux", VTKCellData()] = vector3(water_flow(model, t))
            vtk["current density", VTKCellData()] = vector3(current_density(model, t))
            for (i, s) in enumerate(model.species)
                vtk["$(s.name) flux", VTKCellData()] = vector3(_element_fluxes(model, u, i).total)
            end
        end
        return add!(vtk)
    end
end

# Initial estimate of the potential, which is then corrected by the solution of the potential
# equation: the solution of ∇·(σ ∇φ) = 0 with the conductivity σ of each triangle, computed
# from the mean initial concentrations at its nodes, the potentials specified at the
# boundaries and the applied current densities. Without an applied potential difference or
# current, the potential is uniform.
function _initial_potential(grid::Grid{Geometry2D}, conditions, d::NPPData, c, temperature)
    g = grid.grid
    nnodes = size(c, 2)
    lengths = _boundary_lengths(g, length(conditions))
    fixed, φ, inflow = falses(nnodes), zeros(nnodes), zeros(nnodes)
    for (r, b) in enumerate(conditions), k in 1:nnodes
        lengths[r, k] > 0 || continue
        if fixed_potential(b)
            fixed[k], φ[k] = true, b.potential
        else
            inflow[k] += applied_current_density(b) * lengths[r, k]
        end
    end
    potentials = [b.potential for b in conditions if fixed_potential(b)]
    all(iszero, inflow) && allequal(potentials) && return fill(isempty(potentials) ? 0.0 : first(potentials), nnodes)
    cells, regions = g[CellNodes], g[CellRegions]
    σ = [
        conductivity(sum(c[:, k] for k in view(cells, :, e)) ./ 3, d.z, d.Deff[:, regions[e]]; T=temperature) for
        e in axes(cells, 2)
    ]
    if !all(>(0), σ)
        any(!iszero, inflow) &&
            throw(ArgumentError("An applied current density requires a conducting initial solution"))
        fill!(σ, 1.0)
    end
    return first(_solve(NodeBalance(g, σ, fixed), φ, inflow))
end

# Error if the flow of the model has not been solved
function _check_flow(model::Model2D)
    model.flow === nothing && throw(ArgumentError("The water flow has not been solved: use solve_flow!(model) first"))
    return nothing
end

"""
    coordinates(model::Model2D; elements=false) -> Matrix{Float64}

Return the coordinates of the nodes of a two-dimensional model as a matrix with two rows,
``x`` and ``y`` (m), and one column per node. With `elements=true`, the centroids of the
elements are returned, with one column per element; they locate the values given per
element, such as those of [`species_flux`](@ref) and [`darcy_flow`](@ref).
"""
function coordinates(model::Model2D; elements::Bool=false)
    xy = coordinates(model.grid)
    elements || return xy
    cells = model.grid.grid[CellNodes]
    return [sum(xy[i, k] for k in view(cells, :, e)) / 3 for i in 1:2, e in axes(cells, 2)]
end

"""
    darcy_head(model::Model2D) -> Vector{Float64}

Return the hydraulic head due to Darcy flow (m) at the nodes of a two-dimensional model, computed by
[`solve_flow!`](@ref). It is constant in time and does not include the pressure induced by
electroosmosis (see [`head`](@ref)). If no head is specified at any boundary, the head is set to zero.
"""
function darcy_head(model::Model2D)
    _check_flow(model)
    return copy(model.flow.head)
end

"""
    head(model::Model2D, t) -> Vector{Float64}
    head(model::Model2D) -> Vector{Float64}

Return the hydraulic head (m) at the nodes of a two-dimensional model, at output time `t` (s) or,
without `t`, at steady state ([`steady_state!`](@ref)). The head is the sum of the head due to Darcy
flow ([`darcy_head`](@ref)) and of the head induced by electroosmosis. If no head is specified at any
boundary, the head is relative to its value at the first node.
"""
function head(model::Model2D, t::Union{Real,Nothing}=nothing)
    _check_flow(model)
    u, flow = _state(model, t), model.flow
    flow.electroosmosis === nothing && return copy(flow.head)
    return flow.head .+ _electroosmotic_flow(flow, u[end, :]).head
end

@doc raw"""
    darcy_flow(model::Model2D) -> Matrix{Float64}

Return the Darcy flux ``\mathbf{q}_D = -K_h \nabla h`` (m s⁻¹) in each element of a
two-dimensional model, computed by [`solve_flow!`](@ref), as a matrix with two rows, the
components along ``x`` and ``y``, and one column per element. The flux is uniform within
each element, since the head varies linearly between its nodes. The flow driven by the pressure
gradient that electroosmosis induces is included in [`electroosmotic_flow`](@ref).
"""
function darcy_flow(model::Model2D)
    _check_flow(model)
    return copy(model.flow.darcy)
end

function Base.show(io::IO, ::MIME"text/plain", m::Model2D)
    g = m.grid.grid
    coord = g[Coordinates]
    (xmin, xmax), (ymin, ymax) = extrema(view(coord, 1, :)), extrema(view(coord, 2, :))
    print(io, "Model2D: ", _mesh_summary(m.grid))
    print(io, "\n  Region: x = ", _rounded(xmin), " to ", _rounded(xmax), " m, y = ", _rounded(ymin), " to ")
    print(io, _rounded(ymax), " m, thickness ", m.grid.geometry.thickness, " m")
    print(io, "\n  Species: ", join((s.name for s in m.species), ", "))
    print(io, "\n  Unknowns: ", length(m.state), " (", size(m.state, 1), " per node)")
    print(io, "\n  Temperature: ", m.temperature, " K")
    print(io, "\n  Domains:")
    width = maximum(length ∘ repr, m.grid.domains)
    for (name, medium) in zip(m.grid.domains, m.media)
        print(io, "\n    ", rpad(repr(name), width), "  ", _summary(medium))
    end
    print(io, "\n  Boundaries:")
    width = maximum(length ∘ repr, m.grid.boundaries)
    m.flow === nothing || update_water_flux!(m.problem.data, m.state)
    for (r, (name, b)) in enumerate(zip(m.grid.boundaries, m.boundaries))
        print(io, "\n    ", rpad(repr(name), width), "  ", _summary(b))
        if m.flow !== nothing && !(b isa NoFlux)
            Q = m.grid.geometry.thickness * sum(m.problem.data.boundary_flux[r, :] .* m.flow.boundary_length[r, :])
            print(io, "; water flow ", _format(abs(Q)), " m³/s ", Q > 0 ? "out" : "in")
        end
    end
    m.flow === nothing && print(io, "\n  Water flow: not solved (run solve_flow!)")
    water = _water_dissociation(m.reactions)
    water === nothing || print(io, "\n  Reactions: water dissociation, pKw = ", _format(water.pKw))
    print(io, "\n  Potential: ", nameof(typeof(m.potential)))
    k = m.problem.data.reference
    k == 0 ||
        print(io, "\n  Reference potential: φ = 0 at (", _rounded(coord[1, k]), ", ", _rounded(coord[2, k]), ") m")
    m.steady === nothing || print(io, "\n  Steady state: computed (results without a time argument)")
    return nothing
end
