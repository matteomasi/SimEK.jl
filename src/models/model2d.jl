# Two-dimensional model

# 2D steady water flow
struct WaterFlow2D
    head::Vector{Float64}               # piezometric head at the nodes (m)
    darcy::Matrix{Float64}              # Darcy flux in each triangle, 2 × cells (m s⁻¹)
    # Water flux through the boundary, positive out of the model (m s⁻¹), and length of the
    # boundary that belongs to each node (m), per boundary region and node
    boundary_flux::Matrix{Float64}
    boundary_length::Matrix{Float64}
end

@doc raw"""
    Model2D(grid; species, initial, medium=PorousMedium(), boundaries=(;),
            potential=Electroneutrality(), temperature=298.15, reference=nothing,
            reactions=nothing)

Creates a two-dimensional model on the grid `grid`, generated from a `Geometry2D`](@ref).
The keywords have the same meaning as in [`Model1D`](@ref). `boundaries` specifies one boundary 
condition for each boundary name in the grid. `reference` specifies a point ``(x, y)`` (m) 
whose nearest grid node is assigned zero potential if no boundary condition fixes the potential. 
By default, the reference node is the first node of the first `Outflow` boundary or, 
if no outflow boundary is defined, the first node of the first boundary.

Electroosmotic flow, the coupling with PhreeqcRM and [`Compartment`](@ref) boundaries are
not implemented in two dimensions, and the transport ([`run!`](@ref),
[`steady_state!`](@ref)) is not implemented yet.

# Water flow
The steady Darcy flow is computed by [`solve_flow!`](@ref) from
``\nabla \cdot (K_h \nabla h) = 0``, where ``K_h`` (m s⁻¹) is the hydraulic conductivity
of each domain and ``h`` (m) the piezometric head. The head is prescribed at
[`Reservoir`](@ref) and [`Outflow`](@ref) boundaries and at [`Inflow`](@ref) boundaries
with `head`; the water flux is prescribed at [`Inflow`](@ref) boundaries with `water_flux`
and is zero at [`NoFlux`](@ref) boundaries. A prescribed water flux therefore requires at
least one boundary with a prescribed head, and water flow requires ``K_h > 0`` in all
domains.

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
h = head(model)                                  # m at the nodes
q_D = darcy_flow(model)                          # m s⁻¹ in each triangle
```
"""
mutable struct Model2D
    grid::Grid{Geometry2D}
    species::Vector{Species}
    media::Vector{PorousMedium}
    temperature::Float64
    potential::PotentialModel
    boundaries::Vector{BoundaryCondition}
    reactions::Union{Nothing,Vector{KineticReaction}}
    reference::Int                          # node at which φ = 0 (0 if a boundary fixes φ)
    concentrations::Matrix{Float64}         # initial concentrations (species × nodes)
    flow::Union{Nothing,WaterFlow2D}        # nothing until the flow is solved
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
    any(m -> !iszero(m.electroosmotic_permeability), media) &&
        throw(ArgumentError("Electroosmotic flow is not implemented in Model2D"))
    conditions = _boundary_conditions(boundaries, grid)
    any(b -> b isa Compartment, conditions) &&
        throw(ArgumentError("Compartment boundaries are not implemented in Model2D"))
    any(_phreeqc_boundary, conditions) &&
        throw(ArgumentError("Boundaries given by PHREEQC definitions are not implemented in Model2D"))
    _check_electric_conditions(potential, conditions)
    _check_water_flow(media, conditions)
    ref = _reference_node(conditions, reference, grid)

    # Concentrations at the nodes: the initial composition of the domain of each node, and the
    # composition of the reservoir at the nodes of a Reservoir boundary
    compositions = _initial_compositions(initial, grid)
    for (name, composition) in zip(grid.domains, compositions)
        _check_electroneutral(species, composition, "initial composition of the domain $(repr(name))")
    end
    for (name, b) in zip(grid.boundaries, conditions)
        b isa Union{Reservoir,Inflow} &&
            _check_electroneutral(species, b.concentrations, "composition of the boundary $(repr(name))")
    end
    domains = _node_domains(grid)
    c = reduce(hcat, [concentration_vector(species, compositions[r]) for r in domains])
    bnodes, bregions = grid.grid[BFaceNodes], grid.grid[BFaceRegions]
    for f in eachindex(bregions), k in view(bnodes, :, f)
        b = conditions[bregions[f]]
        b isa Reservoir && (c[:, k] = concentration_vector(species, b.concentrations))
    end

    model = Model2D(
        grid, [copy(s) for s in species], media, Float64(temperature), potential, conditions, reactions, ref, c, nothing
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

# Check that the boundary conditions and the media determine the water flow: a prescribed
# water flux requires a boundary with a prescribed head, and flow requires a positive
# hydraulic conductivity in all domains. The direction of the flow at inflow and outflow
# boundaries is checked when the flow is solved.
function _check_water_flow(media, conditions::AbstractVector{BoundaryCondition})
    water = water_condition.(conditions)
    heads = [value for (kind, value) in water if kind === :head]
    fluxes = [value for (kind, value) in water if kind === :flux]
    isempty(heads) &&
        any(!iszero, fluxes) &&
        throw(
            ArgumentError(
                "A prescribed water flux requires a boundary with a prescribed head (Reservoir, Outflow, or Inflow " *
                "with `head`), through which the water leaves",
            ),
        )
    flows = any(!iszero, fluxes) || !allequal(heads)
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
by [`head`](@ref) and [`darcy_flow`](@ref). The water flux through the boundaries with a
prescribed head is computed from the water balance of the control volumes of their nodes,
so that the outflow equals the inflow to round-off. An error is raised if water enters the
model through an [`Outflow`](@ref) boundary, or leaves it through an [`Inflow`](@ref)
boundary.
"""
function solve_flow!(model::Model2D)
    model.flow = _water_flow(model.grid, model.media, model.boundaries)
    return model
end

# Steady Darcy flow on a two-dimensional grid. The discrete balance of the control volume of
# node k is
#     Σₗ (σₖₗ/hₖₗ) K (hₖ − hₗ) = sₖ − Qₖ,
# where the sum runs over the edges of the triangles around k, with the conductivity of each
# triangle, sₖ is the water that enters through the parts of the boundary with a prescribed
# water flux, and Qₖ the water that leaves through the parts with a prescribed head (all per
# unit thickness, m² s⁻¹). The heads of the other nodes are the unknowns of a linear system;
# Qₖ then follows from the balance.
function _water_flow(grid::Grid{Geometry2D}, media, conditions)
    g = grid.grid
    coord, cells, regions = g[Coordinates], g[CellNodes], g[CellRegions]
    bnodes, bregions = g[BFaceNodes], g[BFaceRegions]
    nnodes, ncells, nb = size(coord, 2), size(cells, 2), length(conditions)
    K = [m.hydraulic_conductivity for m in media]
    water = water_condition.(conditions)

    # Length of the boundary of each node in each region, prescribed heads and inflows
    boundary_length = zeros(nb, nnodes)
    for f in eachindex(bregions), k in view(bnodes, :, f)
        boundary_length[bregions[f], k] += _distance(coord, bnodes[1, f], bnodes[2, f]) / 2
    end
    fixed, h = falses(nnodes), zeros(nnodes)
    inflow = zeros(nnodes)
    for r in 1:nb, k in 1:nnodes
        boundary_length[r, k] > 0 || continue
        kind, value = water[r]
        if kind === :head
            fixed[k], h[k] = true, value
        else
            inflow[k] += value * boundary_length[r, k]
        end
    end

    heads = [value for (kind, value) in water if kind === :head]
    if all(iszero, inflow) && allequal(heads)
        # No flow: uniform head, zero if no boundary prescribes it
        fill!(h, isempty(heads) ? 0.0 : first(heads))
        Q = zeros(nnodes)
    else
        en = ExtendableGrids.local_celledgenodes(ExtendableGrids.Triangle2D)
        edgefactors, _ = _voronoi_factors(g)
        rows, cols, values = Int[], Int[], Float64[]
        for c in 1:ncells, e in 1:3
            w = edgefactors[e, c] * K[regions[c]]
            a, b = cells[en[1, e], c], cells[en[2, e], c]
            append!(rows, (a, a, b, b))
            append!(cols, (a, b, b, a))
            append!(values, (w, -w, w, -w))
        end
        A = sparse(rows, cols, values, nnodes, nnodes)
        free = findall(!, fixed)
        # LU factorisation (UMFPACK), with one step of iterative refinement: on strongly
        # anisotropic grids, the residual of the first solution is not negligible compared
        # with the inflow, and the water balance would not close to round-off
        F = lu(A[free, free])
        b = inflow[free] - A[free, fixed] * h[fixed]
        h[free] = F \ b
        h[free] += F \ (b - A[free, free] * h[free])
        Q = inflow - A * h
        Q[free] .= 0.0
    end

    # Darcy flux in each triangle, from the gradient of the linear interpolant of the head
    darcy = zeros(2, ncells)
    for c in 1:ncells
        p1, p2, p3 = cells[1, c], cells[2, c], cells[3, c]
        x21, y21 = coord[1, p2] - coord[1, p1], coord[2, p2] - coord[2, p1]
        x31, y31 = coord[1, p3] - coord[1, p1], coord[2, p3] - coord[2, p1]
        h21, h31 = h[p2] - h[p1], h[p3] - h[p1]
        det = x21 * y31 - x31 * y21
        darcy[1, c] = -K[regions[c]] * (h21 * y31 - h31 * y21) / det
        darcy[2, c] = -K[regions[c]] * (x21 * h31 - x31 * h21) / det
    end

    # Water flux through the boundary, positive out of the model: the prescribed flux, or the
    # outflow Qₖ of the node divided by the length of its boundary with a prescribed head
    boundary_flux = zeros(nb, nnodes)
    head_length = vec(sum(boundary_length[[kind === :head for (kind, _) in water], :]; dims=1))
    for r in 1:nb, k in 1:nnodes
        boundary_length[r, k] > 0 || continue
        kind, value = water[r]
        boundary_flux[r, k] = kind === :head ? Q[k] / head_length[k] : -value
    end
    _check_flow_direction(boundary_flux, conditions, grid.boundaries)
    return WaterFlow2D(h, darcy, boundary_flux, boundary_length)
end

# Error if water enters through an outflow boundary or leaves through an inflow boundary,
# beyond round-off relative to the largest boundary flux
function _check_flow_direction(boundary_flux, conditions, names)
    tol = 1.0e-9 * maximum(abs, boundary_flux; init=0.0)
    for (r, b) in enumerate(conditions)
        if b isa Outflow && any(<(-tol), view(boundary_flux, r, :))
            throw(ArgumentError("Water enters the model through the outflow boundary $(repr(names[r]))"))
        elseif b isa Inflow && any(>(tol), view(boundary_flux, r, :))
            throw(ArgumentError("Water leaves the model through the inflow boundary $(repr(names[r]))"))
        end
    end
    return nothing
end

# Error if the flow of the model has not been solved
function _check_flow(model::Model2D)
    model.flow === nothing && throw(ArgumentError("The water flow has not been solved: use solve_flow!(model) first"))
    return nothing
end

"""
    coordinates(model::Model2D) -> Matrix{Float64}

Return the coordinates of the nodes of a two-dimensional model as a matrix with two rows,
``x`` and ``y`` (m), and one column per node.
"""
coordinates(model::Model2D) = coordinates(model.grid)

@doc raw"""
    head(model::Model2D) -> Vector{Float64}

Return the piezometric head ``h`` (m) at the nodes of a two-dimensional model, computed by
[`solve_flow!`](@ref). If the head is not prescribed at any boundary, it is set to zero.
"""
function head(model::Model2D)
    _check_flow(model)
    return copy(model.flow.head)
end

@doc raw"""
    darcy_flow(model::Model2D) -> Matrix{Float64}

Return the Darcy flux ``\mathbf{q}_D = -K_h \nabla h`` (m s⁻¹) in each element of a
two-dimensional model, computed by [`solve_flow!`](@ref), as a matrix with two rows, the
components along ``x`` and ``y``, and one column per element. The flux is uniform within
each element, since the head varies linearly between its nodes.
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
    print(io, "\n  Temperature: ", m.temperature, " K")
    print(io, "\n  Domains:")
    width = maximum(length ∘ repr, m.grid.domains)
    for (name, medium) in zip(m.grid.domains, m.media)
        print(io, "\n    ", rpad(repr(name), width), "  ", _summary(medium))
    end
    print(io, "\n  Boundaries:")
    width = maximum(length ∘ repr, m.grid.boundaries)
    for (r, (name, b)) in enumerate(zip(m.grid.boundaries, m.boundaries))
        print(io, "\n    ", rpad(repr(name), width), "  ", _summary(b))
        if m.flow !== nothing && !(b isa NoFlux)
            Q = m.grid.geometry.thickness * sum(m.flow.boundary_flux[r, :] .* m.flow.boundary_length[r, :])
            print(io, "; water flow ", @sprintf("%.4g", abs(Q)), " m³/s ", Q > 0 ? "out" : "in")
        end
    end
    m.flow === nothing && print(io, "\n  Water flow: not solved (run solve_flow!)")
    water = _water_dissociation(m.reactions)
    water === nothing ||
        print(io, "\n  Reactions: water dissociation, pKw = ", water.pKw, ", k = ", water.rate, " m³/(mol s)")
    print(io, "\n  Potential: ", nameof(typeof(m.potential)))
    m.reference == 0 || print(
        io,
        "\n  Reference potential: φ = 0 at (",
        _rounded(coord[1, m.reference]),
        ", ",
        _rounded(coord[2, m.reference]),
        ") m",
    )
    return nothing
end
