# Routines for building the computational grid from the model geometry.

"""
    Grid

`Grid` is a structure that contains the computational grid used to discretise the model 
equations. The grid is generated from the model geometry with [`mesh`](@ref) function. 
A vertex-centred finite-volume method is used, with concentrations and electric potential 
defined at the grid nodes. Each cell is assigned to a domain, whose porous-medium properties 
are applied to that cell. In one dimension, each cell is an interval between two 
consecutive nodes.

The names of the domains and of the boundaries are returned by [`domain_names`](@ref) and
[`boundary_names`](@ref), and the coordinates of the nodes by [`coordinates`](@ref).
`display(grid)` gives the numbers of nodes and cells, the range of cell sizes and the number
of cells in each domain. When the package Plots.jl is loaded, the grid is drawn with
`plot(grid)`.

A `Grid` contains the following data:

- `grid`: the grid in the format of ExtendableGrids.jl, which is used by VoronoiFVM.jl for
  the discretisation. Each cell is labelled with the number of its domain, and each boundary
  element (a node in one dimension) with the number of its boundary;
- `domains`: the domain names, `domains[k]` being the name of the domain numbered ``k``;
- `boundaries`: the boundary names, `boundaries[k]` being the name of the boundary numbered
  ``k``;
- `geometry`: a copy of the geometry from which the grid was generated, so that later
  changes of the geometry do not affect the grid.
"""
struct Grid{G<:Geometry}
    grid::ExtendableGrid{Float64,Int32}
    geometry::G
    domains::Vector{Symbol}
    boundaries::Vector{Symbol}
end

domain_names(grid::Grid) = copy(grid.domains)
boundary_names(grid::Grid) = copy(grid.boundaries)

"""
    coordinates(grid::Grid{Geometry1D}) -> Vector{Float64}

Returns the coordinates ``x`` (m) of the computational grid nodes along the column (`Model1D`), 
ordered from left to right.
"""
coordinates(grid::Grid{Geometry1D}) = vec(copy(grid.grid[Coordinates]))

@doc raw"""
    mesh(geometry::Geometry1D; h) -> Grid
    mesh(geometry::Geometry1D; h_min, h_max=h_min, growth=1.1) -> Grid
    mesh(geometry::Geometry1D; nodes) -> Grid

Generate the computational grid of a one-dimensional model from its geometry. The ends of
all domains are nodes of the grid, so that each cell lies within a single domain and the
interfaces between domains are represented exactly. The positions of the nodes are specified
in one of the following three ways:

- `h`: the cell size (m). Each interval between consecutive ends of domains is divided into
  cells of equal size, not larger than `h`.
- `h_min`, `h_max` and `growth`: the cells are refined toward the boundaries of the column
  and toward the interfaces between domains, where steep gradients of the concentrations and
  of the potential commonly develop. Within each interval between consecutive ends of
  domains, the cell size is ``h_\mathrm{min}`` (m) at both ends of the interval and
  increases by the factor `growth` (–) from one cell to the next toward the centre of the
  interval, up to ``h_\mathrm{max}`` (m). The two central cells are adjusted to the length
  of the interval, and may therefore be up to 1.5 times larger than ``h_\mathrm{max}``. An
  interval not longer than ``2 h_\mathrm{min}`` is divided into cells of equal size, not
  larger than ``h_\mathrm{min}``.
- `nodes`: the coordinates of the nodes (m), in increasing order from the left to the right
  end of the column. The ends of all domains must be among the nodes.

Each cell is assigned to the last defined domain that contains it (see
[`add_domain!`](@ref)), and the grid is returned as a [`Grid`](@ref).

# Example
A sand column of 10 cm with a layer of clay between ``x`` = 4 cm and 6 cm, on a grid refined
toward the ends of the column and toward the interfaces between sand and clay:
```julia
geometry = Geometry1D()
add_domain!(geometry, :sand, Interval1D(0.0, 0.1))
add_domain!(geometry, :clay, Interval1D(0.04, 0.06))
grid = mesh(geometry; h_min=1.0e-4, h_max=1.0e-3)
```
"""
function mesh(
    geometry::Geometry1D;
    h::Union{Real,Nothing}=nothing,
    h_min::Union{Real,Nothing}=nothing,
    h_max::Union{Real,Nothing}=nothing,
    growth::Union{Real,Nothing}=nothing,
    nodes::Union{AbstractVector{<:Real},Nothing}=nothing,
)
    isempty(geometry.domains) && throw(ArgumentError("The geometry contains no domains; add one with add_domain!"))
    count(!isnothing, (h, h_min, nodes)) == 1 ||
        throw(ArgumentError("Exactly one of the keywords `h`, `h_min` and `nodes` must be given"))
    h_min === nothing &&
        (h_max !== nothing || growth !== nothing) &&
        throw(ArgumentError("The keywords `h_max` and `growth` require `h_min`"))
    outer = last(first(geometry.domains))
    ends = _domain_ends(geometry)
    if h !== nothing
        0 < h < Inf || throw(ArgumentError("The cell size `h` must be finite and positive, got $h"))
        x = _piecewise_nodes(ends, L -> _uniform_nodes(L, h))
    elseif h_min !== nothing
        h_max = something(h_max, h_min)
        growth = something(growth, 1.1)
        _check_refinement(h_min, h_max, growth)
        x = _piecewise_nodes(ends, L -> _refined_nodes(L, h_min, h_max, growth))
    else
        x = _given_nodes(nodes, ends, outer)
    end
    g = simplexgrid(x)
    names = domain_names(geometry)
    regions = g[CellRegions]
    for (name, shape) in geometry.domains
        k = Int32(findfirst(==(name), names))
        for i in eachindex(regions)
            shape.x1 < (x[i] + x[i + 1]) / 2 < shape.x2 && (regions[i] = k)
        end
    end
    g[NumCellRegions] = length(names)
    copied = Geometry1D(geometry.area, copy(geometry.domains))
    return Grid(g, copied, names, boundary_names(geometry))
end

# Ends of all domains, in increasing order. Ends closer than 1e-9 times the length of the
# column are merged, so that differences due to round-off do not produce vanishingly small
# cells.
function _domain_ends(geometry::Geometry1D)
    outer = last(first(geometry.domains))
    tol = 1.0e-9 * (outer.x2 - outer.x1)
    sorted = sort!(reduce(vcat, [[s.x1, s.x2] for (_, s) in geometry.domains]))
    ends = [sorted[1]]
    for e in sorted[2:end]
        e - ends[end] > tol && push!(ends, e)
    end
    ends[1], ends[end] = outer.x1, outer.x2
    return ends
end

# Return the nodes of the column, obtained by applying `generator` (a function of the length
# L that returns nodes on [0, L]) to each interval between consecutive ends of domains.
function _piecewise_nodes(ends, generator)
    x = [ends[1]]
    for (a, b) in zip(ends[1:(end - 1)], ends[2:end])
        append!(x, a .+ generator(b - a)[2:end])
        x[end] = b
    end
    return x
end

# Nodes on [0, L] with cells of equal size, not larger than h
function _uniform_nodes(L, h)
    n = max(1, ceil(Int, L / h - 1.0e-9))
    return collect(range(0.0, L; length=n + 1))
end

function _check_refinement(h_min, h_max, growth)
    0 < h_min <= h_max < Inf || throw(ArgumentError("The cell sizes must satisfy 0 < h_min ≤ h_max < ∞"))
    1 <= growth < Inf || throw(ArgumentError("The growth factor must be finite and ≥ 1, got $growth"))
    return nothing
end

# Return the nodes on [0, L], with cells of size h_min at both ends that grow by the factor
# `growth` toward the centre, up to h_max.
function _refined_nodes(L, h_min, h_max, growth)
    h_min < L / 2 || return _uniform_nodes(L, h_min)
    half = L / 2
    widths = Float64[]
    h, total = Float64(h_min), 0.0
    while total + h < half
        push!(widths, h)
        total += h
        h = min(h * growth, h_max)
    end
    # The remaining length is either merged with the last cell or added as a cell
    rest = half - total
    if rest < 0.5 * widths[end]
        widths[end] += rest
    else
        push!(widths, rest)
    end
    edges = cumsum(widths)
    edges[end] = half
    left = vcat(0.0, edges)
    right = L .- reverse(vcat(0.0, edges[1:(end - 1)]))
    return vcat(left, right)
end

# Check the nodes given by the user and return them, with the nodes closest to the ends of
# the domains set exactly to these ends.
function _given_nodes(nodes, ends, outer)
    x = collect(Float64, nodes)
    length(x) >= 2 && all(>(0), diff(x)) || throw(ArgumentError("The nodes must be strictly increasing"))
    tol = 1.0e-9 * (outer.x2 - outer.x1)
    abs(x[1] - outer.x1) <= tol && abs(x[end] - outer.x2) <= tol || throw(
        ArgumentError("The nodes must range from x = $(outer.x1) to x = $(outer.x2), the ends of the first domain")
    )
    for e in ends
        i = argmin(abs.(x .- e))
        abs(x[i] - e) <= tol || throw(ArgumentError("The end x = $e of a domain is not a node of the grid"))
        x[i] = e
    end
    return x
end

function Base.show(io::IO, ::MIME"text/plain", grid::Grid{Geometry1D})
    x = coordinates(grid)
    regions = grid.grid[CellRegions]
    h = diff(x)
    print(io, "Model1D grid: ", length(x), " nodes, ", length(regions), " cells")
    print(io, "\n  Cell size: ", @sprintf("%.3g", minimum(h)), " to ", @sprintf("%.3g", maximum(h)), " m")
    print(io, "\n  Domains:")
    width = maximum(length ∘ repr, grid.domains)
    for (k, name) in enumerate(grid.domains)
        print(io, "\n    ", rpad(repr(name), width), "  ", count(==(k), regions), " cells")
    end
    print(io, "\n  Boundaries:")
    for (name, node) in zip(grid.boundaries, (1, length(x)))
        print(io, "\n    ", rpad(repr(name), 6), "  x = ", x[node])
    end
    return nothing
end

# Return the domain number of each node. Where domains overlap, 
# the last defined domain that contains the node is returned.
function _node_domains(grid::Grid{Geometry1D})
    x = coordinates(grid)
    shapes = grid.geometry.domains
    outer = last(first(shapes))
    tol = 1.0e-9 * (outer.x2 - outer.x1)
    domain = zeros(Int, length(x))
    for (name, shape) in shapes
        k = findfirst(==(name), grid.domains)
        for i in eachindex(x)
            shape.x1 - tol <= x[i] <= shape.x2 + tol && (domain[i] = k)
        end
    end
    return domain
end
