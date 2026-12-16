# Routines for building the computational grid from the model geometry.

@doc raw"""
    Grid
    Grid(grid; domains, boundaries, thickness=1.0)

`Grid` contains the computational grid of a model, generated from its geometry with
[`mesh`](@ref). The equations are discretised by a vertex-centred finite-volume method, with
the concentrations and the potential defined at the nodes. The cells (intervals in one
dimension, triangles in two dimensions) are assigned to the domains, and the boundary
elements (nodes in one dimension, edges in two dimensions) to the boundaries.

The field `grid` holds the grid in the format of ExtendableGrids.jl, in which the cells and
the boundary elements are labelled with the numbers of their domains and boundaries. The
names belonging to these numbers are stored in `domains` and `boundaries`, and a copy of the
geometry in `geometry`.

# Grids generated outside SimEK
A two-dimensional triangular grid generated with other tools, for example Gmsh, is converted
by `Grid(grid; domains, boundaries, thickness)`. Here, `grid` is an `ExtendableGrid` whose
cells and boundary edges are labelled with region numbers, and the named tuples `domains`
and `boundaries` give the region numbers of each name, for example
`domains=(sand=1, clay=[2, 3])`; every region must be named. See [`Geometry2D`](@ref).

The finite-volume method requires a boundary-conforming Delaunay grid to ensure that 
the coefficients in the discrete fluxes are non-negative. Each coefficient is the length 
of the face shared by the control volumes of the two nodes divided by the distance between them.
A warning is issued if any edge has a negative coefficient, as the discretisation can no longer 
guarantee non-negative concentrations.
"""
struct Grid{G<:Geometry}
    grid::ExtendableGrid{Float64,Int32}
    geometry::G
    domains::Vector{Symbol}
    boundaries::Vector{Symbol}
end

function Grid(grid::ExtendableGrid; domains::NamedTuple, boundaries::NamedTuple, thickness::Real=1.0)
    dim_space(grid) == 2 ||
        throw(ArgumentError("Only two-dimensional grids are converted, got a grid of dimension $(dim_space(grid))"))
    cells = grid[CellNodes]
    size(cells, 1) == 3 || throw(ArgumentError("The cells of the grid must be triangles"))
    isempty(domains) && throw(ArgumentError("`domains` must name at least one domain"))
    cellregions = _renumbered(grid[CellRegions], domains, "domains", "cells")
    bfaceregions = _renumbered(grid[BFaceRegions], boundaries, "boundaries", "boundary edges")
    g = simplexgrid(
        Matrix{Float64}(grid[Coordinates]),
        Matrix{Int32}(cells),
        Vector{Int32}(cellregions),
        Matrix{Int32}(grid[BFaceNodes]),
        Vector{Int32}(bfaceregions),
    )
    _check_delaunay(g)
    geometry = Geometry2D(thickness, Pair{Symbol,Rectangle}[], Pair{Symbol,Segment}[])
    return Grid(g, geometry, collect(Symbol, keys(domains)), collect(Symbol, keys(boundaries)))
end

# Region numbers renumbered in the order of the names of `mapping`, a named tuple that gives
# the region numbers (an integer or a vector of integers) of each name
function _renumbered(regions, mapping::NamedTuple, keyword, elements)
    numbers = Dict{Int,Int}()
    for (k, (name, value)) in enumerate(pairs(mapping))
        values = value isa Integer ? [value] : value
        values isa AbstractVector{<:Integer} && !isempty(values) || throw(
            ArgumentError(
                "`$keyword` must give the region numbers of each name as an integer or a vector of integers, " *
                "got $(repr(value)) for $(repr(name))",
            ),
        )
        for r in values
            haskey(numbers, r) && throw(ArgumentError("The region $r is given to more than one name in `$keyword`"))
            r in regions || throw(
                ArgumentError("The grid contains no $elements of region $r, given to $(repr(name)) in `$keyword`")
            )
            numbers[r] = k
        end
    end
    unnamed = sort(unique(r for r in regions if !haskey(numbers, r)))
    isempty(unnamed) ||
        throw(ArgumentError("The regions $(join(unnamed, ", ")) of the $elements are not named in `$keyword`"))
    return [numbers[r] for r in regions]
end

# Warning if the grid contains edges with negative coefficients σ/h (not boundary-conforming
# Delaunay). The diagonals of a tensor-product grid have zero coefficients, which round-off
# may make slightly negative.
function _check_delaunay(grid::ExtendableGrid)
    edges = Base.CoreLogging.with_logger(Base.CoreLogging.NullLogger()) do
        return VoronoiFVM.nondelaunay(grid; tol=1.0e-12)
    end
    # An edge between cells of different domains is listed once per domain
    n = length(unique(minmax(e[1], e[2]) for e in edges))
    n == 0 || @warn(
        "The grid contains $n $(n == 1 ? "edge" : "edges") with negative coefficients: it is not a " *
            "boundary-conforming Delaunay grid, and the discretisation does not guarantee non-negative concentrations"
    )
    return nothing
end

domain_names(grid::Grid) = copy(grid.domains)
boundary_names(grid::Grid) = copy(grid.boundaries)

"""
    coordinates(grid::Grid{Geometry1D}) -> Vector{Float64}

Return the coordinates ``x`` (m) of the nodes of a one-dimensional grid, from the left to
the right end of the column.
"""
coordinates(grid::Grid{Geometry1D}) = vec(copy(grid.grid[Coordinates]))

"""
    coordinates(grid::Grid{Geometry2D}) -> Matrix{Float64}

Return the coordinates of the nodes of a two-dimensional grid as a matrix with two rows,
``x`` and ``y`` (m), and one column per node.
"""
coordinates(grid::Grid{Geometry2D}) = copy(grid.grid[Coordinates])

@doc raw"""
    mesh(geometry::Geometry1D; h) -> Grid
    mesh(geometry::Geometry1D; h_min, h_max=h_min, growth=1.1) -> Grid
    mesh(geometry::Geometry1D; nodes) -> Grid
    mesh(geometry::Geometry2D; h) -> Grid
    mesh(geometry::Geometry2D; h_max) -> Grid

Generate the computational grid of a model from its geometry.

# One dimension
In one dimension, the ends of all domains are nodes of the grid, so that each cell lies
within a single domain and the interfaces between domains are represented exactly. The positions of the nodes are specified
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

# Two dimensions
In two dimensions, the sides of the domains and the ends of the named parts of the boundary
are represented exactly by edges of the grid, and each triangle is assigned to the last
defined domain that contains it. Two types of grids can be generated, based on the keywords
passed to [`mesh`](@ref):

- `h=(Δx, Δy)`: a tensor-product grid (rectangular) is generated, through the sides of
  the domains and the ends of the boundary parts, with a uniform spacing not larger than
  ``\Delta x`` along ``x`` and ``\Delta y`` along ``y`` (m) between them; a single value
  applies to both directions. Each rectangle is divided into two triangles. Such a grid is
  suited to flow parallel to one of the axes, as in flow-through experiments.
- `h_max`: a conforming Delaunay triangulation with edges not longer than
  ``h_\mathrm{max}`` (m) and angles not smaller than 20°, generated by the program
  [Triangle](https://www.cs.cmu.edu/~quake/triangle.html) (see [Triangular grids](@ref)
  for its licence).

# Examples
A sand column of 10 cm with a layer of clay between ``x`` = 4 cm and 6 cm, on a grid refined
toward the ends of the column and toward the interfaces between sand and clay:
```julia
geometry = Geometry1D()
add_domain!(geometry, :sand, Interval1D(0.0, 0.1))
add_domain!(geometry, :clay, Interval1D(0.04, 0.06))
grid = mesh(geometry; h_min=1.0e-4, h_max=1.0e-3)
```

A vertical section of 1 m × 0.12 m ([`Geometry2D`](@ref)), with a spacing of 1 cm along
``x`` and 0.25 mm along ``y``:
```julia
grid = mesh(geometry; h=(0.01, 2.5e-4))
```

The same section on a triangular grid with edges not longer than 5 mm:
```julia
grid = mesh(geometry; h_max=0.005)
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

function mesh(geometry::Geometry2D; h::Union{Real,Tuple{Real,Real},Nothing}=nothing, h_max::Union{Real,Nothing}=nothing)
    isempty(geometry.domains) && throw(ArgumentError("The geometry contains no domains; add one with add_domain!"))
    count(!isnothing, (h, h_max)) == 1 || throw(
        ArgumentError(
            "Exactly one of the keywords `h` (grid spacing of a tensor-product grid) and `h_max` (largest edge " *
            "length of a triangular grid) must be given",
        ),
    )
    h_max === nothing || return _triangle_mesh(geometry, h_max)
    Δx, Δy = h isa Real ? (h, h) : h
    0 < Δx < Inf && 0 < Δy < Inf || throw(ArgumentError("The grid spacing must be finite and positive, got $h"))
    X0, Y0, parts = _breakpoints(geometry)
    X = _piecewise_nodes(X0, L -> _uniform_nodes(L, Δx))
    Y = _piecewise_nodes(Y0, L -> _uniform_nodes(L, Δy))
    g = simplexgrid(X, Y)
    coord = g[Coordinates]
    # Domain of each triangle: the last defined domain that contains its centroid
    names = domain_names(geometry)
    cells, regions = g[CellNodes], g[CellRegions]
    for (name, s) in geometry.domains
        k = Int32(findfirst(==(name), names))
        for c in axes(cells, 2)
            x = (coord[1, cells[1, c]] + coord[1, cells[2, c]] + coord[1, cells[3, c]]) / 3
            y = (coord[2, cells[1, c]] + coord[2, cells[2, c]] + coord[2, cells[3, c]]) / 3
            s.x1 < x < s.x2 && s.y1 < y < s.y2 && (regions[c] = k)
        end
    end
    g[NumCellRegions] = length(names)
    # Boundary of each boundary edge: the part of the boundary that contains its midpoint. The
    # boundary regions of simplexgrid(X, Y) are 1 at the bottom, 2 on the right, 3 at the top
    # and 4 on the left.
    bnames = boundary_names(geometry)
    bnodes, bregions = g[BFaceNodes], g[BFaceRegions]
    for f in eachindex(bregions)
        side = (:bottom, :right, :top, :left)[bregions[f]]
        i = side in (:left, :right) ? 2 : 1
        bregions[f] = _boundary_number(parts, bnames, side, (coord[i, bnodes[1, f]] + coord[i, bnodes[2, f]]) / 2)
    end
    g[NumBFaceRegions] = length(bnames)
    return Grid(g, _copy(geometry), names, bnames)
end

_copy(geometry::Geometry2D) = Geometry2D(geometry.thickness, copy(geometry.domains), copy(geometry.boundaries))

# Coordinates x and y of the sides of all domains and of the ends of the parts of the outer
# boundary (merged within the tolerance of the geometry), and the parts of the boundary
function _breakpoints(geometry::Geometry2D)
    outer = last(first(geometry.domains))
    tol = _tolerance(outer)
    parts = _boundary_parts(geometry)
    xs = reduce(vcat, [[s.x1, s.x2] for (_, s) in geometry.domains])
    ys = reduce(vcat, [[s.y1, s.y2] for (_, s) in geometry.domains])
    for (_, side, lo, hi) in parts
        append!(side in (:left, :right) ? ys : xs, (lo, hi))
    end
    return _merged_ends(xs, outer.x1, outer.x2, tol), _merged_ends(ys, outer.y1, outer.y2, tol), parts
end

# Number of the boundary to which the point at the coordinate t along a side belongs
function _boundary_number(parts, bnames, side, t)
    k = findfirst(p -> p[2] === side && p[3] < t < p[4], parts)
    return Int32(findfirst(==(parts[k][1]), bnames))
end

# Number of the last defined domain that contains the point (x, y)
function _domain_number(geometry::Geometry2D, names, x, y)
    k = 0
    for (name, s) in geometry.domains
        s.x1 < x < s.x2 && s.y1 < y < s.y2 && (k = findfirst(==(name), names))
    end
    return k
end

# Conforming Delaunay triangulation of a planar straight-line graph by the program Triangle
# (J. R. Shewchuk), called through Triangulate.jl, with edges not longer than h_max.
# Arguments: the coordinates of the points (2 × N), the segments (2 × S, numbers of their
# end points) with their markers, the regions (4 × R: coordinates of a point of the region,
# attribute, largest area of the triangles) and h_max. Returns the coordinates of the nodes,
# the nodes and the attribute of each triangle, and the segments of the grid with their
# markers.
#
# The switches of Triangle are p (planar straight-line graph), A (attributes of the regions),
# q (smallest angle of 20°), u (refinement of the triangles for which the function set by
# triunsuitable! returns true, here those with an edge longer than h_max), D (conforming
# Delaunay triangulation) and Q (no output). Triangulate.jl stores this function in a global
# variable; it is therefore set before each triangulation.
function _triangulate(
    points::Matrix{Float64}, segments::Matrix{Int32}, markers::Vector{Int32}, regions::Matrix{Float64}, h_max::Float64
)
    longest = (h_max * (1 + 1.0e-6))^2      # tolerance for the segments of length h_max
    Triangulate.triunsuitable!() do x1, y1, x2, y2, x3, y3, _
        return max((x2 - x1)^2 + (y2 - y1)^2, (x3 - x2)^2 + (y3 - y2)^2, (x1 - x3)^2 + (y1 - y3)^2) > longest
    end
    input = Triangulate.TriangulateIO()
    input.pointlist = points
    input.segmentlist = segments
    input.segmentmarkerlist = markers
    input.regionlist = regions
    output, _ = Triangulate.triangulate("pAquDQ", input)
    return (
        output.pointlist,
        output.trianglelist,
        output.triangleattributelist,
        output.segmentlist,
        output.segmentmarkerlist,
    )
end

# Triangular grid generated by Triangle. The rectangles of the domains are partitioned into
# the rectangles of the tensor product of the breakpoints, each of which lies in a single
# domain. The outer boundary, divided at the ends of its parts, and the sides between
# rectangles of different domains are the segments of the triangulation; one point per
# rectangle defines the domain of the triangles around it.
function _triangle_mesh(geometry::Geometry2D, h_max::Real)
    0 < h_max < Inf || throw(ArgumentError("The largest edge length `h_max` must be finite and positive, got $h_max"))
    X, Y, parts = _breakpoints(geometry)
    names, bnames = domain_names(geometry), boundary_names(geometry)
    nx, ny = length(X), length(Y)
    domain = [
        _domain_number(geometry, names, (X[i] + X[i + 1]) / 2, (Y[j] + Y[j + 1]) / 2) for
        i in 1:(nx - 1), j in 1:(ny - 1)
    ]
    points = NTuple{2,Float64}[]
    index = zeros(Int, nx, ny)                  # number of the breakpoint (X[i], Y[j]) among the points
    segments, markers = NTuple{2,Int}[], Int32[]
    interface = Int32(length(bnames) + 1)       # marker of the sides between domains
    function point!(i, j)
        index[i, j] == 0 || return index[i, j]
        push!(points, (X[i], Y[j]))
        return index[i, j] = length(points)
    end
    # Segment between two breakpoints, divided into pieces of equal length not larger than h_max
    function segment!(a, b, marker)
        start, stop = point!(a...), point!(b...)
        (xa, ya), (xb, yb) = points[start], points[stop]
        t = _uniform_nodes(1.0, h_max / hypot(xb - xa, yb - ya))
        previous = start
        for k in 2:length(t)
            if k == length(t)
                current = stop
            else
                push!(points, (xa + t[k] * (xb - xa), ya + t[k] * (yb - ya)))
                current = length(points)
            end
            push!(segments, (previous, current))
            push!(markers, marker)
            previous = current
        end
        return nothing
    end
    for i in 1:nx, j in 1:(ny - 1)              # sides parallel to the y axis
        if i == 1 || i == nx
            segment!(
                (i, j), (i, j + 1), _boundary_number(parts, bnames, i == 1 ? :left : :right, (Y[j] + Y[j + 1]) / 2)
            )
        elseif domain[i - 1, j] != domain[i, j]
            segment!((i, j), (i, j + 1), interface)
        end
    end
    for j in 1:ny, i in 1:(nx - 1)              # sides parallel to the x axis
        if j == 1 || j == ny
            segment!(
                (i, j), (i + 1, j), _boundary_number(parts, bnames, j == 1 ? :bottom : :top, (X[i] + X[i + 1]) / 2)
            )
        elseif domain[i, j - 1] != domain[i, j]
            segment!((i, j), (i + 1, j), interface)
        end
    end
    # One point per rectangle, with the domain number as attribute (the fourth value, the
    # largest area of the triangles, is not used)
    regions = Float64[]
    for i in 1:(nx - 1), j in 1:(ny - 1)
        append!(regions, ((X[i] + X[i + 1]) / 2, (Y[j] + Y[j + 1]) / 2, domain[i, j], 0.0))
    end
    coord, cells, attributes, bfaces, bmarkers = _triangulate(
        [p[k] for k in 1:2, p in points],
        Int32[s[k] for k in 1:2, s in segments],
        markers,
        reshape(regions, 4, :),
        Float64(h_max),
    )
    boundary = bmarkers .!= interface
    g = simplexgrid(
        Matrix{Float64}(coord),
        Matrix{Int32}(cells),
        Int32.(round.(vec(attributes))),
        Matrix{Int32}(bfaces[:, boundary]),
        Vector{Int32}(bmarkers[boundary]),
    )
    g[NumCellRegions] = length(names)
    g[NumBFaceRegions] = length(bnames)
    _check_delaunay(g)
    return Grid(g, _copy(geometry), names, bnames)
end

# Ends of all domains of a one-dimensional geometry, in increasing order
function _domain_ends(geometry::Geometry1D)
    outer = last(first(geometry.domains))
    values = reduce(vcat, [[s.x1, s.x2] for (_, s) in geometry.domains])
    return _merged_ends(values, outer.x1, outer.x2, 1.0e-9 * (outer.x2 - outer.x1))
end

# The coordinates `values`, which lie between `lo` and `hi`, sorted, with those closer than
# `tol` merged, so that differences due to round-off do not produce vanishingly small cells.
# The first and last values are set to `lo` and `hi`.
function _merged_ends(values, lo, hi, tol)
    sorted = sort(values)
    ends = [sorted[1]]
    for e in sorted[2:end]
        e - ends[end] > tol && push!(ends, e)
    end
    ends[1], ends[end] = lo, hi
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

# Numbers of nodes and elements (triangles) of a two-dimensional grid, and type of the mesh.
# The geometry of an imported grid has no domains.
function _mesh_summary(grid::Grid{Geometry2D})
    g = grid.grid
    kind = if isempty(grid.geometry.domains)
        "imported mesh"
    elseif haskey(g, XCoordinates)
        "tensor-product mesh"
    else
        "Delaunay triangular mesh"
    end
    return string(size(g[Coordinates], 2), " nodes, ", size(g[CellNodes], 2), " elements (", kind, ")")
end

function Base.show(io::IO, ::MIME"text/plain", grid::Grid{Geometry2D})
    g = grid.grid
    coord, cells, regions = g[Coordinates], g[CellNodes], g[CellRegions]
    bnodes, bregions = g[BFaceNodes], g[BFaceRegions]
    print(io, "Model2D grid: ", _mesh_summary(grid))
    if haskey(g, XCoordinates)
        X, Y = g[XCoordinates], g[YCoordinates]
        print(io, "\n  Grid lines: ", length(X), " × ", length(Y))
        print(io, "\n  Spacing: Δx = ", _range_string(diff(X)), ", Δy = ", _range_string(diff(Y)), " m")
    else
        lengths = [_distance(coord, cells[i, c], cells[mod1(i + 1, 3), c]) for i in 1:3 for c in axes(cells, 2)]
        print(io, "\n  Edge length: ", _range_string(lengths), " m")
    end
    print(io, "\n  Domains:")
    width = maximum(length ∘ repr, grid.domains)
    for (k, name) in enumerate(grid.domains)
        print(io, "\n    ", rpad(repr(name), width), "  ", count(==(k), regions), " elements")
    end
    print(io, "\n  Boundaries:")
    width = maximum(length ∘ repr, grid.boundaries; init=0)
    for (k, name) in enumerate(grid.boundaries)
        faces = findall(==(k), bregions)
        len = sum((_distance(coord, bnodes[1, f], bnodes[2, f]) for f in faces); init=0.0)
        print(
            io, "\n    ", rpad(repr(name), width), "  ", length(faces), " edges, length ", @sprintf("%.6g", len), " m"
        )
    end
    return nothing
end

_distance(coord, a, b) = hypot(coord[1, a] - coord[1, b], coord[2, a] - coord[2, b])

# Range of positive values, for example "0.001 to 0.01", or a single value if they are equal
function _range_string(values)
    lo, hi = extrema(values)
    isapprox(lo, hi; rtol=1.0e-9) && return @sprintf("%.3g", lo)
    return @sprintf("%.3g to %.3g", lo, hi)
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

# Return the domain number of each node of a two-dimensional grid: the domain of the last
# defined rectangle that contains the node, as in one dimension. For a grid generated outside
# SimEK, whose geometry contains no rectangles, the largest domain number among the triangles
# around the node.
function _node_domains(grid::Grid{Geometry2D})
    g = grid.grid
    coord = g[Coordinates]
    shapes = grid.geometry.domains
    domain = zeros(Int, size(coord, 2))
    if isempty(shapes)
        cells, regions = g[CellNodes], g[CellRegions]
        for c in axes(cells, 2), k in view(cells, :, c)
            domain[k] = max(domain[k], regions[c])
        end
        return domain
    end
    tol = _tolerance(last(first(shapes)))
    for (name, s) in shapes
        r = findfirst(==(name), grid.domains)
        for k in axes(coord, 2)
            x, y = coord[1, k], coord[2, k]
            s.x1 - tol <= x <= s.x2 + tol && s.y1 - tol <= y <= s.y2 + tol && (domain[k] = r)
        end
    end
    return domain
end

# Voronoi factors of the triangles of a two-dimensional grid, computed with the expressions
# of VoronoiFVM for Cartesian coordinates, so that the flow and the transport are discretised
# with the same control volumes. For the local edge e of triangle c, edgefactors[e, c] is the
# contribution of the triangle to σ/h, the length of the face between the control volumes of
# the two nodes divided by the length of the edge; it equals half the cotangent of the angle
# opposite the edge. nodefactors[i, c] is the part of the control volume (area, m²) of the
# local node i that lies in the triangle. The local edges are numbered as in
# `local_celledgenodes(Triangle2D)` of ExtendableGrids.
function _voronoi_factors(grid::ExtendableGrid)
    coord, cells = grid[Coordinates], grid[CellNodes]
    en = ExtendableGrids.local_celledgenodes(ExtendableGrids.Triangle2D)
    edgefactors, nodefactors = zeros(3, size(cells, 2)), zeros(3, size(cells, 2))
    for c in axes(cells, 2)
        # Squared lengths of the edges and area of the triangle
        dd = ntuple(3) do e
            a, b = cells[en[1, e], c], cells[en[2, e], c]
            return (coord[1, a] - coord[1, b])^2 + (coord[2, a] - coord[2, b])^2
        end
        p1, p2, p3 = cells[1, c], cells[2, c], cells[3, c]
        area =
            abs(
                (coord[1, p2] - coord[1, p1]) * (coord[2, p3] - coord[2, p1]) -
                (coord[1, p3] - coord[1, p1]) * (coord[2, p2] - coord[2, p1]),
            ) / 2
        for e in 1:3
            edgefactors[e, c] = (dd[mod1(e + 1, 3)] + dd[mod1(e + 2, 3)] - dd[e]) / (8 * area)
            nodefactors[en[1, e], c] += edgefactors[e, c] * dd[e] / 4
            nodefactors[en[2, e], c] += edgefactors[e, c] * dd[e] / 4
        end
    end
    return edgefactors, nodefactors
end
