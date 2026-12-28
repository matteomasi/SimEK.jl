# Functions for plotting the model geometry, the computational grid and the fields of
# two-dimensional models.
#
# Plotting is implemented through the RecipesBase.jl interface, which allows Plots.jl to
# draw types defined by other packages. Thus, `plot(geometry)`, `plot(grid)` and
# `plot(model, values)` are available when Plots.jl is loaded, without making it a dependency
# of SimEK.

# Lower and upper y of the band that represents the column (the plot has unit height)
const _BAND = (0.475, 0.525)
# Lower and upper y of the vertical ticks that mark the nodes of the grid
const _TICKS = (0.35, 0.65)

@recipe function f(geometry::Geometry1D)
    isempty(geometry.domains) && throw(ArgumentError("The geometry contains no domains"))
    names = domain_names(geometry)
    xguide --> "x (m)"
    yticks --> false
    yshowaxis --> false
    ylims --> (0.0, 1.0)
    grid --> false
    legend --> :outerright
    size --> (700, 220)
    lo, hi = _BAND
    for (i, (name, shape)) in enumerate(geometry.domains)
        first_shape = findfirst(p -> first(p) == name, geometry.domains) == i
        @series begin
            seriestype := :shape
            seriescolor := findfirst(==(name), names)
            linewidth := 0
            label := first_shape ? string(name) : ""
            [shape.x1, shape.x2, shape.x2, shape.x1], [lo, lo, hi, hi]
        end
    end
    for (j, (name, x)) in enumerate(zip(boundary_names(geometry), _boundary_coordinates(geometry)))
        @series begin
            seriestype := :scatter
            seriescolor := length(names) + j
            markersize --> 7
            label := string(name)
            [x], [0.5]
        end
    end
end

@recipe function f(g::Grid{Geometry1D})
    x = coordinates(g)
    regions = g.grid[CellRegions]
    title --> "$(length(x)) nodes, $(length(regions)) cells"
    xguide --> "x (m)"
    yticks --> false
    yshowaxis --> false
    ylims --> (0.0, 1.0)
    grid --> false
    legend --> :outerright
    size --> (700, 240)
    # Nodes
    @series begin
        seriestype := :path
        seriescolor := :black
        linewidth --> 0.5
        label := ""
        vec(permutedims(hcat(x, x, fill(NaN, length(x))))), repeat([_TICKS..., NaN], length(x))
    end
    # Cells of each domain, drawn as one band per group of consecutive cells
    lo, hi = _BAND
    runs = _region_runs(regions)
    for (k, name) in enumerate(g.domains)
        xs, ys = Float64[], Float64[]
        for (region, i, j) in runs
            region == k || continue
            append!(xs, (x[i], x[j + 1], x[j + 1], x[i], NaN))
            append!(ys, (lo, lo, hi, hi, NaN))
        end
        isempty(xs) && continue
        @series begin
            seriestype := :shape
            seriescolor := k
            linewidth := 0
            label := string(name)
            xs, ys
        end
    end
    for (j, (name, node)) in enumerate(zip(g.boundaries, (1, length(x))))
        @series begin
            seriestype := :scatter
            seriescolor := length(g.domains) + j
            markersize --> 7
            label := string(name)
            [x[node]], [0.5]
        end
    end
end

# Groups of consecutive cells that belong to the same domain, as tuples (number of the domain,
# first cell, last cell)
function _region_runs(regions)
    runs = Tuple{Int,Int,Int}[]
    i = 1
    for j in eachindex(regions)
        if j == lastindex(regions) || regions[j + 1] != regions[i]
            push!(runs, (Int(regions[i]), i, j))
            i = j + 1
        end
    end
    return runs
end

# Two-dimensional geometries and grids. Each domain, the grid edges and each boundary are drawn
# as a single series, so that plots of fine grids are built quickly.

@recipe function f(geometry::Geometry2D)
    isempty(geometry.domains) && throw(ArgumentError("The geometry contains no domains"))
    names = domain_names(geometry)
    xguide --> "x (m)"
    yguide --> "y (m)"
    aspect_ratio --> :equal
    grid --> false
    legend --> :outerright
    # One series per shape, in the order of definition, so that the domains defined later are
    # drawn over the earlier ones
    for (i, (name, s)) in enumerate(geometry.domains)
        first_shape = findfirst(p -> first(p) == name, geometry.domains) == i
        @series begin
            seriestype := :shape
            seriescolor := findfirst(==(name), names)
            linewidth := 0
            label := first_shape ? string(name) : ""
            [s.x1, s.x2, s.x2, s.x1], [s.y1, s.y1, s.y2, s.y2]
        end
    end
    outer = last(first(geometry.domains))
    parts = _boundary_parts(geometry)
    for (j, name) in enumerate(boundary_names(geometry))
        xs, ys = Float64[], Float64[]
        for (n, side, lo, hi) in parts
            n === name || continue
            x, y = _part_line(outer, side, lo, hi)
            append!(xs, (x..., NaN))
            append!(ys, (y..., NaN))
        end
        for (n, s) in geometry.internal
            n === name || continue
            x, y = _outline(s)
            append!(xs, (x..., NaN))
            append!(ys, (y..., NaN))
            # The interior of an internal boundary does not belong to the model
            @series begin
                seriestype := :shape
                seriescolor := :white
                linewidth := 0
                label := ""
                x, y
            end
        end
        @series begin
            seriestype := :path
            seriescolor := length(names) + j
            linewidth --> 3
            label := string(name)
            xs, ys
        end
    end
end

# Closed line around an internal boundary, as the vectors of the x and y coordinates
_outline(s::Rectangle) = ([s.x1, s.x2, s.x2, s.x1, s.x1], [s.y1, s.y1, s.y2, s.y2, s.y1])
function _outline(c::Circle2D)
    θ = range(0, 2π; length=61)
    return c.x .+ c.radius .* cos.(θ), c.y .+ c.radius .* sin.(θ)
end

# End points of a part of the outer boundary, as the vectors of their x and y coordinates
function _part_line(r::Rectangle, side::Symbol, lo, hi)
    p = _side_position(r, side)
    return side in (:left, :right) ? ([p, p], [lo, hi]) : ([lo, hi], [p, p])
end

@recipe function f(g::Grid{Geometry2D})
    eg = g.grid
    coord, cells = eg[Coordinates], eg[CellNodes]
    title --> "$(size(coord, 2)) nodes, $(size(cells, 2)) elements"
    xguide --> "x (m)"
    yguide --> "y (m)"
    aspect_ratio --> :equal
    grid --> false
    legend --> :outerright
    # Cells of each domain
    shapes = _domain_shapes(eg, length(g.domains))
    for (k, name) in enumerate(g.domains)
        xs, ys = shapes[k]
        isempty(xs) && continue
        @series begin
            seriestype := :shape
            seriescolor := k
            linewidth := 0
            label := string(name)
            xs, ys
        end
    end
    # Edges of the cells; on a tensor-product grid, the grid lines without the diagonals
    @series begin
        seriestype := :path
        seriescolor := :black
        linewidth --> 0.3
        label := ""
        _grid_edges(g)
    end
    # Boundary edges of each boundary
    bnodes, bregions = eg[BFaceNodes], eg[BFaceRegions]
    for (j, name) in enumerate(g.boundaries)
        xs, ys = Float64[], Float64[]
        for f in eachindex(bregions)
            bregions[f] == j || continue
            append!(xs, (coord[1, bnodes[1, f]], coord[1, bnodes[2, f]], NaN))
            append!(ys, (coord[2, bnodes[1, f]], coord[2, bnodes[2, f]], NaN))
        end
        @series begin
            seriestype := :path
            seriescolor := length(g.domains) + j
            linewidth --> 3
            label := string(name)
            xs, ys
        end
    end
end

# Edges of a two-dimensional grid as vectors of x and y coordinates separated by NaN. On a
# tensor-product grid without internal boundaries, only the grid lines are returned; otherwise,
# each edge of the triangles is returned once, without the diagonals of a tensor-product grid.
function _grid_edges(g::Grid{Geometry2D})
    eg = g.grid
    xs, ys = Float64[], Float64[]
    tensor_product = haskey(eg, XCoordinates)
    if tensor_product && isempty(g.geometry.internal)
        X, Y = eg[XCoordinates], eg[YCoordinates]
        for x in X
            append!(xs, (x, x, NaN))
            append!(ys, (Y[1], Y[end], NaN))
        end
        for y in Y
            append!(xs, (X[1], X[end], NaN))
            append!(ys, (y, y, NaN))
        end
        return xs, ys
    end
    coord, cells = eg[Coordinates], eg[CellNodes]
    edges = Set{Tuple{Int,Int}}()
    for c in axes(cells, 2), i in 1:3
        a, b = cells[i, c], cells[mod1(i + 1, 3), c]
        diagonal = coord[1, a] != coord[1, b] && coord[2, a] != coord[2, b]
        tensor_product && diagonal || push!(edges, minmax(a, b))
    end
    for (a, b) in edges
        append!(xs, (coord[1, a], coord[1, b], NaN))
        append!(ys, (coord[2, a], coord[2, b], NaN))
    end
    return xs, ys
end

# Polygons of the cells of each domain, as vectors of x and y coordinates separated by NaN,
# for the domains 1 to n. Adjacent polygons drawn separately leave thin seams in the plot.
# On a tensor-product grid, the rectangles whose two triangles belong to the same domain are
# therefore merged into blocks of rectangles of the same domain; only the triangles of the
# other rectangles are drawn separately.
function _domain_shapes(eg::ExtendableGrid, n)
    coord, cells, regions = eg[Coordinates], eg[CellNodes], eg[CellRegions]
    shapes = [(Float64[], Float64[]) for _ in 1:n]
    function add!(k, x, y)
        append!(shapes[k][1], x, NaN)
        append!(shapes[k][2], y, NaN)
        return nothing
    end
    triangle(c) = ([coord[1, cells[i, c]] for i in 1:3], [coord[2, cells[i, c]] for i in 1:3])
    if !haskey(eg, XCoordinates)
        for c in axes(cells, 2)
            add!(regions[c], triangle(c)...)
        end
        return shapes
    end
    X, Y = eg[XCoordinates], eg[YCoordinates]
    nx, ny = length(X) - 1, length(Y) - 1
    # Domain of each rectangle of the grid (0 if its two triangles belong to different domains)
    rectangle = fill(-1, nx, ny)
    position = Vector{Tuple{Int,Int}}(undef, size(cells, 2))
    for c in axes(cells, 2)
        x = sum(coord[1, cells[i, c]] for i in 1:3) / 3
        y = sum(coord[2, cells[i, c]] for i in 1:3) / 3
        i, j = clamp(searchsortedlast(X, x), 1, nx), clamp(searchsortedlast(Y, y), 1, ny)
        position[c] = (i, j)
        r = Int(regions[c])
        rectangle[i, j] = rectangle[i, j] == -1 || rectangle[i, j] == r ? r : 0
    end
    # Blocks: runs of rectangles of the same domain in each row, merged with identical runs of
    # the following rows
    open = Dict{Tuple{Int,Int,Int},Int}()       # (first column, last column, domain) => first row
    function close!(key, j1, j2)
        i1, i2, k = key
        add!(k, [X[i1], X[i2 + 1], X[i2 + 1], X[i1]], [Y[j1], Y[j1], Y[j2 + 1], Y[j2 + 1]])
        return nothing
    end
    for j in 1:ny
        runs = Dict{Tuple{Int,Int,Int},Int}()
        i = 1
        while i <= nx
            k = rectangle[i, j]
            last = i
            while last < nx && rectangle[last + 1, j] == k
                last += 1
            end
            k > 0 && (runs[(i, last, k)] = get(open, (i, last, k), j))
            i = last + 1
        end
        for (key, j1) in open
            haskey(runs, key) || close!(key, j1, j - 1)
        end
        open = runs
    end
    for (key, j1) in open
        close!(key, j1, ny)
    end
    for c in axes(cells, 2)
        rectangle[position[c]...] == 0 && add!(regions[c], triangle(c)...)
    end
    return shapes
end

# Field of a two-dimensional model, given by its values at the nodes or per element, as a
# colour map (series type `:heatmap` by default; `contour` and `contourf` use the same data).
# The values are evaluated on a regular raster of `resolution` points along x and y; points
# outside the grid, such as those inside internal boundaries, are left blank.
@recipe function f(model::Model2D, values::AbstractVector{<:Real})
    # The keyword `resolution` is removed from the attributes, which are passed to Plots.jl
    resolution = pop!(plotattributes, :resolution, (400, 400))
    g = model.grid.grid
    coord = g[Coordinates]
    nodes, elements = size(coord, 2), size(g[CellNodes], 2)
    length(values) in (nodes, elements) || throw(
        ArgumentError("One value per node ($nodes) or per element ($elements) is required, got $(length(values))")
    )
    x = collect(range(extrema(view(coord, 1, :))...; length=resolution[1]))
    y = collect(range(extrema(view(coord, 2, :))...; length=resolution[2]))
    # Raster points row by row (x varies fastest); the matrix has one row per y. Values per
    # node are interpolated linearly, values per element are constant within each element.
    points = [(xi, yj) for yj in y for xi in x]
    z = _interpolate(Returns(NaN), model.grid, values, points; perelement=length(values) != nodes)
    seriestype --> :heatmap
    xguide --> "x (m)"
    yguide --> "y (m)"
    xlims --> extrema(x)
    ylims --> extrema(y)
    aspect_ratio --> :equal
    grid --> false
    x, y, permutedims(reshape(z, length(x), length(y)))
end
