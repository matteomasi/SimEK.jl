using Test
using SimEK
using SimEK: RecipesBase

# Sand column of 10 cm with layers of clay and silt. The silt layer overlaps the first clay
# layer, and the clay is given by two intervals.
function layered_geometry()
    geometry = Geometry1D()
    add_domain!(geometry, :sand, Interval1D(0.0, 0.1))
    add_domain!(geometry, :clay, Interval1D(0.04, 0.06))
    add_domain!(geometry, :silt, Interval1D(0.05, 0.07))
    add_domain!(geometry, :clay, Interval1D(0.08, 0.09))
    return geometry
end

# Name of the domain that contains the point x, following the precedence of the domains
function expected_domain(geometry, x)
    name = :none
    for (n, shape) in geometry.domains
        shape.x1 < x < shape.x2 && (name = n)
    end
    return name
end

# Each cell belongs to the last domain that contains its centre
function regions_consistent(grid, geometry)
    x = coordinates(grid)
    regions = grid.grid[SimEK.CellRegions]
    return all(grid.domains[regions[i]] == expected_domain(geometry, (x[i] + x[i + 1]) / 2) for i in eachindex(regions))
end

@testset "One-dimensional geometry" begin
    geometry = layered_geometry()
    @test domain_names(geometry) == [:sand, :clay, :silt]
    @test boundary_names(geometry) == [:left, :right]
    @test boundary_names(Geometry1D()) == Symbol[]
    @test Geometry1D(; area=1.0e-4).area == 1.0e-4
    # Unnamed domains are numbered in the order of definition of the shapes
    unnamed = Geometry1D()
    add_domain!(unnamed, Interval1D(0.0, 1.0))
    add_domain!(unnamed, :lens, Interval1D(0.2, 0.3))
    add_domain!(unnamed, Interval1D(0.5, 0.6))
    @test domain_names(unnamed) == [:domain_1, :lens, :domain_3]
    # A default name that is already used is rejected
    taken = Geometry1D()
    add_domain!(taken, :domain_2, Interval1D(0.0, 1.0))
    @test_throws ArgumentError add_domain!(taken, Interval1D(0.2, 0.3))
    # Invalid shapes and domains
    @test_throws ArgumentError Interval1D(0.1, 0.1)
    @test_throws ArgumentError Interval1D(0.0, Inf)
    @test_throws ArgumentError Geometry1D(; area=0.0)
    @test_throws ArgumentError add_domain!(layered_geometry(), :outside, Interval1D(0.09, 0.11))
    text = sprint(show, MIME("text/plain"), geometry)
    @test occursin(":silt", text) && occursin(":right", text)
end

@testset "One-dimensional grids" begin
    geometry = layered_geometry()
    ends = [0.0, 0.04, 0.05, 0.06, 0.07, 0.08, 0.09, 0.1]

    # Uniform cell size: the ends of the domains are nodes, the cells of each interval have
    # equal sizes not larger than h, and each cell lies in the domain that contains it
    h = 3.0e-3
    grid = mesh(geometry; h)
    x = coordinates(grid)
    @test x[1] == 0.0 && x[end] == 0.1
    @test all(e -> any(==(e), x), ends)
    @test all(diff(x) .<= h * (1 + 1.0e-12))
    for (a, b) in zip(ends[1:(end - 1)], ends[2:end])
        cells = diff(x[(x .>= a) .& (x .<= b)])
        @test all(cells .≈ cells[1])
    end
    @test regions_consistent(grid, geometry)
    @test domain_names(grid) == [:sand, :clay, :silt]
    @test boundary_names(grid) == [:left, :right]
    @test grid.grid[SimEK.NumCellRegions] == 3

    # Refined grid: the smallest cells lie at the ends of each interval, and the cells grow
    # by at most the growth factor toward the centre of the interval
    h_min, h_max, growth = 1.0e-4, 1.0e-3, 1.2
    grid = mesh(geometry; h_min, h_max, growth)
    x = coordinates(grid)
    @test all(e -> any(==(e), x), ends)
    @test regions_consistent(grid, geometry)
    for (a, b) in zip(ends[1:(end - 1)], ends[2:end])
        cells = diff(x[(x .>= a) .& (x .<= b)])
        @test cells[1] ≈ h_min && cells[end] ≈ h_min
        @test cells ≈ reverse(cells)
        half = cells[1:(end ÷ 2 - 1)]   # the adjusted central cells excepted
        @test all(half[2:end] ./ half[1:(end - 1)] .<= growth * (1 + 1.0e-12))
        @test maximum(cells) <= 1.5 * h_max
    end
    # An interval not longer than 2 h_min is divided into cells not larger than h_min
    short = Geometry1D()
    add_domain!(short, Interval1D(0.0, 1.0))
    add_domain!(short, :thin, Interval1D(0.5, 0.515))
    x = coordinates(mesh(short; h_min=0.01, h_max=0.1))
    inner = diff(x[(x .>= 0.5) .& (x .<= 0.515)])
    @test length(inner) == 2 && all(inner .≈ 0.0075)

    # Given nodes: ends within round-off are snapped to the exact values
    nodes = collect(range(0.0, 0.1; length=101))
    grid = mesh(geometry; nodes)
    @test all(e -> any(==(e), coordinates(grid)), ends)
    @test regions_consistent(grid, geometry)
    @test_throws ArgumentError mesh(geometry; nodes=range(0.0, 0.1; length=8))   # 0.04 is not a node
    @test_throws ArgumentError mesh(geometry; nodes=range(0.0, 0.2; length=201))
    @test_throws ArgumentError mesh(geometry; nodes=reverse(nodes))

    # Keywords
    @test_throws ArgumentError mesh(geometry)
    @test_throws ArgumentError mesh(geometry; h=1.0e-3, h_min=1.0e-4)
    @test_throws ArgumentError mesh(geometry; h=1.0e-3, h_max=1.0e-2)
    @test_throws ArgumentError mesh(geometry; h_min=1.0e-3, h_max=1.0e-4)
    @test_throws ArgumentError mesh(geometry; h=0.0)
    @test_throws ArgumentError mesh(Geometry1D(); h=1.0e-3)

    # Equal minimum and maximum cell sizes give a uniform grid
    uniform = Geometry1D()
    add_domain!(uniform, Interval1D(0.0, 1.0))
    @test coordinates(mesh(uniform; h_min=0.1)) ≈ 0:0.1:1

    # A node on an interface takes the domain defined last among those whose intervals
    # contain it; the other nodes take the domain of their cells
    domains = SimEK._node_domains(grid)
    at(x0) = grid.domains[domains[argmin(abs.(coordinates(grid) .- x0))]]
    @test [at(e) for e in ends] == [:sand, :clay, :silt, :silt, :silt, :clay, :clay, :sand]
    @test all(
        grid.domains[domains[k]] == expected_domain(geometry, x) for
        (k, x) in enumerate(coordinates(grid)) if !(x in ends)
    )

    # The grid keeps a copy of the geometry
    add_domain!(geometry, :gravel, Interval1D(0.0, 0.01))
    @test domain_names(grid) == [:sand, :clay, :silt]
    @test length(grid.geometry.domains) == 4
end

@testset "Plot recipes of one-dimensional geometries and grids" begin
    geometry = layered_geometry()
    grid = mesh(geometry; h=1.0e-3)
    labels(object) = [s.plotattributes[:label] for s in RecipesBase.apply_recipe(Dict{Symbol,Any}(), object)]
    # One series per shape (labelled at the first shape of each domain) and per boundary
    @test labels(geometry) == ["sand", "clay", "silt", "", "left", "right"]
    # One series for the nodes (drawn first, behind the domains), one per domain, and one per
    # boundary
    @test labels(grid) == ["", "sand", "clay", "silt", "left", "right"]
    text = sprint(show, MIME("text/plain"), grid)
    @test occursin("101 nodes", text) && occursin(":silt", text)
end

# Vertical section of 1 m × 0.12 m with two lenses of coarse sand, a zone of silt that
# overlaps the lower lens, and a tracer inlet on a part of the left boundary
function section_geometry()
    geometry = Geometry2D(; thickness=0.01)
    add_domain!(geometry, :fine, Rectangle(; width=1.0, height=0.12))
    add_domain!(geometry, :coarse, Rectangle(; width=0.2, height=0.01, position=(0.8, 0.04), base=:center))
    add_domain!(geometry, :silt, Rectangle(; width=0.1, height=0.03, position=(0.85, 0.03)))
    add_domain!(geometry, :coarse, Rectangle(; width=0.2, height=0.01, position=(0.8, 0.08), base=:center))
    add_boundary!(geometry, :source, Segment((0.0, 0.0525), (0.0, 0.0625)))
    return geometry
end

# Name of the domain that contains the point (x, y), following the precedence of the domains
function expected_domain(geometry::Geometry2D, x, y)
    name = :none
    for (n, s) in geometry.domains
        s.x1 < x < s.x2 && s.y1 < y < s.y2 && (name = n)
    end
    return name
end

# Area of each domain of a two-dimensional grid, from the areas of its triangles
function domain_areas(grid)
    coord, cells = grid.grid[SimEK.Coordinates], grid.grid[SimEK.CellNodes]
    areas = zeros(length(grid.domains))
    for c in axes(cells, 2)
        (x1, y1), (x2, y2), (x3, y3) = (coord[:, cells[i, c]] for i in 1:3)
        areas[grid.grid[SimEK.CellRegions][c]] += abs((x2 - x1) * (y3 - y1) - (x3 - x1) * (y2 - y1)) / 2
    end
    return areas
end

# Whether each triangle of a grid of the section belongs to the last defined domain that
# contains its centroid
function domains_consistent(grid, geometry)
    coord, cells, regions = grid.grid[SimEK.Coordinates], grid.grid[SimEK.CellNodes], grid.grid[SimEK.CellRegions]
    return all(axes(cells, 2)) do c
        x, y = sum(coord[:, cells[i, c]] for i in 1:3) ./ 3
        return grid.domains[regions[c]] == expected_domain(geometry, x, y)
    end
end

# Lengths of the boundaries of a grid of the section, and whether each boundary edge lies on
# its part of the boundary
function section_boundaries(grid)
    coord, bnodes, bregions = grid.grid[SimEK.Coordinates], grid.grid[SimEK.BFaceNodes], grid.grid[SimEK.BFaceRegions]
    lengths = zeros(length(grid.boundaries))
    on_parts = true
    at(a, b) = abs(a - b) < 1.0e-12
    for f in eachindex(bregions)
        (xa, ya), (xb, yb) = coord[:, bnodes[1, f]], coord[:, bnodes[2, f]]
        lengths[bregions[f]] += hypot(xb - xa, yb - ya)
        name = grid.boundaries[bregions[f]]
        on_parts &= if name === :source
            at(xa, 0) && at(xb, 0) && 0.0525 <= min(ya, yb) && max(ya, yb) <= 0.0625
        elseif name === :left
            at(xa, 0) && at(xb, 0) && !(0.0525 < (ya + yb) / 2 < 0.0625)
        elseif name === :right
            at(xa, 1) && at(xb, 1)
        else
            y = name === :bottom ? 0.0 : 0.12
            at(ya, y) && at(yb, y)
        end
    end
    return lengths, on_parts
end

# Areas of the domains of the section: two lenses of coarse sand, of which the silt replaces
# a part, the silt, and the fine sand
const SECTION_AREAS = let coarse = 2 * 0.2 * 0.01 - 0.05 * 0.01, silt = 0.1 * 0.03
    [0.12 - coarse - silt, coarse, silt]
end

# Total area of polygons given as vectors of x and y coordinates separated by NaN
function polygon_area(xs, ys)
    area, start = 0.0, 1
    for k in eachindex(xs)
        (isnan(xs[k]) || k == lastindex(xs)) || continue
        stop = isnan(xs[k]) ? k - 1 : k
        x, y = xs[start:stop], ys[start:stop]
        area += abs(sum(x[i] * y[mod1(i + 1, length(x))] - x[mod1(i + 1, length(x))] * y[i] for i in eachindex(x))) / 2
        start = k + 1
    end
    return area
end

@testset "Two-dimensional geometry" begin
    lens = Rectangle(; width=0.2, height=0.01, position=(0.8, 0.04), base=:center)
    @test (lens.x1, lens.x2, lens.y1, lens.y2) == (0.8 - 0.1, 0.8 + 0.1, 0.04 - 0.005, 0.04 + 0.005)
    corner = Rectangle(; width=1.0, height=2.0)
    @test (corner.x1, corner.x2, corner.y1, corner.y2) == (0.0, 1.0, 0.0, 2.0)
    @test_throws ArgumentError Rectangle(; width=0.0, height=1.0)
    @test_throws ArgumentError Rectangle(; width=1.0, height=-1.0)
    @test_throws ArgumentError Rectangle(; width=1.0, height=1.0, base=:middle)
    @test_throws ArgumentError Rectangle(; width=1.0, height=1.0, position=(1.0,))
    @test_throws ArgumentError Rectangle(; width=1.0, height=1.0, position=(NaN, 0.0))
    @test_throws ArgumentError Segment((0.0, 0.0), (0.0, 0.0))
    @test_throws ArgumentError Segment((0.0, 0.0, 0.0), (1.0, 1.0))

    geometry = section_geometry()
    @test domain_names(geometry) == [:fine, :coarse, :silt]
    @test boundary_names(geometry) == [:left, :right, :bottom, :top, :source]
    @test boundary_names(Geometry2D()) == Symbol[]
    @test Geometry2D().thickness == 1.0
    @test_throws ArgumentError Geometry2D(; thickness=0.0)
    unnamed = Geometry2D()
    add_domain!(unnamed, Rectangle(; width=1.0, height=1.0))
    add_domain!(unnamed, Rectangle(; width=0.5, height=0.5))
    @test domain_names(unnamed) == [:domain_1, :domain_2]
    # Domains outside the first one
    @test_throws ArgumentError add_domain!(unnamed, Rectangle(; width=0.5, height=0.5, position=(0.6, 0.0)))

    # Named parts of the boundary
    closed = Geometry2D()
    segment = Segment((1.0, 0.0), (1.0, 0.12))
    @test_throws ArgumentError add_boundary!(closed, :outlet, segment)    # no domain yet
    add_domain!(closed, Rectangle(; width=1.0, height=0.12))
    @test_throws ArgumentError add_boundary!(closed, :left, Segment((0.0, 0.0), (0.0, 0.05)))
    @test_throws ArgumentError add_boundary!(closed, :inner, Segment((0.5, 0.0), (0.5, 0.05)))
    @test_throws ArgumentError add_boundary!(closed, :diagonal, Segment((0.0, 0.0), (1.0, 0.12)))
    @test_throws ArgumentError add_boundary!(closed, :beyond, Segment((1.0, 0.1), (1.0, 0.2)))
    # A side covered entirely by named parts is no longer a boundary
    add_boundary!(closed, :outlet, segment)
    @test boundary_names(closed) == [:left, :bottom, :top, :outlet]
    @test_throws ArgumentError add_boundary!(closed, :port, Segment((1.0, 0.05), (1.0, 0.06)))   # overlap
    # Parts with the same name on different sides form one boundary
    add_boundary!(closed, :walls, Segment((0.0, 0.0), (1.0, 0.0)))
    add_boundary!(closed, :walls, Segment((1.0, 0.12), (0.0, 0.12)))
    @test boundary_names(closed) == [:left, :outlet, :walls]

    text = sprint(show, MIME("text/plain"), geometry)
    @test occursin(":silt", text) && occursin(":source  x = 0.0, y = 0.0525 to 0.0625", text)
    @test occursin("x = 0.7 to 0.9", text)   # corners computed from the centre, without round-off
end

@testset "Two-dimensional grids" begin
    geometry = section_geometry()
    Δx, Δy = 0.01, 2.5e-3
    grid = mesh(geometry; h=(Δx, Δy))
    X, Y = grid.grid[SimEK.XCoordinates], grid.grid[SimEK.YCoordinates]
    # The sides of the domains and the ends of the source are grid lines, with a spacing not
    # larger than Δx and Δy between them
    for x in (0.0, 0.7, 0.85, 0.9, 0.95, 1.0)
        @test minimum(abs.(X .- x)) < 1.0e-12
    end
    for y in (0.0, 0.03, 0.035, 0.045, 0.0525, 0.06, 0.0625, 0.075, 0.085, 0.12)
        @test minimum(abs.(Y .- y)) < 1.0e-12
    end
    @test maximum(diff(X)) <= Δx * (1 + 1.0e-9) && maximum(diff(Y)) <= Δy * (1 + 1.0e-9)
    @test size(coordinates(grid)) == (2, length(X) * length(Y))

    # Each triangle belongs to the last defined domain that contains its centroid, and the
    # areas of the domains are those of the geometry
    @test domains_consistent(grid, geometry)
    @test domain_areas(grid) ≈ SECTION_AREAS rtol = 1.0e-9

    # Boundary edges: each lies on its part of the boundary, whose length is retained
    @test grid.boundaries == [:left, :right, :bottom, :top, :source]
    lengths, on_parts = section_boundaries(grid)
    @test on_parts
    @test lengths ≈ [0.11, 0.12, 1.0, 1.0, 0.01] rtol = 1.0e-9
    # The tensor-product grid is a boundary-conforming Delaunay grid (no warning)
    @test_logs SimEK._check_delaunay(grid.grid)

    # A single spacing applies to both directions
    square = Geometry2D()
    add_domain!(square, Rectangle(; width=1.0, height=0.5))
    uniform = mesh(square; h=0.1)
    @test uniform.grid[SimEK.XCoordinates] ≈ 0:0.1:1.0
    @test uniform.grid[SimEK.YCoordinates] ≈ 0:0.1:0.5
    @test domain_names(uniform) == [:domain_1]

    @test_throws ArgumentError mesh(Geometry2D(); h=0.1)
    @test_throws ArgumentError mesh(square)
    @test_throws ArgumentError mesh(square; h=0.1, h_max=0.1)
    @test_throws ArgumentError mesh(square; h=(0.0, 0.1))
    @test_throws ArgumentError mesh(square; h=-1.0)

    # The grid keeps a copy of the geometry
    add_domain!(geometry, :gravel, Rectangle(; width=0.1, height=0.1))
    @test domain_names(grid) == [:fine, :coarse, :silt]

    text = sprint(show, MIME("text/plain"), grid)
    @test occursin("elements (tensor-product mesh)", text)
    @test occursin("Grid lines: 101 × ", text) && occursin(":source  4 edges, length 0.01 m", text)
end

@testset "Grids generated outside SimEK" begin
    EG = SimEK.ExtendableGrids
    g = EG.simplexgrid(0:0.25:1.0, 0:0.25:0.5)
    EG.cellmask!(g, [0.5, 0.0], [1.0, 0.5], 2)
    grid = Grid(g; domains=(east=2, west=1), boundaries=(walls=[1, 3], outlet=2, inlet=4), thickness=0.1)
    @test domain_names(grid) == [:east, :west]
    @test boundary_names(grid) == [:walls, :outlet, :inlet]
    @test grid.geometry.thickness == 0.1
    # The regions are numbered in the order of the names
    @test grid.grid[SimEK.CellRegions] == [r == 2 ? 1 : 2 for r in g[EG.CellRegions]]
    @test grid.grid[SimEK.BFaceRegions] == [(1, 2, 1, 3)[r] for r in g[EG.BFaceRegions]]
    @test domain_areas(grid) ≈ [0.25, 0.25]
    @test coordinates(grid) == g[EG.Coordinates]

    @test_throws ArgumentError Grid(g; domains=(west=1,), boundaries=(walls=[1, 3], outlet=2, inlet=4))
    @test_throws ArgumentError Grid(g; domains=(west=1, east=[2, 5]), boundaries=(walls=[1, 3], outlet=2, inlet=4))
    @test_throws ArgumentError Grid(g; domains=(west=1, east=[1, 2]), boundaries=(walls=[1, 3], outlet=2, inlet=4))
    @test_throws ArgumentError Grid(g; domains=(west=1, east="2"), boundaries=(walls=[1, 3], outlet=2, inlet=4))
    @test_throws ArgumentError Grid(g; domains=(west=1, east=2), boundaries=(walls=[1, 3], outlet=2))
    @test_throws ArgumentError Grid(EG.simplexgrid(0:0.5:1.0); domains=(a=1,), boundaries=(left=1, right=2))

    # Two triangles whose angles opposite to the common edge are obtuse: the edge has a
    # negative coefficient, and a warning is given
    coord = [0.0 1.0 0.5 0.5; 0.0 0.0 0.1 -0.1]
    rhombus = EG.simplexgrid(coord, Int32[1 1; 2 4; 3 2], Int32[1, 1], Int32[1 3 2 4; 3 2 4 1], Int32[1, 1, 1, 1])
    @test_logs (:warn, r"1 edge with negative coefficients") Grid(rhombus; domains=(a=1,), boundaries=(wall=1,))
end

@testset "Plot recipes of two-dimensional geometries and grids" begin
    geometry = section_geometry()
    grid = mesh(geometry; h=(0.01, 2.5e-3))
    series(object) = RecipesBase.apply_recipe(Dict{Symbol,Any}(), object)
    labels(object) = [s.plotattributes[:label] for s in series(object)]
    # One series per shape (labelled at the first shape of each domain) and per boundary
    @test labels(geometry) == ["fine", "coarse", "silt", "", "left", "right", "bottom", "top", "source"]
    # One series per domain, one for the grid edges, and one per boundary
    @test labels(grid) == ["fine", "coarse", "silt", "", "left", "right", "bottom", "top", "source"]
    # On the tensor-product grid, the cells are drawn as merged rectangles that cover each
    # domain exactly, and the grid edges without the diagonals of the rectangles
    shapes = [polygon_area(s.args...) for s in series(grid)[1:3]]
    @test shapes ≈ domain_areas(grid) rtol = 1.0e-9
    nx, ny = length(grid.grid[SimEK.XCoordinates]), length(grid.grid[SimEK.YCoordinates])
    @test count(isnan, series(grid)[4].args[1]) == nx + ny
    @test length(series(grid)[1].args[1]) < 0.01 * count(==(1), grid.grid[SimEK.CellRegions])
    # Where the two triangles of a rectangle belong to different domains, the triangles are
    # drawn separately
    EG = SimEK.ExtendableGrids
    g = EG.simplexgrid(0:0.25:1.0, 0:0.25:0.5)
    g[EG.CellRegions] .= Int32[isodd(c) ? 1 : 2 for c in 1:EG.num_cells(g)]
    checkered = Grid(g; domains=(a=1, b=2), boundaries=(bottom=1, right=2, top=3, left=4))
    @test [polygon_area(s.args...) for s in series(checkered)[1:2]] ≈ domain_areas(checkered)
    text = sprint(show, MIME("text/plain"), checkered)
    @test occursin("16 elements (imported mesh)", text) && occursin(":a  8 elements", text)
end

@testset "Triangular grids" begin
    geometry = section_geometry()
    h_max = 0.01
    # The grid is a conforming Delaunay triangulation: no warning is given
    grid = @test_logs mesh(geometry; h_max)
    # The domains are represented exactly: no triangle crosses the side of a domain
    @test domains_consistent(grid, geometry)
    @test domain_areas(grid) ≈ SECTION_AREAS rtol = 1.0e-9
    @test grid.boundaries == [:left, :right, :bottom, :top, :source]
    lengths, on_parts = section_boundaries(grid)
    @test on_parts
    @test lengths ≈ [0.11, 0.12, 1.0, 1.0, 0.01] rtol = 1.0e-9
    # Edges not longer than h_max, angles not smaller than 20°
    coord, cells = grid.grid[SimEK.Coordinates], grid.grid[SimEK.CellNodes]
    edges, angles = Float64[], Float64[]
    for c in axes(cells, 2), i in 1:3
        p, q, r = (coord[:, cells[mod1(i + k, 3), c]] for k in 0:2)
        push!(edges, hypot((q - p)...))
        push!(angles, acosd(clamp(sum((q - p) .* (r - p)) / (hypot((q - p)...) * hypot((r - p)...)), -1, 1)))
    end
    @test maximum(edges) <= h_max * (1 + 1.0e-6)
    @test minimum(angles) >= 20 - 1.0e-6
    # A finer grid has shorter edges
    fine = mesh(geometry; h_max=h_max / 2)
    @test size(fine.grid[SimEK.CellNodes], 2) > 3 * size(cells, 2)

    @test_throws ArgumentError mesh(geometry; h_max=0.0)
    @test_throws ArgumentError mesh(geometry; h_max=Inf)
    text = sprint(show, MIME("text/plain"), grid)
    @test occursin("elements (Delaunay triangular mesh)", text)
    @test occursin("Edge length:", text) && !occursin("Grid lines", text)

    # Plot recipe: the domains are drawn as triangles that cover each domain
    series = RecipesBase.apply_recipe(Dict{Symbol,Any}(), grid)
    @test [polygon_area(s.args...) for s in series[1:3]] ≈ SECTION_AREAS rtol = 1.0e-9
end

# Square of 1 m with a layer of clay and two internal boundaries: a circle, whose centre lies on
# the lower side of the layer, and two rectangles with the same name
function electrode_geometry(; circle=true)
    geometry = Geometry2D()
    add_domain!(geometry, :sand, Rectangle(; width=1.0, height=1.0))
    add_domain!(geometry, :clay, Rectangle(; width=1.0, height=0.3, position=(0.0, 0.4)))
    circle && add_boundary!(geometry, :anode, Circle2D(; radius=0.05, position=(0.3, 0.4)))
    add_boundary!(geometry, :cathode, Rectangle(; width=0.02, height=0.2, position=(0.7, 0.1)))
    add_boundary!(geometry, :cathode, Rectangle(; width=0.02, height=0.2, position=(0.7, 0.75)))
    return geometry
end

# Length of each boundary of a grid
boundary_lengths(grid) = vec(sum(SimEK._boundary_lengths(grid.grid, length(grid.boundaries)); dims=2))

@testset "Internal boundaries" begin
    circle(x, y, radius) = Circle2D(; radius, position=(x, y))
    @test_throws ArgumentError circle(0.0, 0.0, 0.0)
    @test_throws ArgumentError circle(0.0, Inf, 1.0)
    geometry = electrode_geometry()
    @test boundary_names(geometry) == [:left, :right, :bottom, :top, :anode, :cathode]
    text = sprint(show, MIME("text/plain"), geometry)
    @test occursin("radius 0.05", text) && occursin("x = 0.7 to 0.72", text)
    # The shapes lie inside the first domain, and they do not touch the outer boundary or each other
    @test_throws "add" add_boundary!(Geometry2D(), :well, circle(0.5, 0.5, 0.1))
    @test_throws "side of the outer boundary" add_boundary!(geometry, :left, circle(0.5, 0.5, 0.01))
    @test_throws "does not lie inside" add_boundary!(geometry, :well, circle(0.05, 0.5, 0.05))
    @test_throws "does not lie inside" add_boundary!(geometry, :well, Rectangle(; width=0.1, height=0.1))
    @test_throws "touches or overlaps" add_boundary!(geometry, :well, circle(0.4, 0.4, 0.05))
    @test_throws "touches or overlaps" add_boundary!(geometry, :well, circle(0.67, 0.2, 0.04))
    @test_throws "touches or overlaps" add_boundary!(
        geometry, :well, Rectangle(; width=0.1, height=0.1, position=(0.72, 0.3))
    )
    @test length(geometry.internal) == 3

    # Triangular grids, uniform and refined toward the internal boundaries: the interior of the
    # shapes is excluded, and the circle is represented by a polygon of at least 24 sides, whose
    # area and perimeter are smaller than those of the circle by less than 1.2 % and 0.3 %
    h_min, h_max, growth = 0.005, 0.05, 1.2
    uniform = @test_logs mesh(geometry; h_max)
    refined = @test_logs mesh(geometry; h_min, h_max, growth)
    for grid in (uniform, refined)
        sand, clay = domain_areas(grid)
        half_circle = π * 0.05^2 / 2
        @test 0.988half_circle < 0.7 - 2 * 0.02 * 0.2 - sand < half_circle
        @test 0.988half_circle < 0.3 - clay < half_circle
        lengths = boundary_lengths(grid)
        @test lengths[[1, 2, 3, 4, 6]] ≈ [1.0, 1.0, 1.0, 1.0, 0.88]
        @test 0.997 < lengths[5] / (2π * 0.05) < 1
        @test all(((x, y),) -> hypot(x - 0.3, y - 0.4) > 0.049, eachcol(coordinates(grid)))
    end
    # A circle tangent to the side of a domain, and a corner of a domain on the circle
    for (width, x, y) in ((1.0, 0.3, 0.35), (1.0, 0.3, 0.45), (0.5, 0.55, 0.4), (0.5, 0.53, 0.44))
        g = Geometry2D()
        add_domain!(g, Rectangle(; width=1.0, height=1.0))
        add_domain!(g, Rectangle(; width, height=0.3, position=(0.0, 0.4)))
        add_boundary!(g, :well, circle(x, y, 0.05))
        @test 0.988 < (1 - sum(domain_areas(mesh(g; h_max)))) / (π * 0.05^2) < 1
    end
    # Length of the longest edge of each triangle, as a function of the distance from the shapes
    coord, cells = refined.grid[SimEK.Coordinates], refined.grid[SimEK.CellNodes]
    @test all(axes(cells, 2)) do c
        p = [coord[:, k] for k in cells[:, c]]
        d = minimum(s -> SimEK._distance_to(last(s), (sum(p) ./ 3)...), geometry.internal)
        return maximum(hypot((p[i] - p[mod1(i + 1, 3)])...) for i in 1:3) <=
               min(h_max, h_min + (growth - 1) * d) * (1 + 1.0e-6)
    end
    bnodes, bregions = refined.grid[SimEK.BFaceNodes], refined.grid[SimEK.BFaceRegions]
    electrode_edges = [hypot((coord[:, bnodes[1, f]] - coord[:, bnodes[2, f]])...) for f in findall(>(4), bregions)]
    @test maximum(electrode_edges) <= h_min * (1 + 1.0e-6)

    # Tensor-product grid: rectangular internal boundaries only
    @test_throws "triangular grid" mesh(geometry; h=0.05)
    @test_throws ArgumentError mesh(geometry; h_max, growth)
    @test_throws ArgumentError mesh(geometry; h_max, h_min=0.1)
    @test_throws "internal boundaries" mesh(section_geometry(); h_max, h_min)
    geometry = electrode_geometry(; circle=false)
    grid = @test_logs mesh(geometry; h=0.05)
    @test domain_areas(grid) ≈ [0.7 - 2 * 0.02 * 0.2, 0.3]
    @test boundary_names(grid) == [:left, :right, :bottom, :top, :cathode]
    @test boundary_lengths(grid) ≈ [1.0, 1.0, 1.0, 1.0, 0.88]
    @test occursin("tensor-product mesh", sprint(show, MIME("text/plain"), grid))

    # Plot recipes: the domains cover the area outside the internal boundaries, which have one
    # labelled series each
    for (object, areas) in ((grid, domain_areas(grid)), (uniform, domain_areas(uniform)))
        series = RecipesBase.apply_recipe(Dict{Symbol,Any}(), object)
        @test [polygon_area(s.args...) for s in series[1:2]] ≈ areas
        @test series[end].plotattributes[:label] == "cathode"
    end
    labels = [s.plotattributes[:label] for s in RecipesBase.apply_recipe(Dict{Symbol,Any}(), electrode_geometry())]
    @test count(==("anode"), labels) == 1 && count(==("cathode"), labels) == 1
end
