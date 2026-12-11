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
