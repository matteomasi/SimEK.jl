using Test
using SimEK

const NACL_2D = [Species("Na+", 1, 1.33e-9), Species("Cl-", -1, 2.03e-9)]
nacl_2d(c) = Dict("Na+" => c, "Cl-" => c)
conductive(K) = PorousMedium(; porosity=0.4, tortuosity=0.5, hydraulic_conductivity=K)

# Rectangle of 1 m × 0.5 m, whose right half (:b) is a second domain: layers in series along x
function series_geometry()
    geometry = Geometry2D(; thickness=0.01)
    add_domain!(geometry, :a, Rectangle(; width=1.0, height=0.5))
    add_domain!(geometry, :b, Rectangle(; width=0.5, height=0.5, position=(0.5, 0.0)))
    return geometry
end

# Rectangle of 1 m × 0.5 m, whose upper part (:b, from y = 0.2 m) is a second domain: layers in
# parallel along x
function parallel_geometry()
    geometry = Geometry2D()
    add_domain!(geometry, :a, Rectangle(; width=1.0, height=0.5))
    add_domain!(geometry, :b, Rectangle(; width=1.0, height=0.3, position=(0.0, 0.2)))
    return geometry
end

# Vertical section of 1 m × 0.12 m with two lenses of coarse sand, a zone of silt that
# overlaps the lower lens, and an inlet on a part of the left boundary
function lens_geometry()
    geometry = Geometry2D(; thickness=0.01)
    add_domain!(geometry, :fine, Rectangle(; width=1.0, height=0.12))
    add_domain!(geometry, :coarse, Rectangle(; width=0.2, height=0.01, position=(0.8, 0.04), base=:center))
    add_domain!(geometry, :silt, Rectangle(; width=0.1, height=0.03, position=(0.85, 0.03)))
    add_domain!(geometry, :coarse, Rectangle(; width=0.2, height=0.01, position=(0.8, 0.08), base=:center))
    add_boundary!(geometry, :source, Segment((0.0, 0.0525), (0.0, 0.0625)))
    return geometry
end

# Water flow per unit thickness out of the model through each boundary (m² s⁻¹)
boundary_flows(model) = vec(sum(model.flow.boundary_flux .* model.flow.boundary_length; dims=2))

# Normal water flux at the nodes of boundary r (m s⁻¹, positive outward)
boundary_fluxes(model, r) = model.flow.boundary_flux[r, model.flow.boundary_length[r, :] .> 0]

@testset "Model2D: water flow" begin
    # Layers in series: uniform flux q = Δh / (L_a/K_a + L_b/K_b) and a head that is linear in
    # each layer; the discrete solution is exact on both kinds of grids
    K_a, K_b, Δh = 1.0e-3, 4.0e-3, 1.0
    q = Δh / (0.5 / K_a + 0.5 / K_b)
    for grid in (mesh(series_geometry(); h=0.05), mesh(series_geometry(); h_max=0.05))
        model = Model2D(
            grid;
            species=NACL_2D,
            initial=nacl_2d(1.0),
            medium=(a=conductive(K_a), b=conductive(K_b)),
            boundaries=(left=Inflow(nacl_2d(1.0); head=Δh), right=Outflow()),
        )
        @test model.flow === nothing
        @test_throws ArgumentError head(model)
        @test_throws ArgumentError darcy_flow(model)
        @test occursin("Water flow: not solved", sprint(show, MIME("text/plain"), model))
        @test solve_flow!(model) === model
        x = coordinates(model)[1, :]
        @test head(model) ≈ [xi <= 0.5 ? Δh - q * xi / K_a : q * (1 - xi) / K_b for xi in x] atol = 1.0e-12
        qD = darcy_flow(model)
        @test size(qD) == (2, size(grid.grid[SimEK.CellNodes], 2))
        @test all(isapprox.(qD[1, :], q; rtol=1.0e-10)) && maximum(abs, qD[2, :]) < 1.0e-10 * q
        # Normal flux at every node of the inflow and outflow boundaries
        @test all(isapprox.(boundary_fluxes(model, 1), -q; rtol=1.0e-10))
        @test all(isapprox.(boundary_fluxes(model, 2), q; rtol=1.0e-10))
        @test boundary_flows(model) ≈ [-0.5q, 0.5q, 0.0, 0.0] atol = 1.0e-12 * q
        text = sprint(show, MIME("text/plain"), model)
        kind = haskey(grid.grid, SimEK.XCoordinates) ? "tensor-product mesh" : "Delaunay triangular mesh"
        @test startswith(text, "Model2D: $(size(x, 1)) nodes, $(size(qD, 2)) elements ($kind")
        @test occursin(":left    inflow, head 1.0 m; water flow 8e-06 m³/s in", text)
        @test occursin(":right   outflow, head 0.0 m; water flow 8e-06 m³/s out", text)
    end

    # Layers in parallel: q = K Δh / L in each layer, and the total flow is the sum
    grid = mesh(parallel_geometry(); h_max=0.05)
    model = Model2D(
        grid;
        species=NACL_2D,
        initial=nacl_2d(1.0),
        medium=(a=conductive(K_a), b=conductive(K_b)),
        boundaries=(left=Reservoir(nacl_2d(1.0); potential=0.0, head=Δh), right=Outflow()),
    )
    solve_flow!(model)
    regions = grid.grid[SimEK.CellRegions]
    qD = darcy_flow(model)
    @test all(isapprox.(qD[1, regions .== 1], K_a * Δh; rtol=1.0e-10))
    @test all(isapprox.(qD[1, regions .== 2], K_b * Δh; rtol=1.0e-10))
    @test boundary_flows(model)[2] ≈ (0.2K_a + 0.3K_b) * Δh rtol = 1.0e-10

    # Prescribed water flux: the flux is uniform, and the head decreases linearly toward the
    # outflow boundary
    q_in = 1.0e-5
    square = Geometry2D()
    add_domain!(square, Rectangle(; width=1.0, height=1.0))
    model = Model2D(
        mesh(square; h_max=0.1);
        species=NACL_2D,
        initial=nacl_2d(1.0),
        medium=conductive(K_a),
        boundaries=(bottom=Inflow(nacl_2d(1.0); water_flux=q_in), top=Outflow(; head=0.3)),
    )
    solve_flow!(model)
    y = coordinates(model)[2, :]
    @test head(model) ≈ 0.3 .+ q_in / K_a .* (1 .- y) rtol = 1.0e-10
    @test all(isapprox.(darcy_flow(model)[2, :], q_in; rtol=1.0e-10))
    @test boundary_flows(model) ≈ [0.0, 0.0, -q_in, q_in] atol = 1.0e-10 * q_in

    # Section with lenses of higher conductivity and a zone of silt of much lower conductivity:
    # the outflow equals the inflow, the flow converges into the lenses, and the silt is
    # bypassed
    geometry = lens_geometry()
    q_in = 4.7e-6
    for grid in (mesh(geometry; h=(0.01, 2.5e-4)), mesh(geometry; h_max=0.005))
        model = Model2D(
            grid;
            species=NACL_2D,
            initial=nacl_2d(1.0),
            medium=(fine=conductive(1.27e-2), coarse=conductive(4.12e-2), silt=conductive(1.0e-4)),
            boundaries=(
                source=Inflow(nacl_2d(10.0); water_flux=q_in),
                left=Inflow(nacl_2d(1.0); water_flux=q_in),
                right=Outflow(),
            ),
        )
        solve_flow!(model)
        flows = boundary_flows(model)
        @test flows[[1, 5]] ≈ [-0.11q_in, -0.01q_in] rtol = 1.0e-12
        @test abs(sum(flows)) < 1.0e-9 * 0.12q_in
        @test all(>=(0), boundary_fluxes(model, 2))
        regions = grid.grid[SimEK.CellRegions]
        qD = darcy_flow(model)
        @test sum(qD[1, regions .== 2]) / count(==(2), regions) > 1.5q_in
        @test maximum(abs, qD[:, regions .== 3]) < 0.1q_in
    end

    # Without flow: a uniform head, equal to the prescribed one, or zero if no boundary
    # prescribes it
    grid = mesh(series_geometry(); h=0.1)
    closed = Model2D(grid; species=NACL_2D, initial=nacl_2d(1.0), medium=conductive(K_a))
    solve_flow!(closed)
    @test all(iszero, head(closed)) && all(iszero, darcy_flow(closed))
    level = Model2D(
        grid;
        species=NACL_2D,
        initial=nacl_2d(1.0),
        medium=conductive(K_a),
        boundaries=(left=Reservoir(nacl_2d(1.0); potential=0.0, head=0.2), right=Outflow(; head=0.2)),
    )
    solve_flow!(level)
    @test all(==(0.2), head(level)) && all(iszero, darcy_flow(level))
    # Without hydraulic conductivity, water cannot flow, and the flow is set by the constructor
    static = Model2D(grid; species=NACL_2D, initial=nacl_2d(1.0))
    @test static.flow !== nothing && all(iszero, darcy_flow(static))
    @test !occursin("not solved", sprint(show, MIME("text/plain"), static))
end

@testset "Model2D: initial state and reference node" begin
    geometry = lens_geometry()
    grid = mesh(geometry; h=(0.01, 2.5e-3))
    model = Model2D(
        grid;
        species=NACL_2D,
        initial=(fine=nacl_2d(1.0), coarse=nacl_2d(2.0), silt=nacl_2d(3.0)),
        medium=conductive(1.0e-3),
        boundaries=(right=Reservoir(nacl_2d(5.0); potential=0.0),),
    )
    xy = coordinates(model)
    c(x, y) = model.concentrations[1, argmin(hypot.(xy[1, :] .- x, xy[2, :] .- y))]
    # Each node takes the composition of the last defined rectangle that contains it: the
    # silt replaces the lower lens at their interface, and the reservoir composition is that
    # of its nodes
    @test (c(0.5, 0.06), c(0.75, 0.04), c(0.8, 0.08), c(0.9, 0.05)) == (1.0, 2.0, 2.0, 3.0)
    @test (c(0.7, 0.04), c(0.85, 0.04), c(0.9, 0.04)) == (2.0, 3.0, 3.0)
    @test c(1.0, 0.0) == c(1.0, 0.06) == c(1.0, 0.12) == 5.0
    @test model.reference == 0          # the reservoir fixes the potential

    # Reference node: by default the first node of the outflow boundary, otherwise the node
    # nearest to the given point
    outflow = (right=Outflow(),)
    model = Model2D(grid; species=NACL_2D, initial=nacl_2d(1.0), boundaries=outflow)
    @test coordinates(model)[:, model.reference] ≈ [1.0, 0.0]
    model = Model2D(grid; species=NACL_2D, initial=nacl_2d(1.0), boundaries=outflow, reference=(0.42, 0.061))
    @test coordinates(model)[:, model.reference] ≈ [0.42, 0.06]
    text = sprint(show, MIME("text/plain"), model)
    @test occursin("Reference potential: φ = 0 at (0.42, 0.06) m", text)
    @test occursin("thickness 0.01 m", text) && occursin(":silt", text)
end

@testset "Model2D: input checks" begin
    grid = mesh(series_geometry(); h=0.1)
    build(; kwargs...) = Model2D(grid; species=NACL_2D, initial=nacl_2d(1.0), kwargs...)
    reservoir = Reservoir(nacl_2d(1.0); potential=0.0)
    # Not implemented in two dimensions
    @test_throws "Electroosmotic flow is not implemented" build(;
        medium=PorousMedium(; electroosmotic_permeability=1.0e-9)
    )
    @test_throws "Compartment" build(; boundaries=(left=Compartment(nacl_2d(1.0); volume=1.0e-3, potential=0.0),))
    @test_throws "PhreeqcRM" build(; reactions=PhreeqcRM(; database=@__FILE__, input="SOLUTION 1\nEND"))
    # Boundaries and compositions
    @test_throws ArgumentError build(; boundaries=(inlet=reservoir,))
    @test_throws ArgumentError build(; initial=Dict("Na+" => 1.0))
    @test_throws ArgumentError build(; boundaries=(left=Reservoir(Dict("Na+" => 1.0); potential=0.0),))
    @test_throws ArgumentError build(; boundaries=(left=Inflow(Dict("Cl-" => 1.0); head=1.0), right=Outflow()))
    @test_throws ArgumentError Model2D(grid; species=[NACL_2D; NACL_2D], initial=nacl_2d(1.0))
    @test_throws ArgumentError build(; temperature=0.0)
    # Water flow: a prescribed flux without a boundary with a prescribed head; flow without
    # hydraulic conductivity in a domain
    @test_throws "prescribed head" build(;
        medium=conductive(1.0e-3), boundaries=(left=Inflow(nacl_2d(1.0); water_flux=1.0e-6),)
    )
    @test_throws "hydraulic_conductivity" build(;
        medium=(a=conductive(1.0e-3), b=PorousMedium()),
        boundaries=(left=Inflow(nacl_2d(1.0); head=1.0), right=Outflow()),
    )
    # Flow in the wrong direction through inflow and outflow boundaries
    backward = build(; medium=conductive(1.0e-3), boundaries=(left=reservoir, right=Outflow(; head=1.0)))
    @test_throws "outflow boundary :right" solve_flow!(backward)
    backward = build(;
        medium=conductive(1.0e-3),
        boundaries=(left=Inflow(nacl_2d(1.0); head=0.0), right=Reservoir(nacl_2d(1.0); potential=0.0, head=1.0)),
    )
    @test_throws "inflow boundary :left" solve_flow!(backward)
    # Reference potential
    @test_throws ArgumentError build(; boundaries=(left=reservoir,), reference=(0.5, 0.25))
    @test_throws "outside" build(; reference=(1.5, 0.25))
end
