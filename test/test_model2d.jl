using Test
using SimEK
using SimEK: RecipesBase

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

# Section of 0.2 m × 0.05 m with a lens of higher conductivity and an inlet on a part of the
# left boundary, and media with both dispersion models
function small_section()
    geometry = Geometry2D(; thickness=0.01)
    add_domain!(geometry, :sand, Rectangle(; width=0.2, height=0.05))
    add_domain!(geometry, :lens, Rectangle(; width=0.06, height=0.01, position=(0.1, 0.025), base=:center))
    add_boundary!(geometry, :inlet, Segment((0.0, 0.02), (0.0, 0.03)))
    return geometry
end
dispersive(K, n, dispersion) = PorousMedium(; porosity=n, tortuosity=n, hydraulic_conductivity=K, dispersion)
const SECTION_MEDIA = (
    sand=dispersive(1.0e-3, 0.4, Dispersivity(; longitudinal=2.0e-3, transverse=2.0e-4)),
    lens=dispersive(1.0e-2, 0.3, CompoundSpecific(; grain_size=1.0e-3)),
)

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
        @test occursin(":left    inflow, head 1 m; water flow 8e-06 m³/s in", text)
        @test occursin(":right   outflow, head 0 m; water flow 8e-06 m³/s out", text)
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

    # Specified water flux: the flux is uniform, and the head decreases linearly toward the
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
        # The centroids of the elements lie in the domains of the elements
        centroids = coordinates(model; elements=true)
        @test size(centroids) == size(qD)
        lenses, silt = centroids[:, regions .== 2], centroids[:, regions .== 3]
        @test all(0.7 .< lenses[1, :] .< 0.9) && all(y -> 0.035 < y < 0.045 || 0.075 < y < 0.085, lenses[2, :])
        @test all(0.85 .< silt[1, :] .< 0.95) && all(0.03 .< silt[2, :] .< 0.06)
    end

    # Without flow: a uniform head, equal to the specified one, or zero if no boundary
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
    c(x, y) = concentration(model, "Na+", 0.0)[argmin(hypot.(xy[1, :] .- x, xy[2, :] .- y))]
    # Each node takes the composition of the last defined rectangle that contains it: the
    # silt replaces the lower lens at their interface, and the reservoir composition is that
    # of its nodes
    @test (c(0.5, 0.06), c(0.75, 0.04), c(0.8, 0.08), c(0.9, 0.05)) == (1.0, 2.0, 2.0, 3.0)
    @test (c(0.7, 0.04), c(0.85, 0.04), c(0.9, 0.04)) == (2.0, 3.0, 3.0)
    @test c(1.0, 0.0) == c(1.0, 0.06) == c(1.0, 0.12) == 5.0
    @test model.problem.data.reference == 0          # the reservoir fixes the potential

    # Reference node: by default the first node of the outflow boundary, otherwise the node
    # nearest to the given point
    outflow = (right=Outflow(),)
    model = Model2D(grid; species=NACL_2D, initial=nacl_2d(1.0), boundaries=outflow)
    @test coordinates(model)[:, model.problem.data.reference] ≈ [1.0, 0.0]
    model = Model2D(grid; species=NACL_2D, initial=nacl_2d(1.0), boundaries=outflow, reference=(0.42, 0.061))
    @test coordinates(model)[:, model.problem.data.reference] ≈ [0.42, 0.06]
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
    # Water flow: a specified flux without a boundary with a specified head; flow without
    # hydraulic conductivity in a domain
    @test_throws "specified head" build(;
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

@testset "Model2D: transport" begin
    q = 1.0e-5
    inflow(c) = Inflow(nacl_2d(c); water_flux=q)
    for grid in (mesh(small_section(); h=(0.005, 0.0025)), mesh(small_section(); h_max=0.004))
        # The water fluxes along the edges are those of the flow solution, which conserves the
        # water volume of each control volume: a uniform composition remains uniform, with a
        # uniform potential
        boundaries = (inlet=inflow(1.0), left=inflow(1.0), right=Outflow())
        model = Model2D(grid; species=NACL_2D, initial=nacl_2d(1.0), medium=SECTION_MEDIA, boundaries)
        run!(model, [1000.0]; progress=false)
        @test maximum(abs, concentration(model, "Na+", 1000.0) .- 1) < 1.0e-10
        @test maximum(abs, electric_potential(model, 1000.0)) < 1.0e-10
        # The reconstruction of the element fluxes is exact for a uniform flux: the total flux
        # is the advective flux q_D c
        q_D = darcy_flow(model)
        @test maximum(abs, species_flux(model, "Na+", 1000.0).total .- q_D) < 1.0e-8 * maximum(abs, q_D)
        # The linear interpolation at points reproduces a linear field
        xy = coordinates(model)
        points = [(0.013, 0.0071), (0.1, 0.025), (0.1999, 0.0499), (0.0, 0.05)]
        @test SimEK._at(model, xy[1, :] .+ 2 .* xy[2, :], points) ≈ [x + 2y for (x, y) in points] rtol = 1.0e-12

        # Steady state of a tracer that enters through the inlet: the inflow of each species
        # equals its outflow, which is advective at the outflow boundary
        boundaries = (inlet=inflow(10.0), left=inflow(1.0), right=Outflow())
        model = Model2D(grid; species=NACL_2D, initial=nacl_2d(1.0), medium=SECTION_MEDIA, boundaries)
        steady_state!(model; progress=false)
        bf, len = model.flow.boundary_flux, model.flow.boundary_length
        c = concentration(model, "Cl-")
        @test sum(bf[5, :] .* len[5, :]) * 10 + sum(bf[1, :] .* len[1, :]) ≈ -sum(bf[2, :] .* len[2, :] .* c) rtol =
            1.0e-8
        @test 1 < minimum(c) && maximum(c) < 10
        @test occursin("Steady state: computed", sprint(show, MIME("text/plain"), model))
    end

    # A strip with uniform flow along x on a tensor-product grid reduces to the
    # one-dimensional model: the diagonal edges have zero coefficients, and the concentrations
    # do not vary along y
    medium = dispersive(1.0e-4, 0.4, Dispersivity(; longitudinal=2.0e-3, transverse=2.0e-4))
    boundaries = (left=Reservoir(nacl_2d(10.0); potential=0.5, head=0.01), right=Reservoir(nacl_2d(1.0); potential=0.0))
    column = Geometry1D()
    add_domain!(column, Interval1D(0.0, 0.1))
    model1d = Model1D(mesh(column; h=0.0025); species=NACL_2D, initial=nacl_2d(1.0), medium, boundaries)
    strip = Geometry2D(; thickness=0.05)
    add_domain!(strip, Rectangle(; width=0.1, height=0.02))
    model2d = Model2D(mesh(strip; h=(0.0025, 0.005)); species=NACL_2D, initial=nacl_2d(1.0), medium, boundaries)
    steady_state!(model1d; progress=false)
    steady_state!(model2d; progress=false)
    xy = coordinates(model2d)
    nodes = [findfirst(k -> xy[1, k] ≈ x && xy[2, k] ≈ 0.01, axes(xy, 2)) for x in coordinates(model1d)]
    @test concentration(model2d, "Na+")[nodes] ≈ concentration(model1d, "Na+") rtol = 1.0e-10
    @test electric_potential(model2d)[nodes] ≈ electric_potential(model1d) rtol = 1.0e-10
    # Amounts per unit area (1D) and per unit thickness (2D), for a strip of height 0.02 m
    @test amount(model2d, "Cl-") ≈ amount(model1d, "Cl-") * 0.02 rtol = 1.0e-10

    # Values at points: the linear interpolation in a triangle of values that vary only along x
    # is the linear interpolation along x of the one-dimensional model
    x = [0.0, 0.0123, 0.05, 0.0871, 0.1]
    @test concentration(model2d, "Na+"; at=[(xi, 0.0137) for xi in x]) ≈ concentration(model1d, "Na+"; at=x) rtol = 1.0e-10
    @test electric_potential(model2d; at=[(xi, 0.002) for xi in x]) ≈ electric_potential(model1d; at=x) rtol = 1.0e-10
    k = nodes[7]
    @test concentration(model2d, "Na+"; at=[(xy[1, k], xy[2, k])]) ≈ [concentration(model2d, "Na+")[k]] rtol = 1.0e-12
    x1d, c1d = coordinates(model1d), concentration(model1d, "Na+")
    @test concentration(model1d, "Na+"; at=x1d) == c1d
    @test concentration(model1d, "Na+"; at=(x1d[1:(end - 1)] .+ x1d[2:end]) ./ 2) ≈
        (c1d[1:(end - 1)] .+ c1d[2:end]) ./ 2
    @test_throws "outside the column" concentration(model1d, "Na+"; at=[0.2])
    @test_throws "outside the model" concentration(model2d, "Na+"; at=[(0.05, 0.03)])
    @test_throws "two coordinates" concentration(model2d, "Na+"; at=[(0.05,)])

    # Flux densities in the elements: on the tensor-product grid, the x component in each
    # triangle equals the flux of the one-dimensional model between the nodes of its horizontal
    # edge, and the y component vanishes
    cells = model2d.grid.grid[SimEK.CellNodes]
    interval = [searchsortedlast(x1d, minimum(xy[1, cells[:, c]]) + 1.0e-9) for c in axes(cells, 2)]
    J1d, J2d = species_flux(model1d, "Cl-"), species_flux(model2d, "Cl-")
    for component in (:total, :darcy, :electromigration, :dispersion, :diffusion)
        @test J2d[component][1, :] ≈ J1d[component][interval] rtol = 1.0e-8
        @test maximum(abs, J2d[component][2, :]) < 1.0e-8 * maximum(abs, J1d.total)
    end
    @test current_density(model2d)[1, :] ≈ current_density(model1d)[interval] rtol = 1.0e-8
    @test water_flow(model2d) == darcy_flow(model2d)
    @test all(water_flow(model2d)[1, :] .≈ darcy_flow(model1d))

    # Closed section with two compositions: the amounts are conserved
    grid = mesh(small_section(); h_max=0.004)
    model = Model2D(
        grid;
        species=NACL_2D,
        initial=(sand=nacl_2d(1.0), lens=nacl_2d(5.0)),
        medium=(sand=conductive(0.0), lens=PorousMedium(; porosity=0.3, tortuosity=0.3)),
    )
    run!(model, [1.0e3, 1.0e4]; progress=false)
    @test output_times(model) == [0.0, 1.0e3, 1.0e4]
    @test amount(model, "Cl-", 1.0e4) ≈ amount(model, "Cl-", 0.0) rtol = 1.0e-12
    @test_throws "steady state of a closed model" steady_state!(model; progress=false)
    @test_throws "No results" concentration(model, "Na+", 5.0e3)
    @test_throws "has not been computed" concentration(model, "Na+")

    # Projection of the dispersion tensor onto an edge: the longitudinal coefficient along the
    # flux, the transverse coefficient across it, and their mean at 45°
    model = Model2D(
        grid;
        species=NACL_2D,
        initial=nacl_2d(1.0),
        medium=SECTION_MEDIA,
        boundaries=(left=inflow(1.0), right=Outflow()),
    )
    solve_flow!(model)
    d = model.problem.data
    e = findfirst(==(1), grid.grid[SimEK.CellRegions])       # a triangle of the sand
    qx, qy = d.darcy[:, e]
    DL, DT = 2.0e-3 * hypot(qx, qy), 2.0e-4 * hypot(qx, qy)
    dispersion(hx, hy) = SimEK.edge_dispersion(d, 1, 1, e, qx * hx + qy * hy, hypot(hx, hy))
    @test dispersion(qx, qy) ≈ DL && dispersion(-qy, qx) ≈ DT
    @test dispersion(qx - qy, qy + qx) ≈ (DL + DT) / 2
end

@testset "Model2D: steady plume against the analytical solution" begin
    # NaCl enters through a strip of the inlet into a section with uniform flow along x. With a
    # mechanical dispersion that is the same for both ions, the NP model reduces to one
    # equation for the electrolyte, with the effective diffusion coefficient
    # 2 D*_Na D*_Cl / (D*_Na + D*_Cl), and the potential is -k (RT/F) ln(c/c_ref). Without
    # longitudinal dispersion, the steady state is the solution for a strip source with
    # images for the impervious boundaries, with x/q in place of time.
    L, H, a, b = 0.2, 0.04, 0.015, 0.025
    n, α_T, q = 0.4, 5.0e-5, 0.4 / 86400
    cb, c0 = 0.1, 1.0
    geometry = Geometry2D()
    add_domain!(geometry, Rectangle(; width=L, height=H))
    add_boundary!(geometry, :source, Segment((0.0, a), (0.0, b)))
    medium = dispersive(1.0e-2, n, Dispersivity(; longitudinal=5.0e-4, transverse=α_T))
    boundaries = (source=Inflow(nacl_2d(c0); water_flux=q), left=Inflow(nacl_2d(cb); water_flux=q), right=Outflow())
    grid = mesh(geometry; h=(0.005, 1.0e-3))
    np, ssm = (
        Model2D(grid; species=NACL_2D, initial=nacl_2d(cb), medium, boundaries, potential) for
        potential in (Electroneutrality(), Laplace())
    )
    steady_state!(np; progress=false)
    steady_state!(ssm; progress=false)

    # Error function, integrated by the midpoint rule (erf(±6) = ±1 to round-off)
    function erf(x)
        z = clamp(x, -6.0, 6.0)
        return 2z / sqrt(π) * sum(exp(-(z * (i - 0.5) / 500)^2) for i in 1:500) / 500
    end
    function plume(y, D)
        s = 2sqrt((D + α_T * q) * L / q)
        f = sum(
            erf((y - a + 2m * H) / s) - erf((y - b + 2m * H) / s) + erf((y + b + 2m * H) / s) -
            erf((y + a + 2m * H) / s) for m in -3:3
        )
        return cb + (c0 - cb) * f / 2
    end
    D_star = [n * n * s.D for s in NACL_2D]
    D_e = 2 * D_star[1] * D_star[2] / (D_star[1] + D_star[2])
    k = (NACL_2D[1].D - NACL_2D[2].D) / (NACL_2D[1].D + NACL_2D[2].D)
    RT_F = GAS_CONSTANT * 298.15 / FARADAY
    outlet = [(L, y) for y in range(0, H; length=81)]
    y = last.(outlet)
    deviation(model, name, D) = maximum(abs, concentration(model, name; at=outlet) .- plume.(y, D)) / (c0 - cb)
    @test deviation(np, "Na+", D_e) < 1.0e-2
    @test deviation(ssm, "Na+", D_star[1]) < 1.0e-2 && deviation(ssm, "Cl-", D_star[2]) < 1.0e-2
    φ_exact = -k * RT_F .* log.(plume.(y, D_e) ./ plume(0.0, D_e))     # zero at the reference node (L, 0)
    @test maximum(abs, electric_potential(np; at=outlet) .- φ_exact) < 2.0e-2 * maximum(abs, φ_exact)
    @test maximum(abs, electric_potential(ssm)) == 0
    # The Coulombic interactions: the plume of NaCl lies between those of the two ions in the SSM
    peak(model, name) = maximum(concentration(model, name; at=outlet))
    @test peak(ssm, "Na+") > peak(np, "Na+") > peak(ssm, "Cl-")
end

@testset "Model2D: VTK files and plot recipe" begin
    inflow(c) = Inflow(nacl_2d(c); water_flux=1.0e-5)
    boundaries = (inlet=inflow(10.0), left=inflow(1.0), right=Outflow())
    model = Model2D(
        mesh(small_section(); h_max=0.004); species=NACL_2D, initial=nacl_2d(1.0), medium=SECTION_MEDIA, boundaries
    )
    run!(model, [500.0, 1000.0]; progress=false)
    mktempdir() do dir
        # One file per output time, and a collection that gives the time of each file
        files = write_vtk(model, joinpath(dir, "section"), output_times(model))
        @test all(isfile, files)
        @test sort(readdir(dir)) == ["section.pvd", "section_1.vtu", "section_2.vtu", "section_3.vtu"]
        pvd = read(joinpath(dir, "section.pvd"), String)
        @test all(occursin("timestep=\"$t\"", pvd) for t in output_times(model))
        names = ("Na+", "Cl-", "potential", "head", "domain", "water flux", "current density", "Na+ flux", "Cl- flux")
        vtu = read(joinpath(dir, "section_3.vtu"), String)
        @test all(occursin("Name=\"$name\"", vtu) for name in names)
        @test isfile(only(write_vtk(model, joinpath(dir, "final"), 1000.0)))
        @test_throws "has not been computed" write_vtk(model, joinpath(dir, "steady"))
        @test_throws "No results" write_vtk(model, joinpath(dir, "missing"), 700.0)
    end

    # Plot recipe: the interpolation on the raster reproduces a linear field on both kinds of
    # grids; the matrix has one row per y and one column per x
    for grid in (mesh(small_section(); h=(0.005, 0.0025)), mesh(small_section(); h_max=0.004))
        model = Model2D(grid; species=NACL_2D, initial=nacl_2d(1.0), medium=SECTION_MEDIA, boundaries)
        xy = coordinates(model)
        attributes = Dict{Symbol,Any}(:resolution => (40, 30))
        series = RecipesBase.apply_recipe(attributes, model, xy[1, :] .+ 2 .* xy[2, :])
        x, y, z = only(series).args
        @test size(z) == (30, 40) && extrema(x) == (0.0, 0.2) && extrema(y) == (0.0, 0.05)
        @test z ≈ [xi + 2yj for yj in y, xi in x] rtol = 1.0e-12
        @test only(series).plotattributes[:seriestype] == :heatmap && !haskey(only(series).plotattributes, :resolution)
        # Values per element are constant within each element: with the value of the linear
        # field at the centroid, the raster deviates from the field by less than its variation
        # over an element
        cells = model.grid.grid[SimEK.CellNodes]
        centroid_values = [sum(xy[1, k] + 2xy[2, k] for k in view(cells, :, c)) / 3 for c in axes(cells, 2)]
        series = RecipesBase.apply_recipe(Dict{Symbol,Any}(:resolution => (40, 30)), model, centroid_values)
        x, y, z = only(series).args
        @test all(in(Set(centroid_values)), z)
        @test maximum(abs, z .- [xi + 2yj for yj in y, xi in x]) < 0.02
        @test_throws "One value per node" RecipesBase.apply_recipe(Dict{Symbol,Any}(), model, [1.0, 2.0])
    end
end

@testset "Model2D: residual of the transport equations" begin
    # The residual evaluated by SimEK (without derivatives) agrees with the assembly of
    # VoronoiFVM on both kinds of grids, for the three formulations, with water flow,
    # mechanical dispersion, water dissociation, a reservoir, an inflow and an outflow
    species = [NACL_2D; Species("H+", 1, 9.31e-9); Species("OH-", -1, 5.27e-9)]
    composition(c) = Dict("Na+" => c, "Cl-" => c, "H+" => 1.0e-4, "OH-" => 1.0e-4)
    boundaries = (
        inlet=Reservoir(composition(5.0); potential=0.2, head=0.02),
        left=Inflow(composition(2.0); water_flux=1.0e-6),
        right=Outflow(),
    )
    for grid in (mesh(small_section(); h=(0.01, 0.005)), mesh(small_section(); h_max=0.008))
        for potential in (Electroneutrality(), Poisson(), Laplace())
            model = Model2D(
                grid;
                species,
                initial=composition(1.0),
                medium=SECTION_MEDIA,
                boundaries,
                potential,
                reactions=[WaterDissociation()],
            )
            solve_flow!(model)
            u = copy(model.state)
            u[1:(end - 1), :] .*= 1 .+ 0.1 .* sin.((1:(size(u, 1) - 1)) .+ 7 .* (1:size(u, 2))')   # perturbed state
            u[end, :] .+= 0.01 .* cos.(1:size(u, 2))
            state, f = SimEK.ode_function(model.problem, u, 0.0)
            r, r_vfvm = similar(vec(u)), similar(vec(u))
            f.f(r, vec(u), state, 0.0)
            SimEK.VoronoiFVM.eval_rhs!(r_vfvm, vec(u), state, 0.0)
            rows = abs.(r_vfvm) .< 1.0e10                   # rows without penalty terms
            @test r[rows] ≈ r_vfvm[rows] rtol = 1.0e-12
        end
    end
end
