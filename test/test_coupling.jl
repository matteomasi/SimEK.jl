# Tests of the coupling of transport and geochemical reactions, on small grids.

using Test
using SimEK
@isdefined(column_grid) || include("helpers.jl")

const NACL_SYSTEM = """
SOLUTION 1
    pH 7 charge
    Na 10
    Cl 10
SOLUTION 2
    pH 7 charge
    Na 100
    Cl 100
END
"""

# Column with calcite, nitric acid at the anode (left), NaCl at the cathode. The system
# contains the same elements as the one of the compartment tests, so that both have the
# same transported species and share the compiled code of the time integration. The
# solutions are in equilibrium with atmospheric O2, which fixes their redox state: without
# a redox couple, PHREEQC does not converge where trace nitrate enters the column.
const ACID_CALCITE_SYSTEM = """
SOLUTION 1
    pH 7 charge
    Na 10
    Cl 10
    O(0) 1 O2(g) -0.68
EQUILIBRIUM_PHASES 1
    Calcite 0 0.05
SOLUTION 2
    pH 2
    Na 10
    Cl 10
    N(5) 10 charge
    O(0) 1 O2(g) -0.68
SOLUTION 3
    pH 7 charge
    Na 10
    Cl 10
    O(0) 1 O2(g) -0.68
SELECTED_OUTPUT 1
    -reset false
    -pH true
    -equilibrium_phases Calcite
    -saturation_indices Calcite
END
"""

@testset "Coupling of transport and reactions" begin
    lib = phreeqcrm_library()
    if lib === nothing
        @info "No PhreeqcRM library set (see `set_phreeqcrm_library`): coupling tests skipped"
        @test_skip false
    else
        database = get(ENV, "SIMEK_PHREEQC_DATABASE", joinpath(dirname(dirname(lib)), "database", "phreeqc.dat"))
        uniform = column_grid(range(0, 0.01; length=21))
        porous = PorousMedium(; porosity=0.4, tortuosity=0.5)
        reservoirs(left, right) =
            (left=Reservoir(; solution=left, potential=0.5), right=Reservoir(; solution=right, potential=0.0))
        column(
            input, initial, left, right; grid=uniform, boundaries=reservoirs(left, right), medium=porous, kwargs...
        ) = Model1D(
            grid;
            initial,
            medium,
            boundaries,
            reactions=PhreeqcRM(; database, input),
            potential=Electroneutrality(),
            kwargs...,
        )

        @testset "Non-reactive solution" begin
            # NaCl only: the coupled model agrees with transport alone (Na+ and Cl-, with the
            # concentrations and diffusion coefficients of the coupled model)
            coupled = column(NACL_SYSTEM, (solution=1,), 2, 1)
            @test "H2O" ∉ [s.name for s in coupled.species]
            @test isempty(selected_output(coupled, 0.0))                       # no SELECTED_OUTPUT block
            run!(coupled, [1000.0]; coupling_step=100.0)
            species = filter(s -> s.name in ("Na+", "Cl-"), coupled.species)
            nacl(k) = (c=concentration(coupled, "Na+", 0.0)[k]; Dict("Na+" => c, "Cl-" => c))
            transport = Model1D(
                uniform;
                species,
                initial=nacl(2),
                medium=porous,
                boundaries=(left=Reservoir(nacl(1); potential=0.5), right=Reservoir(nacl(21); potential=0.0)),
                potential=Electroneutrality(),
            )
            run!(transport, [1000.0])
            for name in ("Na+", "Cl-")
                @test concentration(coupled, name, 1000.0) ≈ concentration(transport, name, 1000.0) rtol = 1.0e-4
            end

            # A subset of species, with user-defined diffusion coefficients
            subset = column(NACL_SYSTEM, (solution=1,), 2, 1; species=[Species("Na+", 1, 1.0e-9), "Cl-", "H+", "OH-"])
            @test [s.name for s in subset.species] == ["Na+", "Cl-", "H+", "OH-"]
            @test subset.species[1].D == 1.0e-9
        end

        @testset "Transported species" begin
            # All aqueous species except H2O, with the diffusion coefficients of the database
            # and the default value for the species without a coefficient
            reactions = PhreeqcRM(; database, input=NACL_SYSTEM)
            chemistry = Chemistry(1; database, input=NACL_SYSTEM, initial=(solution=1,))
            aqueous = filter(s -> s.name != "H2O", aqueous_species(chemistry))
            close(chemistry)
            for default_diffusion in (1.0e-9, 2.5e-9)
                species = transported_species(reactions; default_diffusion)
                @test [s.name for s in species] == [s.name for s in aqueous]
                @test [s.z for s in species] == [s.z for s in aqueous]
                @test [s.D for s in species] == [s.D > 0 ? s.D : default_diffusion for s in aqueous]
            end
            # The same species are transported by default
            @test column(NACL_SYSTEM, (solution=1,), 2, 1).species == transported_species(reactions)
            # A coefficient defined in the input replaces the value of the database
            input = "SOLUTION_SPECIES\nNa+ = Na+; log_k 0; -dw 1.0e-10\n" * NACL_SYSTEM
            sodium = only(filter(s -> s.name == "Na+", transported_species(PhreeqcRM(; database, input))))
            @test sodium.D == 1.0e-10
        end

        @testset "Initial definitions per domain" begin
            # Solution 2 in a layer of clay, solution 1 elsewhere; the nodes of the clay have the
            # composition of the left reservoir (solution 2), the other interior nodes the
            # composition of the right reservoir (solution 1)
            layered = layered_grid(range(0, 0.01; length=21), :sand => (0.0, 0.01), :clay => (0.004, 0.006))
            model = column(NACL_SYSTEM, (sand=(solution=1,), clay=(solution=2,)), 2, 1; grid=layered)
            na, x = concentration(model, "Na+", 0.0), coordinates(model)
            clay = 0.004 .<= x .<= 0.006
            @test all(na[clay] .== na[1])
            @test all(na[.!clay][2:(end - 1)] .== na[end])
            @test na[1] > 5 * na[end]
        end

        @testset "Dissolution of calcite by acid" begin
            model = column(ACID_CALCITE_SYSTEM, (solution=1, equilibrium_phases=1), 2, 3)
            run!(model, [1000.0, 2000.0]; coupling_step=100.0, solver=:FBDF)
            so = selected_output(model, 2000.0)
            calcite, si, pH = so["Calcite"], so["si_Calcite"], so["pH"]
            interior = 2:20
            # Calcite dissolves near the anode, where the acid enters, and remains elsewhere
            # in equilibrium with the pore water
            @test calcite[2] < 0.05
            @test all(abs.(si[interior][calcite[interior] .> 0]) .< 1.0e-6)
            @test pH[2] < pH[11]
            # Electroneutrality, non-negative concentrations and uniform current
            z = [s.z for s in model.species]
            c = model.results[end][1:length(z), :]
            @test all(abs.(z' * c) .<= 1.0e-6 .* (abs.(z)' * c))
            @test all(c .>= 0)
            i = current_density(model, 2000.0)
            @test all(i .≈ i[1])
        end

        @testset "Inflow of a PHREEQC solution" begin
            # Solution 2 enters the column, which initially contains solution 1, at a constant
            # water flux q. The inflowing water has the composition of a node that contains
            # solution 2 (left reservoir of a second model). Before the front reaches the
            # outlet, the amount of sodium in the column increases as q (c_in − c_out) t,
            # where c_in and c_out are the total concentrations of sodium in the inflowing
            # water and at the outlet.
            q = 1.0e-6
            permeable = PorousMedium(; porosity=0.4, tortuosity=0.5, hydraulic_conductivity=1.0e-5)
            fed = column(
                NACL_SYSTEM,
                (solution=1,),
                2,
                1;
                boundaries=(left=Inflow(; solution=2, water_flux=q), right=Outflow()),
                medium=permeable,
            )
            reservoir = column(NACL_SYSTEM, (solution=1,), 2, 1)
            c_in = fed.boundaries[1].concentrations
            for s in fed.species
                @test c_in[s.name] ≈ concentration(reservoir, s.name, 0.0)[1] rtol = 1.0e-10
            end
            sodium = [s.name for s in fed.species if startswith(s.name, "Na")]
            total(t, k) = sum(concentration(fed, name, t)[k] for name in sodium)
            na(t) = sum(amount(fed, name, t) for name in sodium)
            run!(solve_flow!(fed), [1000.0]; coupling_step=100.0)
            @test total(1000.0, 21) ≈ total(0.0, 21) rtol = 1.0e-4          # front far from the outlet
            @test na(1000.0) - na(0.0) ≈ q * (sum(c_in[name] for name in sodium) - total(0.0, 21)) * 1000.0 rtol =
                1.0e-4
        end

        @testset "Neutralisation during transport" begin
            # H⁺ from the anode and OH⁻ from the cathode are neutralised where the fronts meet. Water is
            # at equilibrium during transport as well, and the result does not depend on the coupling step.
            electrode(; kwargs...) = Compartment(; initial=(solution=1,), volume=1.0e-5, kwargs...)
            grid = column_grid(range(0, 0.02; length=41); area=1.0e-3)
            input = replace(NACL_SYSTEM, "END" => "SELECTED_OUTPUT 1\n    -reset false\n    -pH true\nEND")
            models = map((600.0, 100.0)) do coupling_step
                model = Model1D(
                    grid;
                    initial=(solution=1,),
                    medium=porous,
                    boundaries=(left=electrode(; current_density=10.0), right=electrode(; potential=0.0)),
                    reactions=PhreeqcRM(; database, input),
                )
                return run!(model, [1200.0]; coupling_step)
            end
            pH = map(model -> selected_output(model, 1200.0)["pH"], models)
            @test pH[2][1] < 4 && pH[2][end] > 10
            @test pH[1] ≈ pH[2] atol = 0.1 norm = v -> maximum(abs, v)
            for model in models
                # The electrodes produce equal amounts of H⁺ and OH⁻ (some databases include HCl and NaOH)
                total(names, t) = sum(amount(model, s.name, t) for s in model.species if s.name in names)
                excess(t) = total(("H+", "HCl"), t) - total(("OH-", "NaOH"), t)
                @test abs(excess(1200.0) - excess(0.0)) < 1.0e-6 * amount(model, "OH-", 1200.0)
                @test all(i -> isapprox(i, 10.0; rtol=1.0e-6), current_density(model, 1200.0))
            end
        end

        @testset "Two dimensions" begin
            reactions = PhreeqcRM(; database, input=ACID_CALCITE_SYSTEM)
            initial = (solution=1, equilibrium_phases=1)
            # Return a compartment that initially contains solution 1
            cell(; kwargs...) = Compartment(; initial=(solution=1,), volume=2.0e-6, kwargs...)

            # A rectangle with uniform boundaries gives the same results as a column: reservoirs;
            # compartments with a supplied solution; compartments at a fixed potential with
            # electroosmosis; inflow and outflow
            section = Geometry2D(; thickness=0.02)
            add_domain!(section, Rectangle(; width=0.01, height=0.002))
            section = mesh(section; h=(1.0e-3, 1.0e-3))
            narrow = column_grid(range(0, 0.01; length=11); area=0.02 * 0.002)
            permeable = PorousMedium(;
                porosity=0.4, tortuosity=0.5, hydraulic_conductivity=1.0e-6, electroosmotic_permeability=2.0e-9
            )
            for (medium, boundaries) in (
                (porous, reservoirs(2, 3)),
                (
                    porous,
                    (left=cell(; current_density=5.0), right=cell(; flow=1.0e-9, supply=(solution=2,), potential=0.0)),
                ),
                (permeable, (left=cell(; potential=0.5), right=cell(; potential=0.0))),
                (
                    PorousMedium(; porosity=0.4, hydraulic_conductivity=1.0e-5),
                    (left=Inflow(; solution=2, water_flux=2.0e-6), right=Outflow()),
                ),
            )
                m1, m2 = (
                    M(grid; initial, medium, boundaries, reactions) for
                    (M, grid) in ((Model1D, narrow), (Model2D, section))
                )
                foreach(m -> run!(m, [200.0]; coupling_step=100.0, reltol=1.0e-7, abstol=1.0e-9), (m1, m2))
                k = [argmin(abs.(coordinates(m1) .- x)) for x in coordinates(m2)[1, :]]    # nodes of the column
                for s in m1.species
                    @test concentration(m2, s.name, 200.0) ≈ concentration(m1, s.name, 200.0)[k] rtol = 1.0e-5 atol =
                        1.0e-7
                end
                @test electric_potential(m2, 200.0) ≈ electric_potential(m1, 200.0)[k] rtol = 1.0e-6
                for heading in ("pH", "Calcite")
                    @test selected_output(m2, 200.0)[heading] ≈ selected_output(m1, 200.0)[heading][k] rtol = 1.0e-6
                end
            end

            # Electrode wells inside a closed section, in which calcite is present in the domain :layer
            # only. The two electrolytes react as well-mixed solutions, and sodium and calcium
            # (dissolved and in calcite) are conserved.
            geometry = Geometry2D(; thickness=0.1)
            add_domain!(geometry, :sand, Rectangle(; width=0.05, height=0.03))
            add_domain!(geometry, :layer, Rectangle(; width=0.05, height=0.01))
            add_boundary!(geometry, :anode, Rectangle(; width=0.01, height=0.01, position=(0.01, 0.015)))
            add_boundary!(geometry, :cathode, Rectangle(; width=0.01, height=0.01, position=(0.03, 0.015)))
            section_with_wells() = Model2D(
                mesh(geometry; h=0.005);
                initial=(sand=(solution=1,), layer=initial),
                medium=porous,
                boundaries=(anode=cell(; volume=1.0e-5, potential=1.0), cathode=cell(; volume=1.0e-5, potential=0.0)),
                reactions,
            )
            wells = section_with_wells()
            @test occursin("Reactions: PhreeqcRM", sprint(show, MIME("text/plain"), wells))
            y = coordinates(wells)[2, :]
            @test (selected_output(wells, 0.0)["Calcite"] .> 0) == (y .<= 0.01)
            run!(wells, [600.0]; coupling_step=200.0)
            anode, cathode = (
                wells.problem.data.compartments[findfirst(==(b), wells.grid.boundaries)] for b in (:anode, :cathode)
            )
            for s in wells.species, nodes in (anode, cathode)
                @test allequal(concentration(wells, s.name, 600.0)[nodes])
            end
            pH = selected_output(wells, 600.0)["pH"]
            @test maximum(pH[anode]) < 5 && minimum(pH[cathode]) > 9
            (; cells, nodefactors) = wells.problem.geometry
            pore_volume = zeros(length(y))                      # per unit thickness (m²)
            foreach(e -> pore_volume[cells[:, e]] .+= porous.porosity .* nodefactors[:, e], axes(cells, 2))
            dissolved(element, t) = sum(amount(wells, s.name, t) for s in wells.species if occursin(element, s.name))
            calcite(t) = 1000 * sum(pore_volume .* selected_output(wells, t)["Calcite"])    # mol/L to mol/m³
            @test dissolved("Na", 600.0) ≈ dissolved("Na", 0.0) rtol = 1.0e-8
            @test dissolved("Ca", 600.0) + calcite(600.0) ≈ dissolved("Ca", 0.0) + calcite(0.0) rtol = 1.0e-8

            # The iterative linear solver, with the other time integration method, gives the same results
            iterative = section_with_wells()
            run!(iterative, [600.0]; coupling_step=200.0, solver=:FBDF, linear_solver=:iterative)
            for heading in ("pH", "Calcite")
                @test selected_output(iterative, 600.0)[heading] ≈ selected_output(wells, 600.0)[heading] rtol = 1.0e-3
            end

            # The VTK files contain the selected output
            mktempdir() do dir
                vtu = read(only(write_vtk(wells, joinpath(dir, "wells"), 600.0)), String)
                @test occursin("Name=\"pH\"", vtu) && occursin("Name=\"Calcite\"", vtu)
            end
            @test_throws "PhreeqcRM" steady_state!(wells)

            # Adjacent reservoirs with different solutions, which share a node
            adjacent = Geometry2D()
            add_domain!(adjacent, Rectangle(; width=0.01, height=0.002))
            add_boundary!(adjacent, :source, Segment((0.0, 0.0), (0.0, 0.001)))
            shared = Model2D(
                mesh(adjacent; h=(5.0e-3, 1.0e-3));
                initial=(solution=1,),
                boundaries=(source=Reservoir(; solution=2, potential=0.0), left=Reservoir(; solution=3, potential=0.0)),
                reactions,
            )
            source, left = (shared.boundaries[findfirst(==(b), shared.grid.boundaries)] for b in (:source, :left))
            @test source.concentrations["H+"] > 1000 * left.concentrations["H+"]
        end

        @testset "Run times" begin
            # The final message shows the run times of the transport and of the reactions
            model = column(NACL_SYSTEM, (solution=1,), 2, 1)
            completed = r"2 coupling steps, .*\(transport \d+\.\d s, reactions \d+\.\d s\)"
            set_logging(; progress=false)
            @test_logs (:info, r"Transport simulation") (:info, completed) run!(model, [200.0]; coupling_step=100.0)
            # The run times of each coupling step are debug messages
            set_logging(; level=:debug, progress=false)
            step = (:debug, r"Coupling step completed: t = \d+ s, transport")
            @test_logs step step match_mode = :any run!(model, [400.0]; coupling_step=100.0)
            set_logging(; level=:warn, progress=false)
            # The species of the summary do not include H2O
            (; species, components) = model.chemistry.chemistry
            summary = "PhreeqcRM, $(length(species) - 1) species ($(length(components)) components)"
            @test occursin(summary, sprint(show, MIME("text/plain"), model))
        end

        @testset "Input checks" begin
            model = column(NACL_SYSTEM, (solution=1,), 2, 1)
            @test_throws ArgumentError run!(model, [100.0])                 # no coupling step
            @test_throws ArgumentError steady_state!(model)                  # not computed
            @test_throws ArgumentError column(NACL_SYSTEM, (solution=1,), 2, 1; species=["Br-"])
            @test_throws ArgumentError column(NACL_SYSTEM, (solution=1,), 2, 1; species=[Species("Na+", 2, 1.0e-9)])
            @test_throws ArgumentError column(NACL_SYSTEM, Dict("Na+" => 1.0), 2, 1)        # numbers of definitions
            # Reservoirs given by a solution require geochemical reactions, and vice versa
            electrolyte = Dict("Na+" => 10.0, "Cl-" => 10.0)
            species = [Species("Na+", 1, 1.33e-9), Species("Cl-", -1, 2.03e-9)]
            fixed = (left=Reservoir(electrolyte; potential=0.5), right=Reservoir(electrolyte; potential=0.0))
            @test_throws ArgumentError Model1D(
                uniform;
                species,
                initial=electrolyte,
                boundaries=(left=Reservoir(; solution=2, potential=0.5), right=fixed.right),
            )
            @test_throws ArgumentError Model1D(
                uniform;
                species,
                initial=electrolyte,
                boundaries=fixed,
                reactions=PhreeqcRM(; database, input=NACL_SYSTEM),
            )
            # With PhreeqcRM, the inflowing water is given by a PHREEQC solution
            @test_throws ArgumentError column(
                NACL_SYSTEM,
                (solution=1,),
                2,
                1;
                boundaries=(left=Inflow(electrolyte; water_flux=1.0e-6), right=Outflow()),
                medium=PorousMedium(; hydraulic_conductivity=1.0e-5),
            )
            # PhreeqcRM is given directly, not in a vector, cannot be combined with built-in
            # reactions, and requires existing files
            for reactions in (
                [PhreeqcRM(; database, input=NACL_SYSTEM)],
                [WaterDissociation(), PhreeqcRM(; database, input=NACL_SYSTEM)],
            )
                @test_throws ArgumentError Model1D(
                    uniform; initial=(solution=1,), boundaries=reservoirs(2, 1), reactions
                )
            end
            @test_throws ArgumentError PhreeqcRM(; database="missing.dat", input=NACL_SYSTEM)
            @test_throws ArgumentError PhreeqcRM(; database, input="missing.pqi")
            @test occursin("text of", sprint(show, PhreeqcRM(; database, input=NACL_SYSTEM)))
            transport = Model1D(uniform; species, initial=electrolyte, boundaries=fixed)
            @test_throws ArgumentError run!(transport, [100.0]; coupling_step=10.0)
            @test_throws ArgumentError selected_output(transport, 0.0)
        end
    end
end
