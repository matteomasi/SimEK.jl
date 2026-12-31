# Tests of the solid electrodes in one and two dimensions, with and without electrolysis.

using Test
using SimEK
@isdefined(column_grid) || include("helpers.jl")

@testset "Solid electrodes" begin
    species = WATER_SPECIES
    names = [s.name for s in species]
    nacl(c) = Dict("Na+" => c, "Cl-" => c, "H+" => 1.0e-4, "OH-" => 1.0e-4)
    medium = PorousMedium(; porosity=0.4, tortuosity=0.5)
    dissociation = (nothing, [WaterDissociation()])
    i = 1.0                                             # applied current density (A/m²)
    electric_conditions = ((; potential=0.5), (; current_density=i), (; current_density=-i))
    trapezoidal(t, values) = sum((values[1:(end - 1)] .+ values[2:end]) ./ 2 .* diff(t))

    # Column with electrodes at its ends and a layer of a different composition
    x = range(0, 0.02; length=21)
    column(left, right; kwargs...) = Model1D(
        layered_grid(x, :sand => (0.0, 0.02), :lens => (0.005, 0.01));
        species,
        initial=(sand=nacl(10.0), lens=nacl(20.0)),
        medium,
        boundaries=(; left, right),
        kwargs...,
    )
    # Charge of the pore water at the nodes
    charge(model, t) = sum(s.z .* concentration(model, s.name, t) for s in species)

    @testset "Electrolysis" begin
        # H+ is produced at the anode and OH- at the cathode at the rate i / F. The water dissociation
        # conserves the difference between their amounts. The amounts of the other species do not
        # change, and the pore water at the electrodes remains electroneutral.
        t = collect(0.0:60.0:1200.0)
        for reactions in dissociation, electric in electric_conditions
            model = column(
                Electrode(; electric..., electrolysis=true), Electrode(; potential=0.0, electrolysis=true); reactions
            )
            run!(model, t[2:end])
            Δ(name) = amount(model, name, t[end]) - amount(model, name, 0.0)
            @test maximum(name -> abs(Δ(name)) / amount(model, name, 0.0), ("Na+", "Cl-")) < 1.0e-12
            current = [current_density(model, tk)[1] for tk in t]
            @test all(current_density(model, t[end]) .≈ current[end])
            @test maximum(abs, charge(model, t[end])) < 1.0e-9
            @test Δ("H+") ≈ Δ("OH-") rtol = 1.0e-9
            if reactions === nothing
                rtol = haskey(electric, :potential) ? 1.0e-3 : 1.0e-9        # trapezoidal rule
                @test Δ("H+") ≈ abs(trapezoidal(t, current)) / SimEK.FARADAY rtol = rtol
            end
            anode, cathode = current[end] > 0 ? (1, length(x)) : (length(x), 1)
            c_H, c_OH = concentration(model, "H+", t[end]), concentration(model, "OH-", t[end])
            @test c_H[anode] > 1 && c_OH[cathode] > 1
        end
    end

    @testset "Without electrolysis" begin
        # A uniform composition remains uniform, and the current follows from Ohm's law
        for reactions in dissociation, electric in electric_conditions
            left = Electrode(; electric..., electrolysis=false)
            right = Electrode(; potential=0.0, electrolysis=false)
            uniform = column(left, right; initial=nacl(10.0), reactions)
            run!(uniform, [1200.0])
            @test all(≈(10; rtol=1.0e-10), concentration(uniform, "Na+", 1200.0))
            σ = conductivity([10.0, 10.0, 1.0e-4, 1.0e-4], [s.z for s in species], [0.2 * s.D for s in species])
            @test current_density(uniform, 1200.0) ≈ fill(σ * voltage(uniform, 1200.0) / 0.02, 20)
        end

        # Column with HCl in one half and NaCl in the other. The flux of each species across the surfaces
        # is s i / F, with s = z D c / Σ z² D c at the node of the electrode, and the pore water remains
        # electroneutral.
        left, right = (Electrode(; potential, electrolysis=false) for potential in (0.5, 0.0))
        model = Model1D(
            layered_grid(x, :acid => (0.0, 0.02), :salt => (0.01, 0.02));
            species,
            initial=(acid=Dict("H+" => 10.0, "Cl-" => 10.0), salt=nacl(10.0)),
            medium,
            boundaries=(; left, right),
        )
        t = collect(0.0:20.0:1200.0)
        run!(model, t[2:end])
        factor(name, k, t) = begin
            terms = [s.z * s.D * concentration(model, s.name, t)[k] for s in species]
            return terms[findfirst(==(name), names)] / sum(terms .* [s.z for s in species])
        end
        for name in ("Na+", "Cl-")
            flux = [current_density(model, tk)[1] * (factor(name, 1, tk) - factor(name, 21, tk)) for tk in t]
            Δ = amount(model, name, t[end]) - amount(model, name, 0.0)
            @test abs(Δ) > 0.01 * amount(model, name, 0.0)
            @test Δ ≈ trapezoidal(t, flux) / SimEK.FARADAY rtol = 1.0e-2
        end
        @test maximum(abs, charge(model, t[end])) < 1.0e-9
    end

    @testset "Two dimensions" begin
        # A strip between two electrodes reduces to the one-dimensional model
        strip = Geometry2D()
        add_domain!(strip, :sand, Rectangle(; width=0.02, height=0.01))
        add_domain!(strip, :lens, Rectangle(; width=0.005, height=0.01, position=(0.005, 0.0)))
        grid = mesh(strip; h=(0.001, 0.005))
        t = 1200.0
        for electrolysis in (true, false), reactions in dissociation, electric in electric_conditions[1:2]
            left, right = Electrode(; electric..., electrolysis), Electrode(; potential=0.0, electrolysis)
            boundaries = (; left, right)
            model1d = column(left, right; reactions)
            model2d = Model2D(grid; species, initial=(sand=nacl(10.0), lens=nacl(20.0)), medium, boundaries, reactions)
            run!(model1d, [t])
            run!(model2d, [t])
            at = [(xk, 0.005) for xk in coordinates(model1d)]
            for name in names
                @test concentration(model2d, name, t; at) ≈ concentration(model1d, name, t) rtol = 1.0e-3 atol = 1.0e-6
            end
            @test electric_potential(model2d, t; at) ≈ electric_potential(model1d, t) rtol = 1.0e-3
        end

        # Closed section with two embedded electrodes. With electrolysis, the amounts of Na+ and Cl- are
        # conserved, and H+ and OH- are produced at the rate of the total current. The potential of the
        # electrode with an applied current is uniform, whereas the composition along its surface varies.
        section = Geometry2D()
        add_domain!(section, Rectangle(; width=0.05, height=0.03))
        add_boundary!(section, :anode, Rectangle(; width=0.01, height=0.005, position=(0.005, 0.005)))
        add_boundary!(section, :cathode, Rectangle(; width=0.01, height=0.005, position=(0.035, 0.005)))
        grid = mesh(section; h=0.0025)
        embedded(electric; electrolysis, reactions=nothing) = Model2D(
            grid;
            species,
            initial=nacl(10.0),
            medium,
            boundaries=(anode=Electrode(; electric..., electrolysis), cathode=Electrode(; potential=0.0, electrolysis)),
            reactions,
        )
        t = 300.0
        model = embedded((; current_density=i); electrolysis=true)
        run!(model, [t])
        Δ(name) = amount(model, name, t) - amount(model, name, 0.0)
        @test maximum(name -> abs(Δ(name)) / amount(model, name, 0.0), ("Na+", "Cl-")) < 1.0e-12
        @test Δ("H+") ≈ Δ("OH-") rtol = 1.0e-9
        @test Δ("H+") ≈ i * 0.03 * t / SimEK.FARADAY rtol = 1.0e-9          # perimeter of the anode: 0.03 m
        nodes = SimEK._boundary_nodes(grid.grid, findfirst(==(:anode), grid.boundaries))
        spread(values) = maximum(values[nodes]) - minimum(values[nodes])
        @test spread(electric_potential(model, t)) < 1.0e-10
        @test spread(concentration(model, "H+", t)) > 0.1

        # The iterative linear solver gives the same result as the direct solver
        for electrolysis in (true, false), reactions in dissociation
            direct, iterative = (embedded((; potential=0.5); electrolysis, reactions) for _ in 1:2)
            run!(direct, [t]; solver=:FBDF)
            run!(iterative, [t]; solver=:FBDF, linear_solver=:iterative)
            for name in names
                @test concentration(iterative, name, t) ≈ concentration(direct, name, t) rtol = 1.0e-3
            end
        end
    end

    @testset "Jacobian" begin
        # The Jacobian agrees with central differences of the right-hand side, for both directions of the
        # current and for the three formulations of the potential
        strip = Geometry2D()
        add_domain!(strip, Rectangle(; width=0.02, height=0.01))
        for potential in (Electroneutrality(), Poisson(), Laplace()),
            electric in electric_conditions, dimension in (1, 2), reactions in dissociation,
            electrolysis in (true, false)

            haskey(electric, :current_density) && !(potential isa Electroneutrality) && continue
            model = (dimension == 1 ? Model1D : Model2D)(
                dimension == 1 ? column_grid(range(0, 0.02; length=6)) : mesh(strip; h=0.005);
                species,
                initial=nacl(10.0),
                boundaries=(
                    left=Electrode(; electric..., electrolysis), right=Electrode(; potential=0.0, electrolysis)
                ),
                potential,
                reactions,
            )
            @test jacobian_agrees(model)
        end
    end

    @testset "Input checks" begin
        anode, cathode = Electrode(; potential=1.0), Electrode(; potential=0.0)
        @test_throws "Electrode" Electrode()
        @test_throws "Electrode" Electrode(; potential=1.0, current_density=1.0)
        # H+ and OH- are required only with electrolysis, which is disabled by default
        without_water_ions = (; species=species[1:2], initial=Dict("Na+" => 1.0, "Cl-" => 1.0))
        @test column(anode, cathode; without_water_ions...) isa Model1D
        @test_throws "H+ and OH-" column(Electrode(; potential=1.0, electrolysis=true), cathode; without_water_ions...)
        @test_throws "Electroneutrality" column(Electrode(; current_density=i), cathode; potential=Poisson())
        @test_throws "fixed potential" column(Electrode(; current_density=i), NoFlux())
        @test_throws "steady state" steady_state!(column(anode, cathode))
        strip = Geometry2D()
        add_domain!(strip, Rectangle(; width=0.02, height=0.01))
        in_contact(top) = Model2D(mesh(strip; h=0.005); species, initial=nacl(1.0), boundaries=(; left=anode, top))
        for other in (cathode, Reservoir(nacl(1.0); potential=0.0), Reservoir(nacl(1.0); current_density=0.0))
            @test_throws "in contact" in_contact(other)
        end
        @test in_contact(Outflow()) isa Model2D
        @test_throws "steady state" steady_state!(in_contact(NoFlux()))
    end

    database = phreeqc_database()
    if database === nothing
        @test_skip false
    else
        @testset "Geochemical reactions" begin
            # The pore water at the electrodes reacts: the calcite at the anode neutralises the H+ produced
            # there. The amounts of Na and Cl are conserved.
            input = """
            SOLUTION 1
                pH 7 charge
                Na 10
                Cl 10
            EQUILIBRIUM_PHASES 1
                Calcite 0 0.1
            SELECTED_OUTPUT 1
                -reset false
                -pH true
            END
            """
            coupled(initial) = Model1D(
                column_grid(x);
                initial,
                medium,
                boundaries=(
                    left=Electrode(; current_density=i, electrolysis=true),
                    right=Electrode(; potential=0.0, electrolysis=true),
                ),
                reactions=PhreeqcRM(; database, input),
            )
            t = 600.0
            pH = map(((solution=1,), (solution=1, equilibrium_phases=1))) do initial
                model = coupled(initial)
                run!(model, [t]; coupling_step=60.0)
                for element in ("Na", "Cl")
                    total(t) = sum(amount(model, s.name, t) for s in model.species if occursin(element, s.name))
                    @test total(t) ≈ total(0.0) rtol = 1.0e-8
                end
                @test all(current_density(model, t) .≈ i)
                return selected_output(model, t)["pH"]
            end
            @test pH[1][1] < 4 && pH[1][end] > 10
            @test pH[2][1] > 6
        end
    end
end
