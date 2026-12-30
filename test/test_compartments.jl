# Tests of the electrode compartments in one and two dimensions: mass balances, electrolysis, supply
# of a solution, with and without geochemical reactions.

using Test
using SimEK
@isdefined(column_grid) || include("helpers.jl")

const WATER_SPECIES = [
    Species("Na+", 1, 1.33e-9), Species("Cl-", -1, 2.03e-9), Species("H+", 1, 9.31e-9), Species("OH-", -1, 5.27e-9)
]

@testset "Electrode compartments" begin
    nacl = Dict("Na+" => 10.0, "Cl-" => 10.0)
    i = 10.0   # A/m², applied at the left boundary (anode)
    column(left, right; area=1.0e-3, species=WATER_SPECIES, electroosmotic_permeability=0.0) = Model1D(
        column_grid(range(0, 0.02; length=21); area);
        species,
        initial=nacl,
        medium=PorousMedium(; porosity=0.4, tortuosity=0.5, electroosmotic_permeability),
        boundaries=(left=left, right=right),
        potential=Electroneutrality(),
    )

    @testset "Mass balances" begin
        # Closed compartments: Na+ and Cl- are conserved, and electrolysis adds i t / F of
        # H+ (anode) and of OH- (cathode); the compartments remain electroneutral
        model = column(
            Compartment(nacl; volume=1.0e-4, current_density=i), Compartment(nacl; volume=1.0e-4, potential=0.0)
        )
        run!(model, [600.0, 1800.0])
        for t in (600.0, 1800.0)
            Δ(name) = amount(model, name, t) - amount(model, name, 0.0)
            @test abs(Δ("Na+")) < 1.0e-12 * amount(model, "Na+", 0.0)
            @test abs(Δ("Cl-")) < 1.0e-12 * amount(model, "Cl-", 0.0)
            @test Δ("H+") ≈ i * t / FARADAY rtol = 1.0e-10
            @test Δ("OH-") ≈ i * t / FARADAY rtol = 1.0e-10
            c = [concentration(model, s.name, t) for s in WATER_SPECIES]
            charge = c[1] .- c[2] .+ c[3] .- c[4]
            @test abs(charge[1]) < 1.0e-10 && abs(charge[end]) < 1.0e-10
            @test all(current_density(model, t) .≈ i)
        end
        # H+ accumulates in the anode compartment, OH- in the cathode compartment
        @test concentration(model, "H+", 1800.0)[1] > 0.1 * i * 1800.0 / FARADAY / (1.0e-4 / 1.0e-3)
        @test concentration(model, "OH-", 1800.0)[end] > concentration(model, "OH-", 1800.0)[1]

        # Current applied at the cathode (negative current density at the right boundary):
        # OH- is produced at the right boundary
        cathode = column(Reservoir(nacl; potential=0.0), Compartment(nacl; volume=1.0e-4, current_density=-i))
        run!(cathode, [600.0])
        @test amount(cathode, "OH-", 600.0) - amount(cathode, "OH-", 0.0) > 0.5 * i * 600.0 / FARADAY

        # Flushing with deionised water removes Na+ from the system
        flushed = column(
            Compartment(nacl; volume=1.0e-4, flow=1.0e-7, current_density=i),
            Compartment(nacl; volume=1.0e-4, flow=1.0e-7, potential=0.0),
        )
        run!(flushed, [600.0])
        @test amount(flushed, "Na+", 600.0) < amount(flushed, "Na+", 0.0)

        # Electroosmosis from the anode to the cathode: the cathode compartment overflows,
        # and Na+ leaves the system at the rate q c(L); the water flux follows the voltage
        k_eo = 1.0e-8
        eo = column(
            Compartment(nacl; volume=1.0e-4, current_density=i),
            Compartment(nacl; volume=1.0e-4, potential=0.0);
            electroosmotic_permeability=k_eo,
        )
        t = collect(0.0:60.0:1800.0)
        run!(solve_flow!(eo), t[2:end])
        q = [electroosmotic_flow(eo, tk) for tk in t]
        @test q ≈ [k_eo * voltage(eo, tk) / 0.02 for tk in t]
        @test all(q .> 0)
        outflow = q .* [concentration(eo, "Na+", tk)[end] for tk in t]
        removed = sum((outflow[1:(end - 1)] .+ outflow[2:end]) ./ 2 .* diff(t))   # trapezoidal rule
        @test amount(eo, "Na+", 0.0) - amount(eo, "Na+", t[end]) ≈ removed rtol = 1.0e-2
        @test all(current_density(eo, t[end]) .≈ i)
    end

    @testset "Voltage control" begin
        # Closed compartments under a fixed voltage: the electrolysis rate follows from the
        # computed current, so that the compartments remain electroneutral; H+ is produced at
        # the anode and OH- at the cathode, both at the rate i / F
        U = 2.0
        # No message is shown when the model is created
        model = @test_logs column(
            Compartment(nacl; volume=1.0e-4, potential=U), Compartment(nacl; volume=1.0e-4, potential=0.0)
        )
        t = collect(0.0:60.0:1800.0)
        run!(model, t[2:end])
        Δ(name) = amount(model, name, t[end]) - amount(model, name, 0.0)
        @test abs(Δ("Na+")) < 1.0e-12 * amount(model, "Na+", 0.0)
        @test abs(Δ("Cl-")) < 1.0e-12 * amount(model, "Cl-", 0.0)
        current = [current_density(model, tk)[1] for tk in t]
        @test all(current .> 0)
        @test all(current_density(model, t[end]) .≈ current[end])
        charge = sum((current[1:(end - 1)] .+ current[2:end]) ./ 2 .* diff(t)) / FARADAY   # trapezoidal rule
        @test Δ("H+") ≈ Δ("OH-") rtol = 1.0e-10
        @test Δ("H+") ≈ charge rtol = 1.0e-3
        for tk in t
            c = [concentration(model, s.name, tk) for s in WATER_SPECIES]
            imbalance = c[1] .- c[2] .+ c[3] .- c[4]
            @test abs(imbalance[1]) < 1.0e-10 && abs(imbalance[end]) < 1.0e-10
        end
        @test concentration(model, "H+", t[end])[1] > concentration(model, "H+", t[end])[end]
        @test concentration(model, "OH-", t[end])[end] > concentration(model, "OH-", t[end])[1]

        # Reversed polarity: the left electrode is the cathode
        reversed = column(
            Compartment(nacl; volume=1.0e-4, potential=0.0), Compartment(nacl; volume=1.0e-4, potential=U)
        )
        run!(reversed, [600.0])
        @test concentration(reversed, "OH-", 600.0)[1] > concentration(reversed, "OH-", 600.0)[end]
        @test concentration(reversed, "H+", 600.0)[end] > concentration(reversed, "H+", 600.0)[1]
    end

    @testset "Supplied solution" begin
        # Without current, the composition of a column in contact with a flushed compartment tends to
        # that of the supplied solution
        supply = Dict("Na+" => 5.0, "Cl-" => 5.0)
        flushed = column(Compartment(nacl; volume=1.0e-4, flow=1.0e-7, supply, current_density=0.0), NoFlux())
        run!(flushed, [1.0e8])
        for (name, value) in ("Na+" => 5.0, "Cl-" => 5.0)
            @test concentration(flushed, name, 1.0e8) ≈ fill(value, 21) rtol = 1.0e-6
        end

        # Hydrochloric acid supplied to the cathode compartment neutralises the OH- produced by
        # electrolysis. The water dissociation conserves the difference between the amounts of H+ and
        # OH-, to which the two electrodes add i t / F and -i t / F, the supply Q c t, and the outflow
        # the difference between the concentrations in the compartment
        Q, c_acid, A = 1.0e-8, 15.0, 1.0e-3
        acid = Dict("H+" => c_acid, "Cl-" => c_acid)
        cathode(; kwargs...) = Model1D(
            column_grid(range(0, 0.02; length=21); area=A);
            species=WATER_SPECIES,
            initial=nacl,
            medium=PorousMedium(; porosity=0.4, tortuosity=0.5),
            boundaries=(
                left=Compartment(nacl; volume=1.0e-5, current_density=1.0),
                right=Compartment(nacl; volume=1.0e-5, flow=Q, potential=0.0, kwargs...),
            ),
            reactions=[WaterDissociation()],
        )
        t = collect(0.0:20.0:2000.0)
        acidified, alkaline = run!(cathode(; supply=acid), t[2:end]), run!(cathode(), t[2:end])
        excess(t) = amount(acidified, "H+", t) - amount(acidified, "OH-", t)
        outflow = [concentration(acidified, "H+", tk)[end] - concentration(acidified, "OH-", tk)[end] for tk in t]
        removed = Q / A * sum((outflow[1:(end - 1)] .+ outflow[2:end]) ./ 2 .* diff(t))   # trapezoidal rule
        @test excess(t[end]) - excess(0.0) ≈ Q / A * c_acid * t[end] - removed rtol = 1.0e-3
        @test concentration(acidified, "H+", t[end])[end] > 1000 * concentration(acidified, "OH-", t[end])[end]
        @test concentration(alkaline, "OH-", t[end])[end] > 1000 * concentration(alkaline, "H+", t[end])[end]

        # A compartment from which water flows into the column is refilled with the supplied solution
        refilled = Model1D(
            column_grid(range(0, 0.02; length=21); area=A);
            species=WATER_SPECIES[1:2],
            initial=nacl,
            medium=PorousMedium(; hydraulic_conductivity=1.0e-5),
            boundaries=(
                left=Compartment(nacl; volume=1.0e-5, supply=nacl, current_density=0.0, head=0.02), right=Outflow()
            ),
        )
        run!(refilled, [1.0e4])
        @test concentration(refilled, "Na+", 1.0e4) ≈ fill(10.0, 21) rtol = 1.0e-8
    end

    @testset "Two dimensions" begin
        water = [WATER_SPECIES; Species("NO3-", -1, 1.90e-9)]
        background, tracer = Dict("Na+" => 1.0, "Cl-" => 1.0), Dict("Na+" => 5.0, "NO3-" => 5.0)
        medium = PorousMedium(;
            porosity=0.4,
            tortuosity=0.5,
            hydraulic_conductivity=1.0e-6,
            electroosmotic_permeability=2.0e-9,
            dispersion=Dispersivity(; longitudinal=1.0e-3, transverse=1.0e-4),
        )
        spread(values) = maximum(values) - minimum(values)

        # A strip between two compartments reduces to the one-dimensional model, under voltage and
        # current control, with a supplied solution, and with or without Darcy and electroosmotic flow
        strip = Geometry2D(; thickness=0.1)
        add_domain!(strip, Rectangle(; width=0.02, height=0.01))
        t = 2000.0
        for (head, electric) in
            ((0.005, (; potential=2.0)), (0.005, (; current_density=1.0)), (nothing, (; potential=2.0)))
            boundaries = (
                left=Compartment(nacl; volume=1.0e-5, flow=1.0e-9, supply=tracer, head, electric...),
                right=Compartment(nacl; volume=2.0e-5, potential=0.0),
            )
            model1d = Model1D(
                column_grid(range(0, 0.02; length=21); area=1.0e-3);
                species=water,
                initial=background,
                medium,
                boundaries,
            )
            model2d = Model2D(mesh(strip; h=(0.001, 0.005)); species=water, initial=background, medium, boundaries)
            run!(model1d, [t])
            run!(model2d, [t])
            at = [(x, 0.005) for x in coordinates(model1d)]
            for s in water
                @test concentration(model2d, s.name, t; at) ≈ concentration(model1d, s.name, t) rtol = 1.0e-4 atol =
                    1.0e-6
                @test amount(model2d, s.name, t) ≈ 0.01 * amount(model1d, s.name, t) rtol = 1.0e-4 atol = 1.0e-9
            end
            @test electric_potential(model2d, t; at) ≈ electric_potential(model1d, t) rtol = 1.0e-4
        end

        # Closed section with two wells, without water flow. The nodes of each well share one
        # composition, which remains electroneutral; H+ and OH- are produced at the same rate, and the
        # amounts of the other species are conserved
        r = 0.004
        section = Geometry2D(; thickness=0.1)
        add_domain!(section, Rectangle(; width=0.1, height=0.05))
        add_boundary!(section, :anode, Circle2D(; radius=r, position=(0.03, 0.025)))
        add_boundary!(section, :cathode, Circle2D(; radius=r, position=(0.07, 0.025)))
        grid = mesh(section; h_min=0.001, h_max=0.01, growth=2.0)
        wells(anode, cathode; species=WATER_SPECIES, medium=PorousMedium(; porosity=0.4, tortuosity=0.5), kwargs...) =
            Model2D(grid; species, initial=background, medium, boundaries=(; anode, cathode, kwargs...))
        voltage_control = wells(
            Compartment(nacl; volume=2.0e-5, potential=2.0), Compartment(nacl; volume=2.0e-5, potential=0.0)
        )
        i_anode = 2.0
        current_control = wells(
            Compartment(nacl; volume=2.0e-5, current_density=i_anode), Compartment(nacl; volume=2.0e-5, potential=0.0)
        )
        for model in (voltage_control, current_control)
            run!(model, [600.0, 1800.0])
            anode, cathode = (model.problem.data.compartments[j] for j in 5:6)
            c = reduce(hcat, [concentration(model, s.name, 1800.0) for s in WATER_SPECIES])
            for nodes in (anode, cathode)
                @test length(nodes) >= 24
                @test all(spread(c[nodes, s]) < 1.0e-10 for s in 1:4)
                @test abs(c[nodes[1], 1] - c[nodes[1], 2] + c[nodes[1], 3] - c[nodes[1], 4]) < 1.0e-9
            end
            Δ(name) = amount(model, name, 1800.0) - amount(model, name, 0.0)
            @test abs(Δ("Na+")) < 1.0e-10 * amount(model, "Na+", 0.0)
            @test abs(Δ("Cl-")) < 1.0e-10 * amount(model, "Cl-", 0.0)
            @test Δ("H+") ≈ Δ("OH-") rtol = 1.0e-9
            @test Δ("H+") > 0 && c[anode[1], 3] > c[cathode[1], 3] && c[cathode[1], 4] > c[anode[1], 4]
        end
        # Production by the applied current i A = i (perimeter) (thickness), per unit thickness
        perimeter = sum(SimEK._boundary_lengths(grid.grid, 6)[5, :])
        @test perimeter ≈ 2π * r rtol = 1.0e-2
        produced = amount(current_control, "H+", 1800.0) - amount(current_control, "H+", 0.0)
        @test produced ≈ i_anode * perimeter * 1800.0 / FARADAY rtol = 1.0e-10

        # Without current, a uniform composition remains uniform where groundwater flows through the
        # wells. Water flows from the first well, which is refilled with the supplied solution, and
        # into the second one, which overflows
        idle(head) = Compartment(background; volume=2.0e-5, supply=background, current_density=0.0, head)
        model = wells(
            idle(0.018),
            idle(0.002);
            species=WATER_SPECIES[1:2],
            medium,
            left=Inflow(background; head=0.02),
            right=Outflow(),
        )
        run!(model, [1.0e4])
        flows = sum(model.flow.boundary_flux .* model.flow.boundary_length; dims=2)     # out of the model
        @test flows[5] < 0 < flows[6]
        @test concentration(model, "Na+", 1.0e4) ≈ ones(size(coordinates(model), 2)) rtol = 1.0e-9

        # The boundaries of a compartment cannot be in contact with a reservoir or a compartment
        compartment = Compartment(nacl; volume=1.0e-5, potential=0.0)
        in_contact(b) = Model2D(
            mesh(strip; h=(0.001, 0.005)); species=WATER_SPECIES, initial=nacl, boundaries=(left=compartment, top=b)
        )
        @test_throws "in contact" in_contact(compartment)
        @test_throws "in contact" in_contact(Reservoir(nacl; potential=0.0))
        @test in_contact(NoFlux()) isa Model2D
        @test_throws "steady state" steady_state!(in_contact(NoFlux()))
        @test_throws "not electroneutral" in_contact(Inflow(Dict("Na+" => 1.0); water_flux=0.0))
    end

    @testset "Jacobian" begin
        # The Jacobian of the compartments agrees with central differences of the right-hand side, for
        # both directions of the current, for the three formulations of the potential and for an applied current
        strip = Geometry2D(; thickness=0.1)
        add_domain!(strip, Rectangle(; width=0.02, height=0.01))
        for potential in (Electroneutrality(), Poisson(), Laplace()),
            electric in ((; potential=0.5), (; potential=-0.5), (; current_density=1.0)), dimension in (1, 2),
            reactions in (nothing, [WaterDissociation()])

            haskey(electric, :current_density) && !(potential isa Electroneutrality) && continue
            grid = dimension == 1 ? column_grid(range(0, 0.02; length=6); area=1.0e-3) : mesh(strip; h=0.005)
            model = (dimension == 1 ? Model1D : Model2D)(
                grid;
                species=WATER_SPECIES,
                initial=nacl,
                medium=PorousMedium(; hydraulic_conductivity=1.0e-6),
                boundaries=(
                    left=Compartment(nacl; volume=1.0e-6, flow=1.0e-8, supply=nacl, electric..., head=0.01),
                    right=Compartment(nacl; volume=1.0e-6, potential=0.0),
                ),
                potential,
                reactions,
            )
            solve_flow!(model)
            u = copy(model.state)
            u[1:(end - 1), :] .+= 1 .+ 0.1 .* sin.((1:(size(u, 1) - 1)) .+ 7 .* (1:size(u, 2))')   # perturbed state
            state, f = SimEK.ode_function(model.problem, u, 0.0)
            u = vec(u)
            fixed = falses(size(model.state))               # specified potentials (penalty terms)
            data = model.problem.data
            foreach(nodes -> fixed[end, nodes] .= true, data.compartments[data.fixed_potential])
            direction = [fixed[k] ? 0.0 : cos(3.0k) for k in eachindex(u)]
            direction[5:5:end] .*= 0.01
            J = copy(f.jac_prototype)
            f.jac(J, u, state, 0.0)
            δ, r₊, r₋ = 1.0e-5, similar(u), similar(u)
            f.f(r₊, u .+ δ .* direction, state, 0.0)
            f.f(r₋, u .- δ .* direction, state, 0.0)
            @test J * direction ≈ (r₊ .- r₋) ./ 2δ rtol = 1.0e-6
        end
    end

    @testset "Input checks" begin
        compartment = Compartment(nacl; volume=1.0e-4, current_density=i)
        reservoir = Reservoir(nacl; potential=0.0)
        @test_throws ArgumentError column(compartment, reservoir; area=nothing)              # area required
        @test_throws ArgumentError column(                                                   # voltage control:
            Compartment(nacl; volume=1.0e-4, potential=1.0),
            reservoir;
            species=WATER_SPECIES[1:3],   # H+ and OH- required
        )
        @test_throws ArgumentError Compartment(nacl; volume=0.0, current_density=i)
        @test_throws ArgumentError Compartment(nacl; volume=1.0e-4, flow=-1.0, current_density=i)
        @test_throws ArgumentError Compartment(nacl; volume=1.0e-4)                          # no electric condition
        @test_throws "supply" Compartment(nacl; volume=1.0e-4, supply=(solution=1,), current_density=i)
        @test_throws "supply" Compartment(; initial=(solution=1,), volume=1.0e-4, supply=nacl, current_density=i)
        unbalanced = Compartment(nacl; volume=1.0e-4, supply=Dict("H+" => 1.0), current_density=i)
        @test_throws "supply at the boundary" column(unbalanced, reservoir)                  # not electroneutral
        @test_throws ArgumentError column(compartment, reservoir; species=WATER_SPECIES[[1, 2, 4]])   # no H+
    end

    lib = phreeqcrm_library()
    if lib === nothing
        @test_skip false
    else
        @testset "Compartments with geochemical reactions" begin
            database = get(ENV, "SIMEK_PHREEQC_DATABASE", joinpath(dirname(dirname(lib)), "database", "phreeqc.dat"))
            # Calcite in the column; the catholyte (NaNO3) is kept at pH 3 by addition of HNO3.
            # Without nitrate in the solution, PHREEQC does not converge on the amount of HNO3.
            input = """
            PHASES
            Fix_H+
                H+ = H+
                log_k 0
            SOLUTION 1
                pH 7 charge
                Na 10
                Cl 10
            EQUILIBRIUM_PHASES 1
                Calcite 0 0.1
            SOLUTION 2
                pH 7 charge
                Na 1
                N(5) 1
            EQUILIBRIUM_PHASES 2
                Fix_H+ -3 HNO3 10
            SELECTED_OUTPUT 1
                -reset false
                -pH true
            END
            """
            model = Model1D(
                column_grid(range(0, 0.02; length=21); area=1.0e-3);
                initial=(solution=1, equilibrium_phases=1),
                medium=PorousMedium(; porosity=0.4, tortuosity=0.5),
                boundaries=(
                    left=Compartment(; initial=(solution=2,), volume=1.0e-4, current_density=i),
                    right=Compartment(; initial=(solution=2, equilibrium_phases=2), volume=1.0e-4, potential=0.0),
                ),
                reactions=PhreeqcRM(; database, input),
                potential=Electroneutrality(),
            )
            @test abs(selected_output(model, 0.0)["pH"][end] - 3) < 1.0e-6   # initial catholyte
            run!(model, [300.0]; coupling_step=60.0)
            pH = selected_output(model, 300.0)["pH"]
            @test pH[1] < 4                                     # acidified anolyte
            @test abs(pH[end] - 3) < 1.0e-6                     # catholyte at pH 3
            # Nitric acid is added to neutralise the OH- produced at the cathode
            stoichiometry = ("NO3-" => 1, "NO2-" => 1, "N2" => 2, "NH3" => 1, "NH4+" => 1)
            nitrogen(t) = sum(k * amount(model, s, t) for (s, k) in stoichiometry)
            @test nitrogen(300.0) > nitrogen(0.0)
            # Cl is conserved (Rodas5P conserves the amounts to round-off)
            cl(t) = amount(model, "Cl-", t) + amount(model, "HCl", t)
            @test cl(300.0) ≈ cl(0.0) rtol = 1.0e-9
            @test all(current_density(model, 300.0) .≈ i)

            # Supply of a PHREEQC solution, without current: the amount of bromide added is that of the
            # supplied solution, less that in the outflow
            Q, A = 1.0e-7, 1.0e-3
            input = """
            SOLUTION 1
                pH 7 charge
                Na 10
                Cl 10
            SOLUTION 3
                pH 7 charge
                K 5
                Br 5
            END
            """
            model = Model1D(
                column_grid(range(0, 0.02; length=21); area=A);
                initial=(solution=1,),
                medium=PorousMedium(; porosity=0.4, tortuosity=0.5),
                boundaries=(
                    left=Compartment(;
                        initial=(solution=1,), volume=1.0e-4, flow=Q, supply=(solution=3,), current_density=0.0
                    ),
                ),
                reactions=PhreeqcRM(; database, input),
            )
            t = collect(0.0:60.0:300.0)
            run!(model, t[2:end]; coupling_step=60.0)
            c_supply = model.boundaries[1].supply["Br-"]
            @test c_supply ≈ 5 rtol = 1.0e-2
            c = [concentration(model, "Br-", tk)[1] for tk in t]
            outflow = Q / A * sum((c[1:(end - 1)] .+ c[2:end]) ./ 2 .* diff(t))      # trapezoidal rule
            @test amount(model, "Br-", 300.0) ≈ Q / A * c_supply * 300.0 - outflow rtol = 1.0e-3
        end
    end
end
