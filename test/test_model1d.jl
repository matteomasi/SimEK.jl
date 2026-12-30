# Unit tests of the one-dimensional model on a small grid. Complete simulations compared with
# analytical solutions are in the examples/ folder.

using Test
using SimEK
@isdefined(column_grid) || include("helpers.jl")

const SPECIES = [Species("Na+", 1, 1.33e-9), Species("Cl-", -1, 2.03e-9), Species("OH-", -1, 5.27e-9)]

# NaCl in the column; NaOH (no Cl-) in the left reservoir at 1 V; NaCl in the right reservoir.
# The Poisson formulation is used unless another one is given.
function small_model(;
    potential=Poisson(), left=Reservoir(Dict("Na+" => 10.0, "OH-" => 10.0); potential=1.0), medium=PorousMedium()
)
    return Model1D(
        column_grid(range(0, 0.01; length=21));
        species=SPECIES,
        initial=Dict("Na+" => 10.0, "Cl-" => 10.0),
        medium,
        boundaries=(left=left, right=Reservoir(Dict("Na+" => 100.0, "Cl-" => 100.0); potential=0.0)),
        potential,
    )
end

@testset "Species" begin
    # The diffusion coefficient can be changed and is checked as in the constructor; the name
    # and the charge number are constant
    na = Species("Na+", 1, 1.33e-9)
    na.D = 1.2e-9
    @test na.D == 1.2e-9
    na.D = 0
    @test na.D === 0.0
    @test_throws ArgumentError (na.D = -1.0e-9)
    @test_throws ArgumentError Species("Na+", 1, -1.0e-9)
    @test_throws ArgumentError Species("", 1, 1.0e-9)
    @test_throws ErrorException (na.z = 2)
    @test_throws ErrorException (na.name = "K+")
    # Species are compared by their values
    @test Species("Na+", 1, 1.0e-9) == Species("Na+", 1, 1.0e-9)
    @test hash(Species("Na+", 1, 1.0e-9)) == hash(Species("Na+", 1, 1.0e-9))
    @test Species("Na+", 1, 1.0e-9) != Species("Na+", 1, 2.0e-9)
    @test copy(na) == na && copy(na) !== na
    # A model stores a copy of its species: a later change does not affect the model
    species = [Species("Na+", 1, 1.33e-9), Species("Cl-", -1, 2.03e-9)]
    nacl = Dict("Na+" => 1.0, "Cl-" => 1.0)
    model = Model1D(
        column_grid(range(0, 0.01; length=11));
        species,
        initial=nacl,
        boundaries=(left=Reservoir(nacl; potential=1.0), right=Reservoir(nacl; potential=0.0)),
    )
    @test model.species == species
    species[1].D = 1.0e-10
    @test model.species[1].D == 1.33e-9
end

@testset "Model1D" begin
    model = small_model()
    @test coordinates(model) == collect(range(0, 0.01; length=21))
    @test output_times(model) == [0.0]
    @test concentration(model, "Na+", 0.0)[2] == 10.0
    @test electric_potential(model, 0.0) ≈ range(1.0, 0.0; length=21)
    @test debye_ratio(model) < 1.0e-4
    @test_throws ArgumentError concentration(model, "K+", 0.0)
    @test_throws ArgumentError concentration(model, "Na+", 5.0)

    # Output times are sorted; repeated calls continue from the last state
    run!(model, [100.0, 10.0])
    run!(model, [1000.0])
    @test output_times(model) == [0.0, 10.0, 100.0, 1000.0]
    @test_throws ArgumentError run!(model, [500.0])
    @test_throws ArgumentError run!(model, [2000.0]; solver=:RK4)   # unknown solver

    na, cl, oh = (concentration(model, name, 1000.0) for name in ("Na+", "Cl-", "OH-"))
    # Electroneutrality: the Debye length (nm) is much smaller than the grid spacing (0.5 mm)
    @test maximum(abs.(na .- cl .- oh) ./ na) < 1.0e-8
    # Cl- is depleted at the left boundary: concentrations remain non-negative up to the
    # absolute tolerance of the time integration (1e-6 of the largest concentration)
    @test minimum(cl) >= -1.0e-6 * 100
    # The solution does not depend on the permittivity (εr = 1 versus water)
    vacuum = small_model(; medium=PorousMedium(; relative_permittivity=1.0))
    run!(vacuum, [1000.0])
    @test concentration(vacuum, "Na+", 1000.0) ≈ na rtol = 1.0e-3
    # Both time integration methods give the same solution within their tolerance
    fbdf = small_model()
    run!(fbdf, [1000.0]; solver=:FBDF)
    @test concentration(fbdf, "Na+", 1000.0) ≈ na rtol = 1.0e-3
end

@testset "Formulations of the potential equation" begin
    poisson = small_model()
    run!(poisson, [1000.0])

    # Electroneutrality: limit of the Poisson formulation for vanishing Debye length
    cc = small_model(; potential=Electroneutrality())
    run!(cc, [1000.0])
    na, cl, oh = (concentration(cc, name, 1000.0) for name in ("Na+", "Cl-", "OH-"))
    @test maximum(abs.(na .- cl .- oh) ./ na) < 1.0e-12
    @test na ≈ concentration(poisson, "Na+", 1000.0) rtol = 1.0e-6
    @test electric_potential(cc, 1000.0) ≈ electric_potential(poisson, 1000.0) atol = 1.0e-6
    # The current density is uniform (∇·i = 0), at all output times
    for t in (0.0, 1000.0)
        i = current_density(cc, t)
        @test length(i) == length(coordinates(cc)) - 1
        @test all(i .≈ i[1])
    end
    @test current_density(cc, 1000.0)[1] ≈ current_density(poisson, 1000.0)[1] rtol = 1.0e-6

    # Laplace equation (uniform conductivity): the potential stays linear, whatever the
    # concentrations
    pf = small_model(; potential=Laplace())
    run!(pf, [1000.0])
    @test electric_potential(pf, 1000.0) ≈ range(1.0, 0.0; length=21) atol = 1.0e-12
    @test voltage(pf, 1000.0) ≈ 1.0
end

@testset "Ohm's law in a uniform electrolyte" begin
    # Uniform NaCl in the column and in both reservoirs: no concentration gradients, so
    # i = σ U / L with the bulk conductivity σ of the medium
    electrolyte = Dict("Na+" => 10.0, "Cl-" => 10.0)
    n, τ, L, U = 0.4, 0.5, 0.01, 0.5
    σ = conductivity([10.0, 10.0], [1, -1], n * τ .* [1.33e-9, 2.03e-9])
    uniform(potential, left) = Model1D(
        column_grid(range(0, L; length=11));
        species=SPECIES,
        initial=electrolyte,
        medium=PorousMedium(; porosity=n, tortuosity=τ),
        boundaries=(left=left, right=Reservoir(electrolyte; potential=0.0)),
        potential,
    )
    for potential in (Poisson(), Electroneutrality())
        model = uniform(potential, Reservoir(electrolyte; potential=U))
        run!(model, [100.0])
        @test all(current_density(model, 100.0) .≈ σ * U / L)
    end
    # Current control: the voltage follows from the applied current density
    model = uniform(Electroneutrality(), Reservoir(electrolyte; current_density=σ * U / L))
    @test voltage(model, 0.0) ≈ U
    run!(model, [100.0])
    @test voltage(model, 100.0) ≈ U
end

@testset "Ohm's law in a layered column" begin
    # Sand column with a layer of clay and two reservoirs at its ends, all containing the
    # same NaCl solution. The transference numbers of the ions do not depend on the medium,
    # so that the fluxes of the ions are uniform and the concentrations remain uniform. The
    # current density is i = U / Σⱼ (ℓⱼ / σⱼ), with the bulk conductivity σⱼ of each layer,
    # and the potential drop across each layer is proportional to its resistance ℓⱼ / σⱼ.
    electrolyte = Dict("Na+" => 10.0, "Cl-" => 10.0)
    U, x = 0.5, collect(range(0, 0.01; length=21))
    sand = PorousMedium(; porosity=0.35, tortuosity=0.6)
    clay = PorousMedium(; porosity=0.5, tortuosity=0.1, relative_permittivity=40.0)
    grid = layered_grid(x, :sand => (0.0, 0.01), :clay => (0.004, 0.006))
    σ(m) = conductivity([10.0, 10.0], [1, -1], m.porosity * m.tortuosity .* [1.33e-9, 2.03e-9])
    i = U / (0.008 / σ(sand) + 0.002 / σ(clay))
    k1, k2 = argmin(abs.(x .- 0.004)), argmin(abs.(x .- 0.006))
    for potential in (Electroneutrality(), Poisson())
        model = Model1D(
            grid;
            species=SPECIES[1:2],
            initial=electrolyte,
            medium=(sand=sand, clay=clay),
            boundaries=(left=Reservoir(electrolyte; potential=U), right=Reservoir(electrolyte; potential=0.0)),
            potential,
        )
        run!(model, [100.0])
        @test current_density(model, 100.0) ≈ fill(i, 20) rtol = 1.0e-6
        φ = electric_potential(model, 100.0)
        @test φ[k1] ≈ U - i * 0.004 / σ(sand) rtol = 1.0e-6
        @test φ[k2] ≈ U - i * (0.004 / σ(sand) + 0.002 / σ(clay)) rtol = 1.0e-6
        @test concentration(model, "Na+", 100.0) ≈ fill(10.0, 21) rtol = 1.0e-6
    end
end

@testset "Current control" begin
    # Current density of the voltage-controlled model at t = 0, applied at the left boundary
    i0 = current_density(small_model(; potential=Electroneutrality()), 0.0)[1]
    model = small_model(;
        potential=Electroneutrality(), left=Reservoir(Dict("Na+" => 10.0, "OH-" => 10.0); current_density=i0)
    )
    @test voltage(model, 0.0) ≈ 1.0
    run!(model, [1000.0])
    @test all(current_density(model, 1000.0) .≈ i0)
    @test electric_potential(model, 1000.0)[end] ≈ 0.0 atol = 1.0e-12
    @test voltage(model, 1000.0) > 0
end

@testset "No applied current" begin
    # MgCl₂ diffuses through a column from the reservoir at one end to the reservoir at the
    # other end, without applied current. With electroneutrality, the zero-current condition
    # gives the diffusion potential of a binary electrolyte,
    # φ(0) − φ(L) = −β (RT/F) ln(c(0)/c(L)), which depends only on the compositions of the
    # reservoirs. The discrete solution converges to it with second order in the grid spacing.
    ions = [Species("Mg+2", 2, 0.705e-9), Species("Cl-", -1, 2.03e-9)]
    mgcl2(c) = Dict("Mg+2" => c, "Cl-" => 2c)
    cL, cR, T = 1.0, 0.1, 298.15
    column(potential; left=Reservoir(mgcl2(cL); current_density=0.0), nodes=41) = Model1D(
        column_grid(range(0, 1.0e-3; length=nodes));
        species=ions,
        initial=mgcl2(cR),
        medium=PorousMedium(; porosity=0.4, tortuosity=0.5),
        boundaries=(left=left, right=Reservoir(mgcl2(cR); potential=0.0)),
        potential,
        temperature=T,
    )
    z, D, ν = [2, -1], [0.705e-9, 2.03e-9], [1, 2]
    β = sum(z .* ν .* D) / sum(z .^ 2 .* ν .* D)
    exact = -β * GAS_CONSTANT * T / FARADAY * log(cL / cR)
    model = column(Electroneutrality())
    run!(model, [1.0e5])
    @test voltage(model, 1.0e5) ≈ exact rtol = 2.0e-3
    coarse = column(Electroneutrality(); nodes=21)
    run!(coarse, [1.0e5])
    @test 3.5 < (voltage(coarse, 1.0e5) - exact) / (voltage(model, 1.0e5) - exact) < 4.5
    # Zero current along the column, relative to the current carried by Cl⁻ alone
    J = 0.4 * 0.5 * D[2] * 2 * (cL - cR) / 1.0e-3
    @test maximum(abs, current_density(model, 1.0e5)) < 1.0e-6 * FARADAY * J
    # Flux components at steady state: the flux of each ion is uniform and equal to the flux
    # of the electrolyte, −D_e ∇c_i, of which the diffusive part is −D_i ∇c_i, so that
    # J_diffusion / J = D_i / D_e and the electromigration flux carries the rest
    D_e = (z[1] - z[2]) * D[1] * D[2] / (z[1] * D[1] - z[2] * D[2])
    for (k, s) in enumerate(ions)
        flux = species_flux(model, s.name, 1.0e5)
        @test maximum(abs, flux.total .- flux.total[1]) < 1.0e-10 * abs(flux.total[1])
        @test maximum(abs, flux.diffusion ./ flux.total .- D[k] / D_e) < 1.0e-2
        @test maximum(abs, flux.electromigration ./ flux.total .- (1 - D[k] / D_e)) < 1.0e-2
        @test all(iszero, flux.darcy) && all(iszero, flux.electroosmosis)
    end

    # Laplace formulation: uniform potential, the ions diffuse independently, and the pore
    # water does not remain electroneutral during the transient
    fick = column(Laplace())
    run!(fick, [100.0])
    @test maximum(abs, electric_potential(fick, 100.0)) < 1.0e-12
    charge = 2 .* concentration(fick, "Mg+2", 100.0) .- concentration(fick, "Cl-", 100.0)
    @test maximum(abs, charge) > 1.0e-2 * cL
    # A non-zero current density with Laplace, or zero current with Poisson, are rejected
    @test_throws ArgumentError column(Laplace(); left=Reservoir(mgcl2(cL); current_density=1.0))
    @test_throws ArgumentError column(Poisson())
end

@testset "Diffusion in a closed layered column" begin
    # MgCl₂ diffuses between a sand and a clay layer of different initial compositions, in a
    # column closed at both ends. Without water flow and current, the amounts of the ions are
    # conserved, and the pore-water concentrations become uniform, c = N / Σⱼ nⱼ ℓⱼ, with N the
    # amount per unit area and nⱼ, ℓⱼ the porosity and the length of each layer. The control
    # volume of the interface node is split between the layers, each with its own porosity.
    ions = [Species("Mg+2", 2, 0.705e-9), Species("Cl-", -1, 2.03e-9)]
    mgcl2(c) = Dict("Mg+2" => c, "Cl-" => 2c)
    x = collect(range(0, 1.0e-3; length=21))
    grid = layered_grid(x, :sand => (0.0, 1.0e-3), :clay => (0.6e-3, 1.0e-3))
    medium = (sand=PorousMedium(; porosity=0.35, tortuosity=0.6), clay=PorousMedium(; porosity=0.6, tortuosity=0.2))
    closed(; kwargs...) = Model1D(grid; species=ions, initial=(sand=mgcl2(1.0), clay=mgcl2(0.1)), medium, kwargs...)
    model = closed()
    @test all(b -> b isa NoFlux, model.boundaries)
    # The interface node takes the initial composition of the clay, which is defined last
    c0 = concentration(model, "Mg+2", 0.0)
    interface = argmin(abs.(x .- 0.6e-3))
    @test c0[interface] == 0.1 && c0[interface - 1] == 1.0
    # No boundary fixes the potential: φ = 0 at the node of the left boundary
    @test occursin("reference potential", sprint(show, MIME("text/plain"), model))
    run!(model, [10.0, 1.0e5])
    J = 0.35 * 0.6 * 2.03e-9 * 2 * 0.9 / 1.0e-3     # flux scale of Cl⁻ (mol m⁻² s⁻¹)
    for t in (10.0, 1.0e5)
        @test amount(model, "Mg+2", t) ≈ amount(model, "Mg+2", 0.0) rtol = 1.0e-10
        @test amount(model, "Cl-", t) ≈ amount(model, "Cl-", 0.0) rtol = 1.0e-10
        @test abs(electric_potential(model, t)[1]) < 1.0e-12
        @test maximum(abs, current_density(model, t)) < 1.0e-6 * FARADAY * J
    end
    c_eq = amount(model, "Mg+2", 0.0) / (0.35 * 0.6e-3 + 0.6 * 0.4e-3)
    @test concentration(model, "Mg+2", 1.0e5) ≈ fill(c_eq, length(x)) rtol = 1.0e-6
    # Water flux and electroosmosis are absent
    @test water_flow(model, 10.0) == 0
    @test electric_potential(model, 10.0)[end] != 0

    # The reference node shifts the potential by a constant (here, the initial diffusion
    # potential at the interface) and does not change the concentrations, up to the
    # tolerance of the time integration
    shifted = closed(; reference=0.5e-3)
    φ, φ_left = electric_potential(shifted, 0.0), electric_potential(model, 0.0)
    @test abs(φ[11]) < 1.0e-12
    @test φ ≈ φ_left .- φ_left[11] atol = 1.0e-9
    run!(shifted, [10.0, 1.0e5])
    @test concentration(shifted, "Mg+2", 10.0) ≈ concentration(model, "Mg+2", 10.0) rtol = 1.0e-3
    @test_throws ArgumentError closed(; reference=2.0e-3)   # outside the column
end

@testset "Components of the species fluxes" begin
    # Uniform NaCl with an applied voltage, Darcy flow and electroosmosis: the concentrations
    # remain uniform, the electric field is uniform, and the diffusive flux vanishes
    electrolyte = Dict("Na+" => 10.0, "Cl-" => 10.0)
    n, τ, L, U, T = 0.4, 0.5, 0.01, 0.5, 298.15
    model = Model1D(
        column_grid(range(0, L; length=11));
        species=SPECIES,
        initial=electrolyte,
        medium=PorousMedium(;
            porosity=n, tortuosity=τ, hydraulic_conductivity=1.0e-6, electroosmotic_permeability=1.0e-9
        ),
        boundaries=(left=Reservoir(electrolyte; potential=U, head=0.01), right=Reservoir(electrolyte; potential=0.0)),
        temperature=T,
    )
    run!(solve_flow!(model), [100.0])
    q_D, q_eo = darcy_flow(model), electroosmotic_flow(model, 100.0)
    @test q_D > 0 && q_eo > 0
    for s in SPECIES[1:2]
        flux = species_flux(model, s.name, 100.0)
        @test length(flux.total) == length(coordinates(model)) - 1
        @test all(flux.darcy .≈ q_D * 10.0)
        @test all(flux.electroosmosis .≈ q_eo * 10.0)
        @test flux.electromigration ≈ fill(n * τ * s.D * s.z * FARADAY / (GAS_CONSTANT * T) * 10.0 * U / L, 10) rtol =
            1.0e-6
        @test maximum(abs, flux.diffusion) < 1.0e-8 * maximum(abs, flux.total)
        @test flux.total ≈ flux.darcy .+ flux.electroosmosis .+ flux.electromigration .+ flux.diffusion
    end
    # The current density is the charge flux of the species
    charge = sum(s.z .* species_flux(model, s.name, 100.0).total for s in SPECIES)
    @test current_density(model, 100.0) ≈ FARADAY .* charge
    @test_throws ArgumentError species_flux(model, "K+", 100.0)
end

@testset "Electroosmosis" begin
    # Trace species in a column with two reservoirs at its ends (c₀ at x = 0, none at
    # x = L), under a uniform field (Laplace formulation) and the electroosmotic flow
    # q = k_eo U / L. Each species moves with the velocity v = q/n + τ D z F E / (R T), and
    # its steady state is
    #     c(x) = c₀ (e^Pe − e^(Pe x/L)) / (e^Pe − 1),    Pe = v L / (τ D),
    # which the Scharfetter–Gummel flux reproduces at the nodes (constant velocity).
    L, U, n, τ, k_eo, c0 = 0.01, 0.2, 0.4, 0.5, 2.0e-8, 0.01
    trace = [Species("N", 0, 1.0e-9), Species("T+", 1, 1.0e-9), Species("A-", -1, 2.0e-9)]
    background = Dict("Na+" => 100.0, "Cl-" => 100.0)
    x = collect(range(0, L; length=21))
    model = Model1D(
        column_grid(x);
        species=[SPECIES[1:2]; trace],
        initial=background,
        medium=PorousMedium(; porosity=n, tortuosity=τ, electroosmotic_permeability=k_eo),
        boundaries=(
            left=Reservoir(merge(background, Dict(s.name => c0 for s in trace)); potential=U),
            right=Reservoir(background; potential=0.0),
        ),
        potential=Laplace(),
    )
    q = k_eo * U / L
    @test electroosmotic_flow(solve_flow!(model), 0.0) ≈ q
    run!(model, [1.0e6])
    @test electroosmotic_flow(model, 1.0e6) ≈ q
    for s in trace
        v = q / n + τ * s.D * s.z * FARADAY / (GAS_CONSTANT * 298.15) * U / L
        Pe = v * L / (τ * s.D)
        exact = c0 .* (exp(Pe) .- exp.(Pe .* x ./ L)) ./ (exp(Pe) - 1)
        @test concentration(model, s.name, 1.0e6) ≈ exact atol = 1.0e-6 * c0
    end
    @test water_flow(model, 1.0e6) ≈ q                 # no Darcy flux
    @test darcy_flow(model) == 0
    # Without electroosmotic permeability and hydraulic head gradient, there is no water flow
    @test electroosmotic_flow(solve_flow!(small_model()), 0.0) == 0
    @test water_flow(solve_flow!(small_model()), 0.0) == 0
    @test_throws ArgumentError PorousMedium(; electroosmotic_permeability=Inf)
end

@testset "Darcy flow" begin
    # Trace species in a column with two reservoirs at its ends and a hydraulic head gradient
    # imposed across the column: Darcy flux alone, and Darcy flux against electroosmosis
    # under a uniform field (Laplace formulation). The water flux is q = [K_h (h(0) − h(L)) + k_eo U] / L, and the steady
    # states are those of the testset "Electroosmosis", with negative Péclet numbers for
    # flow in the −x direction.
    L, n, τ, K_h, c0 = 0.01, 0.4, 0.5, 1.0e-7, 0.01
    trace = [Species("N", 0, 1.0e-9), Species("T+", 1, 1.0e-9), Species("A-", -1, 2.0e-9)]
    background = Dict("Na+" => 100.0, "Cl-" => 100.0)
    x = collect(range(0, L; length=21))
    column(; head, U=0.0, k_eo=0.0, hydraulic_conductivity=K_h) = Model1D(
        column_grid(x);
        species=[SPECIES[1:2]; trace],
        initial=background,
        medium=PorousMedium(; porosity=n, tortuosity=τ, electroosmotic_permeability=k_eo, hydraulic_conductivity),
        boundaries=(
            left=Reservoir(merge(background, Dict(s.name => c0 for s in trace)); potential=U, head),
            right=Reservoir(background; potential=0.0, head=0.0),
        ),
        potential=Laplace(),
    )
    for (head, U, k_eo) in ((0.02, 0.0, 0.0), (-0.06, 0.2, 2.0e-8))
        model = solve_flow!(column(; head, U, k_eo))
        q_D, q_eo = K_h * head / L, k_eo * U / L
        @test water_flow(model, 0.0) ≈ q_D + q_eo
        @test darcy_flow(model) ≈ q_D
        @test electroosmotic_flow(model, 0.0) ≈ q_eo atol = 1.0e-20
        run!(model, [1.0e6])
        @test water_flow(model, 1.0e6) ≈ q_D + q_eo
        for s in trace
            v = (q_D + q_eo) / n + τ * s.D * s.z * FARADAY / (GAS_CONSTANT * 298.15) * U / L
            Pe = v * L / (τ * s.D)
            exact = c0 .* (exp(Pe) .- exp.(Pe .* x ./ L)) ./ (exp(Pe) - 1)
            @test concentration(model, s.name, 1.0e6) ≈ exact atol = 1.0e-6 * c0
        end
    end
    @test occursin("Darcy flow", sprint(show, MIME("text/plain"), solve_flow!(column(; head=0.02))))
    # Without a hydraulic head gradient, there is no Darcy flux; a hydraulic head gradient
    # requires a hydraulic conductivity
    @test water_flow(solve_flow!(column(; head=0.0)), 0.0) == 0
    @test_throws ArgumentError column(; head=0.02, hydraulic_conductivity=0.0)
    @test_throws ArgumentError column(; head=0.02, hydraulic_conductivity=-1.0e-7)
    @test_throws ArgumentError column(; head=NaN)
    @test_throws ArgumentError Compartment(background; volume=1.0e-4, potential=0.0, head=Inf)
end

@testset "Water flow through layers" begin
    # Sand column with a layer of silt and two reservoirs at its ends, with a hydraulic head
    # gradient and a potential gradient imposed across the column, under a uniform field
    # (Laplace formulation). The water flux is uniform,
    #     q = [h_left − h_right + Σⱼ (k_eo,ⱼ / K_h,ⱼ) Δφⱼ] / Σⱼ (ℓⱼ / K_h,ⱼ),
    # with the potential drop Δφⱼ = U ℓⱼ / L across each layer.
    L, U, Δh = 0.01, 0.2, 0.05
    x = collect(range(0, L; length=21))
    ℓ, K, k = [0.008, 0.002], [1.0e-5, 1.0e-7], [1.0e-9, 5.0e-9]
    sand = PorousMedium(; porosity=0.35, tortuosity=0.6, hydraulic_conductivity=K[1], electroosmotic_permeability=k[1])
    silt = PorousMedium(; porosity=0.45, tortuosity=0.4, hydraulic_conductivity=K[2], electroosmotic_permeability=k[2])
    grid = layered_grid(x, :sand => (0.0, L), :silt => (0.003, 0.005))
    electrolyte = Dict("Na+" => 10.0, "Cl-" => 10.0)
    column(; medium=(sand=sand, silt=silt)) = Model1D(
        grid;
        species=SPECIES[1:2],
        initial=electrolyte,
        medium,
        boundaries=(left=Reservoir(electrolyte; potential=U, head=Δh), right=Reservoir(electrolyte; potential=0.0)),
        potential=Laplace(),
    )
    q_D = Δh / sum(ℓ ./ K)
    q_eo = sum(k ./ K .* U .* ℓ ./ L) / sum(ℓ ./ K)
    model = solve_flow!(column())
    @test darcy_flow(model) ≈ q_D
    @test electroosmotic_flow(model, 0.0) ≈ q_eo
    # The head is specified at both boundaries, and the Darcy flux in each cell follows
    # from Darcy's law with the hydraulic conductivity of its layer
    h = darcy_head(model)
    @test h[1] == Δh && abs(h[end]) < 1.0e-15
    K_cell = [x[k] >= 0.003 && x[k + 1] <= 0.005 ? K[2] : K[1] for k in 1:(length(x) - 1)]
    @test -K_cell .* diff(h) ./ diff(x) ≈ fill(q_D, length(x) - 1)
    # The head at a given time includes the pressure induced by electroosmosis: with this head, the
    # water flux is uniform, q = −K_h ∂h/∂x − k_eo ∂φ/∂x
    h = head(model, 0.0)
    @test h[1] == Δh && abs(h[end]) < 1.0e-12
    k_cell = [K_e == K[2] ? k[2] : k[1] for K_e in K_cell]
    @test (-K_cell .* diff(h) .- k_cell .* diff(electric_potential(model, 0.0))) ./ diff(x) ≈
        fill(q_D + q_eo, length(x) - 1)
    run!(model, [100.0])
    @test water_flow(model, 100.0) ≈ q_D + q_eo
    # Two layers with equal properties give the flux of a uniform column
    @test water_flow(solve_flow!(column(; medium=(sand=sand, silt=sand))), 0.0) ≈ (K[1] * Δh + k[1] * U) / L
    # Water cannot flow through a layer without hydraulic conductivity
    @test_throws ArgumentError column(; medium=(sand=sand, silt=PorousMedium(; electroosmotic_permeability=k[2])))
end

@testset "Solution of the water flow" begin
    # The flow is solved by solve_flow!, or by run! with an information message. The results
    # that depend on the water flux are not available before.
    L, Δh, K_h = 0.01, 0.02, 1.0e-6
    x = collect(range(0, L; length=21))
    electrolyte = Dict("Na+" => 10.0, "Cl-" => 10.0)
    column(;
        head=Δh,
        left=Reservoir(Dict("Na+" => 20.0, "Cl-" => 20.0); potential=0.1, head),
        right=Reservoir(electrolyte; potential=0.0),
        medium=PorousMedium(; porosity=0.4, tortuosity=0.5, hydraulic_conductivity=K_h),
    ) = Model1D(column_grid(x); species=SPECIES[1:2], initial=electrolyte, medium, boundaries=(left=left, right=right))
    model = column()
    @test occursin("not solved", sprint(show, MIME("text/plain"), model))
    for result in (head, darcy_head, darcy_flow)
        @test_throws ArgumentError result(model)
    end
    for result in (water_flow, electroosmotic_flow, current_density)
        @test_throws ArgumentError result(model, 0.0)
    end
    @test_throws ArgumentError species_flux(model, "Na+", 0.0)

    # Uniform medium: linear head and Darcy flux K_h Δh / L. The water flux enters the
    # fluxes of the species, and the potential of the initial state is computed again, so
    # that the current density is uniform (charge conservation, Electroneutrality formulation).
    φ_before = electric_potential(model, 0.0)
    solve_flow!(model)
    @test darcy_head(model) ≈ Δh .* (1 .- x ./ L)
    @test darcy_flow(model) ≈ K_h * Δh / L
    @test electric_potential(model, 0.0) != φ_before
    i = current_density(model, 0.0)
    @test maximum(i) - minimum(i) < 1.0e-6 * maximum(abs, i)

    # The head at steady state includes the pressure induced by electroosmosis, which develops where
    # the electric field is not uniform: q = −K_h ∂h/∂x − k_eo ∂φ/∂x is uniform. The head due to
    # Darcy flow does not change.
    k_eo = 1.0e-9
    medium = PorousMedium(; porosity=0.4, tortuosity=0.5, hydraulic_conductivity=K_h, electroosmotic_permeability=k_eo)
    model = solve_flow!(column(; medium))
    @test_throws "has not been computed" head(model)
    steady_state!(model)
    q = (-K_h .* diff(head(model)) .- k_eo .* diff(electric_potential(model))) ./ diff(x)
    @test q ≈ fill(water_flow(model), length(q))
    @test darcy_head(model) ≈ Δh .* (1 .- x ./ L)
    @test maximum(abs, head(model) .- darcy_head(model)) > 1.0e-5 * Δh

    # The message on the water flow is shown when the flow is solved, directly or by `run!`, and
    # only if water flows
    @test_logs solve_flow!(model)                       # only warnings are shown
    set_logging(; progress=false)
    @test_logs (:info, r"Darcy flow solved") solve_flow!(model)
    transport = ((:info, r"Transport simulation"), (:info, r"Transport completed"))
    @test_logs transport... run!(model, [1.0])
    @test_logs (:info, r"Darcy flow solved") transport... run!(column(), [1.0])
    # Without hydraulic conductivity and electroosmotic permeability, the flow step is not
    # required
    impermeable = @test_logs column(; head=0.0, medium=PorousMedium(; porosity=0.4))
    @test darcy_flow(impermeable) == 0 && darcy_head(impermeable) == zeros(length(x))
    @test_logs transport... run!(impermeable, [1.0])
    set_logging(; level=:warn, progress=false)

    # Specified water flux: the head decreases from the inlet to the outflow boundary, at
    # which it is specified. In a closed column, the head is not specified at any boundary
    # and is set to zero.
    q = 1.0e-7
    fed = solve_flow!(column(; left=Inflow(electrolyte; water_flux=q), right=Outflow(; head=0.01)))
    @test darcy_head(fed) ≈ 0.01 .+ q .* (L .- x) ./ K_h
    @test darcy_flow(fed) == q
    @test darcy_head(solve_flow!(column(; left=NoFlux(), right=NoFlux()))) == zeros(length(x))

    # No water flux through an electrode (`head=nothing`): no water flows in the column, and the
    # pressure gradient induced by electroosmosis balances the electroosmotic flow,
    # K_h ∂h/∂x = −k_eo ∂φ/∂x. The head is that specified at the other end.
    closed, open = Reservoir(electrolyte; potential=0.0, head=nothing), Reservoir(electrolyte; potential=0.5, head=0.01)
    for (left, right, node) in ((open, closed, 1), (closed, open, length(x)))
        model = solve_flow!(column(; left, right, medium))
        @test darcy_flow(model) == 0 && all(==(0.01), darcy_head(model))
        run!(model, [100.0])
        φ = electric_potential(model, 100.0)
        @test water_flow(model, 100.0) == 0 && electroosmotic_flow(model, 100.0) == 0
        @test head(model, 100.0) ≈ 0.01 .- k_eo / K_h .* (φ .- φ[node])
        @test occursin("no water flux", sprint(show, MIME("text/plain"), model))
    end
    @test_throws "conservation of the water volume" column(; left=Inflow(electrolyte; water_flux=q), right=closed)
end

@testset "Mechanical dispersion" begin
    # Trace species in a column with two reservoirs at its ends, with Darcy flux q and a
    # uniform field (Laplace formulation). Mechanical dispersion adds α_L v (v = q/n) to the
    # pore diffusion coefficient τ D in the term of the concentration gradient, but not in
    # the electromigration term. Each species therefore moves with the velocity
    # v + τ D z F E / (R T) and spreads with the coefficient τ D + α_L v; the steady state of
    # the testset "Darcy flow" holds with the Péclet number based on that coefficient.
    L, n, τ, K_h, c0, U, α_L = 0.01, 0.4, 0.5, 1.0e-7, 0.01, 0.2, 2.0e-3
    trace = [Species("N", 0, 1.0e-9), Species("T+", 1, 1.0e-9), Species("A-", -1, 2.0e-9)]
    background = Dict("Na+" => 100.0, "Cl-" => 100.0)
    x = collect(range(0, L; length=21))
    dispersive(α) =
        PorousMedium(; porosity=n, tortuosity=τ, hydraulic_conductivity=K_h, dispersion=Dispersivity(; longitudinal=α))
    model = Model1D(
        column_grid(x);
        species=[SPECIES[1:2]; trace],
        initial=background,
        medium=dispersive(α_L),
        boundaries=(
            left=Reservoir(merge(background, Dict(s.name => c0 for s in trace)); potential=U, head=0.02),
            right=Reservoir(background; potential=0.0),
        ),
        potential=Laplace(),
    )
    @test occursin("dispersion: α_L = 0.002 m", sprint(show, MIME("text/plain"), model))
    run!(solve_flow!(model), [1.0e6])
    q = water_flow(model, 1.0e6)
    for s in trace
        v = q / n + τ * s.D * s.z * FARADAY / (GAS_CONSTANT * 298.15) * U / L
        Pe = v * L / (τ * s.D + α_L * q / n)
        exact = c0 .* (exp(Pe) .- exp.(Pe .* x ./ L)) ./ (exp(Pe) - 1)
        @test concentration(model, s.name, 1.0e6) ≈ exact atol = 1.0e-6 * c0
        # Flux components: the dispersive flux is −α_L q Δc/h, and the components sum to the total
        flux = species_flux(model, s.name, 1.0e6)
        @test flux.dispersion ≈ -α_L * q .* diff(exact) ./ diff(x) rtol = 1.0e-4
        @test flux.total ≈
            flux.darcy .+ flux.electroosmosis .+ flux.electromigration .+ flux.dispersion .+ flux.diffusion
    end

    # Mechanical dispersion does not change the conductivity: in a uniform electrolyte with
    # Darcy flow, the current density remains i = σ U / L, with σ from the effective diffusion
    # coefficients
    electrolyte = Dict("Na+" => 10.0, "Cl-" => 10.0)
    σ = conductivity([10.0, 10.0], [1, -1], n * τ .* [1.33e-9, 2.03e-9])
    uniform = Model1D(
        column_grid(x);
        species=SPECIES[1:2],
        initial=electrolyte,
        medium=dispersive(0.1),
        boundaries=(left=Reservoir(electrolyte; potential=U, head=0.02), right=Reservoir(electrolyte; potential=0.0)),
    )
    run!(solve_flow!(uniform), [100.0])
    @test all(current_density(uniform, 100.0) .≈ σ * U / L)

    # Without applied current, the diffusion potential of a binary electrolyte does not depend
    # on the dispersion: the dispersive fluxes carry the charge α_L |q| ∇(Σ zᵢ cᵢ) = 0, and
    # φ(0) − φ(L) = −β (RT/F) ln(c(0)/c(L)) with β = Σ zᵢ νᵢ Dᵢ / Σ zᵢ² νᵢ Dᵢ
    ions = [Species("Mg+2", 2, 0.705e-9), Species("Cl-", -1, 2.03e-9)]
    mgcl2(c) = Dict("Mg+2" => c, "Cl-" => 2c)
    dispersed = Model1D(
        column_grid(range(0, 1.0e-3; length=41));
        species=ions,
        initial=mgcl2(0.1),
        medium=PorousMedium(;
            porosity=n, tortuosity=τ, hydraulic_conductivity=1.0e-7, dispersion=Dispersivity(; longitudinal=1.0e-3)
        ),
        boundaries=(
            left=Reservoir(mgcl2(1.0); current_density=0.0, head=1.0e-3), right=Reservoir(mgcl2(0.1); potential=0.0)
        ),
    )
    z, D, ν = [2, -1], [0.705e-9, 2.03e-9], [1, 2]
    β = sum(z .* ν .* D) / sum(z .^ 2 .* ν .* D)
    exact = -β * GAS_CONSTANT * 298.15 / FARADAY * log(10.0)
    run!(solve_flow!(dispersed), [1.0e5])
    @test voltage(dispersed, 1.0e5) ≈ exact rtol = 2.0e-3

    # Input checks
    @test_throws ArgumentError Dispersivity(; longitudinal=-1.0e-3)
    @test_throws ArgumentError Dispersivity(; longitudinal=Inf)
end

@testset "Outflow boundary" begin
    # NaCl and a neutral tracer flow from a reservoir into the column and leave it through an
    # outflow boundary. At steady state, the concentrations are uniform and equal to those of
    # the reservoir, without a boundary layer at the outlet (Péclet number 50), and no current
    # flows.
    L, x = 0.01, collect(range(0, 0.01; length=21))
    species = [SPECIES[1:2]; Species("N", 0, 1.0e-9)]
    inflow = Dict("Na+" => 20.0, "Cl-" => 20.0, "N" => 1.0)
    column(; left=Reservoir(inflow; potential=0.0, head=0.01), right=Outflow(), potential=Electroneutrality()) =
        Model1D(
            column_grid(x);
            species,
            initial=Dict("Na+" => 10.0, "Cl-" => 10.0),
            medium=PorousMedium(;
                porosity=0.4, tortuosity=0.5, hydraulic_conductivity=1.0e-6, electroosmotic_permeability=1.0e-9
            ),
            boundaries=(left=left, right=right),
            potential,
        )
    model = solve_flow!(column())
    @test occursin("outflow", sprint(show, MIME("text/plain"), model))
    run!(model, [1.0e3, 1.0e6])
    for s in species
        @test concentration(model, s.name, 1.0e6) ≈ fill(inflow[s.name], length(x)) rtol = 1.0e-6
    end
    # Zero current during the transient, and a diffusion potential that vanishes at steady state
    @test maximum(abs, current_density(model, 1.0e3)) < 1.0e-6 * FARADAY * darcy_flow(model) * 20
    @test maximum(abs, electric_potential(model, 1.0e3)) > 1.0e-4
    @test maximum(abs, electric_potential(model, 1.0e6)) < 1.0e-8
    # Without electrostatic interactions (Laplace formulation), the potential is uniform
    fick = solve_flow!(column(; potential=Laplace()))
    run!(fick, [1.0e3])
    @test all(iszero, electric_potential(fick, 1.0e3))

    # Without a fixed potential, the potential is zero at the outflow boundary (reference
    # node). Since no current flows, the potential is shifted by a constant, and the
    # concentrations are unchanged up to the tolerance of the time integration.
    floating = solve_flow!(column(; left=Reservoir(inflow; current_density=0.0, head=0.01)))
    φ, φ_fixed = electric_potential(floating, 0.0), electric_potential(model, 0.0)
    @test abs(φ[end]) < 1.0e-12
    @test maximum(abs, φ_fixed) > 1.0e-4
    @test φ ≈ φ_fixed .- φ_fixed[end] atol = 1.0e-9
    run!(floating, [1.0e3, 1.0e6])
    @test concentration(floating, "N", 1.0e3) ≈ concentration(model, "N", 1.0e3) rtol = 1.0e-3

    # The outflow boundary may be on the left, with the flow in the −x direction
    mirrored = solve_flow!(column(; left=Outflow(), right=Reservoir(inflow; potential=0.0, head=0.01)))
    run!(mirrored, [1.0e3])
    @test concentration(mirrored, "N", 1.0e3) ≈ reverse(concentration(model, "N", 1.0e3)) rtol = 1.0e-3

    # Input checks: Darcy flux into the column through the outflow boundary
    @test_throws ArgumentError solve_flow!(column(; left=Reservoir(inflow; potential=0.0, head=-0.01)))
    @test_throws ArgumentError Outflow(; head=NaN)
    # With geochemical reactions, the nodes of outflow boundaries have the definitions of
    # their domain, and the nodes of reservoirs the definitions of the reservoir
    conditions = SimEK.node_conditions([(solution=2,), (solution=1,), (solution=1, exchange=3)])
    @test conditions.solution == [2, 1, 1] && conditions.exchange == [-1, -1, 3]
end

@testset "Inflow boundary" begin
    # NaCl and a neutral tracer enter the column with a specified water flux q and leave it
    # through an outflow boundary. The total flux at the inlet is q c_in (condition of
    # Danckwerts): before the tracer reaches the outlet, its amount in the column increases
    # as q c_in t. At steady state, the concentrations are those of the inflowing water.
    L, q = 0.02, 4.0e-6           # pore-water velocity 1e-5 m/s: the tracer travels 2 mm in 200 s
    x = collect(range(0, L; length=41))
    species = [SPECIES[1:2]; Species("N", 0, 1.0e-9)]
    water = Dict("Na+" => 20.0, "Cl-" => 20.0, "N" => 1.0)
    permeable = PorousMedium(; porosity=0.4, tortuosity=0.5, hydraulic_conductivity=1.0e-5)
    column(; left=Inflow(water; water_flux=q), right=Outflow(), medium=permeable) = Model1D(
        column_grid(x);
        species,
        initial=Dict("Na+" => 10.0, "Cl-" => 10.0),
        medium,
        boundaries=(left=left, right=right),
    )
    model = solve_flow!(column())
    @test darcy_flow(model) == q
    @test occursin("inflow", sprint(show, MIME("text/plain"), model))
    run!(model, [200.0, 2.0e4])
    @test amount(model, "N", 200.0) ≈ q * water["N"] * 200.0 rtol = 1.0e-8
    for s in species
        @test concentration(model, s.name, 2.0e4) ≈ fill(water[s.name], length(x)) rtol = 1.0e-6
    end
    # No current, and the potential is zero at the outflow boundary (reference node)
    @test maximum(abs, current_density(model, 200.0)) < 1.0e-6 * FARADAY * q * 20
    @test abs(electric_potential(model, 200.0)[end]) < 1.0e-12

    # Inflow with a specified head: Darcy flux K_h (h_left − h_right) / L
    @test darcy_flow(solve_flow!(column(; left=Inflow(water; head=0.02)))) ≈ 1.0e-5 * 0.02 / L

    # Input checks
    @test_throws ArgumentError Inflow(water)                                       # neither flux nor head
    @test_throws ArgumentError Inflow(water; water_flux=q, head=0.1)
    @test_throws ArgumentError Inflow(water; water_flux=-q)
    @test_throws ArgumentError column(; right=NoFlux())                            # the water cannot leave
    @test_throws ArgumentError column(; medium=PorousMedium(; porosity=0.4))       # no hydraulic conductivity
    @test_throws ArgumentError column(;                                            # not implemented
        medium=PorousMedium(; hydraulic_conductivity=1.0e-5, electroosmotic_permeability=1.0e-9),
    )
    @test_throws ArgumentError solve_flow!(column(; left=Inflow(water; head=-0.02)))   # flow toward the inlet
    @test_throws ArgumentError column(; left=Inflow(Dict("Na+" => 20.0); water_flux=q))   # not electroneutral
    @test_throws ArgumentError column(; left=Inflow(; solution=2, water_flux=q))   # requires PhreeqcRM
end

@testset "Water dissociation" begin
    # Column with an electrode compartment without current, closed at the right end. The given
    # concentrations of H+ and OH- exceed the ionic product K_w and are adjusted to equilibrium,
    # c_H c_OH = K_w, without changing their difference. The uniform state remains uniform.
    water = [SPECIES; Species("H+", 1, 9.31e-9)]
    c0 = Dict("Na+" => 1.0, "Cl-" => 1.01, "H+" => 0.02, "OH-" => 0.01)
    Kw = 1.0e-14 * 1.0e6                                  # pKw = 14, in (mol/m³)²
    closed(; reactions=[WaterDissociation()], species=water, initial=c0) = Model1D(
        column_grid(range(0, 0.01; length=11); area=1.0e-3);
        species,
        initial,
        medium=PorousMedium(; porosity=0.4),
        boundaries=(left=Compartment(initial; volume=1.0e-5, current_density=0.0),),
        reactions,
    )
    model = closed()
    @test occursin("water dissociation", sprint(show, MIME("text/plain"), model))
    run!(model, [1.0e3])
    for t in (0.0, 1.0e3)
        cH, cOH = concentration(model, "H+", t), concentration(model, "OH-", t)
        @test cH .* cOH ≈ fill(Kw, 11) rtol = 1.0e-10
        @test cH .- cOH ≈ fill(0.01, 11) rtol = 1.0e-10
    end
    @test_throws ArgumentError run!(model, [2.0]; coupling_step=0.1)   # no coupling step

    # A solution given without H+ and OH- is neutral
    neutral = closed(; initial=Dict("Na+" => 1.0, "Cl-" => 1.0))
    @test concentration(neutral, "H+", 0.0) ≈ fill(sqrt(Kw), 11) rtol = 1.0e-10

    # Under an applied current, H+ and OH- are at equilibrium also where the acid and alkaline
    # fronts meet. In the closed system, the two electrodes produce the same amounts of H+ and OH-,
    # and the difference between their amounts is conserved.
    nacl = Dict("Na+" => 1.0, "Cl-" => 1.0)
    fronts = Model1D(
        column_grid(range(0, 0.01; length=41); area=1.0e-3);
        species=water,
        initial=nacl,
        medium=PorousMedium(; porosity=0.4),
        boundaries=(
            left=Compartment(nacl; volume=1.0e-5, current_density=1.0),
            right=Compartment(nacl; volume=1.0e-5, potential=0.0),
        ),
        reactions=[WaterDissociation()],
    )
    for solver in (:Rodas5P, :FBDF)
        t = fronts.time + 1.0e3
        run!(fronts, [t]; solver)
        cH, cOH = concentration(fronts, "H+", t), concentration(fronts, "OH-", t)
        @test cH .* cOH ≈ fill(Kw, 41) rtol = 1.0e-10
        @test first(cH) > 1000 * first(cOH) && last(cOH) > 1000 * last(cH)
        @test amount(fronts, "H+", t) ≈ amount(fronts, "OH-", t) rtol = 1.0e-4
    end

    # Input checks
    @test_throws ArgumentError WaterDissociation(; pKw=NaN)
    @test_throws ArgumentError closed(; species=SPECIES)                       # no H+
    @test_throws ArgumentError closed(; reactions=[WaterDissociation(), WaterDissociation()])
    @test_throws ArgumentError closed(; reactions=[1.0])
    @test_throws ArgumentError closed(; reactions=WaterDissociation())        # not a vector
    @test closed(; reactions=nothing).reactions === nothing
end

@testset "Steady state" begin
    # The steady state computed by Newton's method agrees with the state reached by a transient
    # run over about 25 diffusion times (L² / D* ≈ 4 × 10⁵ s), with the analytical solutions of
    # steady diffusion and advection, and with the diffusion potential of a binary electrolyte.
    x = collect(range(0, 0.01; length=21))
    nacl(c) = Dict("Na+" => c, "Cl-" => c)
    medium = PorousMedium(; porosity=0.4, tortuosity=0.5)
    column(left, right; nodes=x, species=SPECIES[1:2], initial=nacl(1.0), medium=medium, kwargs...) = Model1D(
        column_grid(nodes; area=1.0e-3); species, initial, medium, boundaries=(left=left, right=right), kwargs...
    )
    t_end = 1.0e7

    # Steady state and transient solution with the three formulations, under voltage control
    # (with a constant electroosmotic flow), under current control and without current. In the last
    # two models, with an applied current and with two layers, the electroosmotic flow depends on the
    # potential inside the column. The grid of the junction is finer, for the comparison with the
    # diffusion potential.
    eo = PorousMedium(; porosity=0.4, tortuosity=0.5, electroosmotic_permeability=1.0e-9)
    junction = column(
        Reservoir(nacl(10.0); potential=0.0),
        Reservoir(nacl(1.0); current_density=0.0);
        nodes=range(0, 0.01; length=101),
    )
    controlled = column(Reservoir(nacl(10.0); current_density=1.0), Reservoir(nacl(1.0); potential=0.0))
    models = [
        junction,
        controlled,
        column(Reservoir(nacl(10.0); potential=0.1), Reservoir(nacl(1.0); potential=0.0); medium=eo),
        column(Reservoir(nacl(10.0); potential=0.1), Reservoir(nacl(1.0); potential=0.0); potential=Poisson()),
        column(Reservoir(nacl(10.0); potential=0.1), Reservoir(nacl(1.0); potential=0.0); potential=Laplace()),
        column(Reservoir(nacl(10.0); current_density=1.0), Reservoir(nacl(1.0); potential=0.0); medium=eo),
        Model1D(
            layered_grid(x, :sand => (0.0, 0.01), :clay => (0.004, 0.006));
            species=SPECIES[1:2],
            initial=nacl(1.0),
            medium=(
                sand=PorousMedium(; hydraulic_conductivity=1.0e-5, electroosmotic_permeability=1.0e-9),
                clay=PorousMedium(; hydraulic_conductivity=1.0e-8, electroosmotic_permeability=5.0e-9),
            ),
            boundaries=(left=Reservoir(nacl(10.0); potential=0.1), right=Reservoir(nacl(1.0); potential=0.0)),
        ),
    ]
    for model in models
        @test_throws ArgumentError concentration(model, "Na+")      # not computed yet
        steady_state!(model)
        run!(model, [t_end])
        for s in model.species
            @test concentration(model, s.name) ≈ concentration(model, s.name, t_end) rtol = 1.0e-6
            @test species_flux(model, s.name).total ≈ species_flux(model, s.name, t_end).total rtol = 1.0e-5
        end
        @test electric_potential(model) ≈ electric_potential(model, t_end) rtol = 1.0e-6
        @test output_times(model) == [0.0, t_end]                     # transient results unchanged
    end
    @test water_flow(models[3]) ≈ 1.0e-9 * 0.1 / 0.01                 # k_eo (φ_left − φ_right) / L
    for model in models[6:7]
        @test water_flow(model) ≈ water_flow(model, t_end) rtol = 1.0e-6
        @test !isapprox(water_flow(model), water_flow(model, 0.0); rtol=1.0e-2)
    end
    @test occursin("Steady state", sprint(show, MIME("text/plain"), junction))
    # Diffusion potential of NaCl between the reservoirs (Planck): uniform fluxes, no current,
    # local electroneutrality, and φ_left − φ_right = (R T / F) (D₊ − D₋) / (D₊ + D₋) ln(c_right / c_left)
    D₊, D₋ = SPECIES[1].D, SPECIES[2].D
    @test voltage(junction) ≈ GAS_CONSTANT * 298.15 / FARADAY * (D₊ - D₋) / (D₊ + D₋) * log(0.1) rtol = 1.0e-3
    @test maximum(abs, current_density(junction)) < 1.0e-12
    @test concentration(junction, "Na+") ≈ concentration(junction, "Cl-") rtol = 1.0e-12
    J = species_flux(junction, "Na+").total
    @test J ≈ fill(J[1], length(J)) rtol = 1.0e-10
    @test current_density(controlled) ≈ ones(length(x) - 1) rtol = 1.0e-10

    # Steady diffusion through two layers in series (Laplace formulation, no potential
    # gradient): the flux of each species is (c_left − c_right) / Σ ℓ / D*, exactly
    layered = Model1D(
        layered_grid(x, :sand => (0.0, 0.01), :clay => (0.004, 0.006));
        species=SPECIES[1:2],
        initial=nacl(1.0),
        medium=(sand=medium, clay=PorousMedium(; porosity=0.5, tortuosity=0.1)),
        boundaries=(left=Reservoir(nacl(10.0); potential=0.0), right=Reservoir(nacl(1.0); potential=0.0)),
        potential=Laplace(),
    )
    steady_state!(layered)
    for s in layered.species
        exact = 9.0 / (0.008 / (0.4 * 0.5 * s.D) + 0.002 / (0.5 * 0.1 * s.D))
        @test species_flux(layered, s.name).total ≈ fill(exact, length(x) - 1) rtol = 1.0e-10
    end

    # Advection and diffusion from an inflow boundary toward a reservoir (Laplace formulation):
    # c = c_in + (c_res − c_in) exp(q (x − L) / D*), which the Scharfetter–Gummel scheme
    # reproduces exactly
    q = 1.0e-6
    permeable = PorousMedium(; porosity=0.4, tortuosity=0.5, hydraulic_conductivity=1.0e-4)
    advection = column(
        Inflow(nacl(5.0); water_flux=q), Reservoir(nacl(1.0); potential=0.0); medium=permeable, potential=Laplace()
    )
    steady_state!(solve_flow!(advection))
    for s in advection.species
        exact = 5.0 .+ (1.0 - 5.0) .* exp.(q .* (x .- x[end]) ./ (0.4 * 0.5 * s.D))
        @test concentration(advection, s.name) ≈ exact rtol = 1.0e-10
    end
    # Inflow and outflow, without a fixed potential: the composition of the inflowing water,
    # and the potential of the reference node (outflow) throughout the column
    flushed = column(Inflow(nacl(5.0); water_flux=q), Outflow(); medium=permeable)
    steady_state!(solve_flow!(flushed))
    @test concentration(flushed, "Cl-") ≈ fill(5.0, length(x)) rtol = 1.0e-10
    @test maximum(abs, electric_potential(flushed)) < 1.0e-12
    @test amount(flushed, "Na+") ≈ 0.4 * 0.01 * 5.0 rtol = 1.0e-10

    # Water dissociation between an acidic and an alkaline reservoir: the steady state is that
    # reached by the transient run
    water = [SPECIES; Species("H+", 1, 9.31e-9)]
    acid = Dict("Na+" => 1.0, "Cl-" => 2.0, "H+" => 1.0, "OH-" => 1.0e-11)
    base = Dict("Na+" => 2.0, "Cl-" => 1.0, "H+" => 1.0e-11, "OH-" => 1.0)
    front = column(
        Reservoir(acid; potential=0.0),
        Reservoir(base; current_density=0.0);
        species=water,
        initial=Dict("Na+" => 1.0, "Cl-" => 1.0, "H+" => 1.0e-4, "OH-" => 1.0e-4),
        reactions=[WaterDissociation()],
    )
    steady_state!(front)
    run!(front, [t_end])
    for s in water
        @test all(>=(0), concentration(front, s.name))
        @test concentration(front, s.name) ≈ concentration(front, s.name, t_end) rtol = 1.0e-6
    end

    # Alkaline column, in which the concentration of H+ is much smaller than that of OH-
    naoh(c) = Dict("Na+" => 1.0 + c, "Cl-" => 1.0, "OH-" => c)
    alkaline = column(
        Reservoir(naoh(1.0); potential=0.0),
        Reservoir(naoh(2.0); current_density=0.0);
        species=water,
        initial=naoh(1.0),
        reactions=[WaterDissociation()],
    )
    steady_state!(alkaline)
    run!(alkaline, [t_end])
    @test concentration(alkaline, "OH-") ≈ concentration(alkaline, "OH-", t_end) rtol = 1.0e-6

    # The steady state is not computed for electrode compartments and for a closed column
    compartment = Compartment(nacl(10.0); volume=1.0e-5, current_density=0.0)
    @test_throws ArgumentError steady_state!(column(compartment, Reservoir(nacl(1.0); potential=0.0)))
    @test_throws ArgumentError steady_state!(column(NoFlux(), NoFlux()))
end

@testset "Messages and log file" begin
    model = small_model(; potential=Laplace())
    @test occursin("Unknowns: 84 (4 per node)", sprint(show, MIME("text/plain"), model))
    started = r"Transport simulation: 84 unknowns \(21 nodes, 3 species, electric potential\), solver: Rodas5P"
    completed = r"Transport completed: t = \d s"
    integration = r"Time integration from t = .* time steps, \d+ rejected steps, \d+ Jacobian evaluations"
    try
        mktempdir() do dir
            file = joinpath(dir, "simulation.log")
            set_logging(; progress=false, file)
            @test_logs (:info, started) (:info, completed) run!(model, [1.0])
            # The level of the terminal does not affect the messages written to the log file
            set_logging(; level=:warn, progress=false, file)
            @test_logs steady_state!(model)
            # The error that stops a simulation is written to the log file
            @test_throws ArgumentError run!(model, [2.0]; solver=:Unknown)
            log = read(file, String)
            # Each call of `set_logging` adds a header, and each simulation the summary of the model
            header = "SimEK v$(pkgversion(SimEK)) (released $(SimEK.RELEASE_DATE))"
            @test startswith(log, header)
            @test count("\n\n" * header, log) == 1       # separated from the previous messages
            @test count("Model1D: 21 nodes", log) == 3
            @test occursin(r"^\d{4}-\d\d-\d\d \d\d:\d\d:\d\d  Info   Model1D"m, log)
            @test occursin(started, log)
            @test occursin("Steady-state simulation completed", log)
            @test occursin(r"Error  ArgumentError: Unknown solver :Unknown", log)
            @test !occursin("Debug", log)

            # Debug messages are shown and written only with this level
            set_logging(; level=:debug, progress=false, file)
            @test_logs (:info, started) (:debug, integration) (:info, completed) run!(model, [2.0])
            @test_logs (:debug, r"Continuation step completed") match_mode = :any steady_state!(model)
            @test occursin(integration, read(file, String))
        end
        # Debug messages of other packages are not shown
        set_logging(; level=:debug, progress=false)
        @test_logs SimEK.with_messages(() -> @debug("text"))

        # Levels of the terminal
        set_logging(; level=:warn)
        @test_logs (:warn, "text") SimEK.with_messages(() -> (@info("text"); @warn("text")))
        set_logging(; level=:error)
        @test_logs (:error, "text") SimEK.with_messages(() -> (@warn("text"); @error("text")))

        # `set_logging()` restores the default settings
        set_logging()
        @test (SimEK.LOG.level, SimEK.LOG.progress, SimEK.LOG.file) == (SimEK.Logging.Info, true, nothing)
        @test_throws "Unknown level :all" set_logging(; level=:all)
        @test_throws SystemError set_logging(; file=joinpath(tempname(), "simulation.log"))
        @test SimEK.LOG.file === nothing
    finally
        set_logging(; level=:warn, progress=false)
    end
end

@testset "Progress line" begin
    io = IOBuffer()
    p = SimEK.Progress(0.0, 1000.0; io, interval=2.0)
    SimEK.show_progress!(p, 100.0)
    @test isempty(take!(io))                 # no update during the first interval
    p.start -= 3.0                           # as if the run had started 3 s ago
    SimEK.show_progress!(p, 500.0)
    @test occursin("50 % (t = 500 s of 1000 s)", String(take!(io)))
    p.start -= 3.0
    SimEK.show_continuation!(p, 0.5, 3, 12)  # continuation of the steady state
    line = String(take!(io))
    @test occursin("Steady state  50 % (3 steps, 12 Newton iterations)", line)
    # The line is removed once, before the next message or at the end of the simulation
    empty_line = "\r" * " "^length(strip(line, '\r')) * "\r"
    SimEK.clear_progress()
    @test String(take!(io)) == empty_line
    SimEK.clear_progress()
    @test isempty(take!(io))
    function step_with_warning()
        SimEK.show_line(io, "progress")
        take!(io)
        @warn "text"
        @test String(take!(io)) == empty_line
        return SimEK.show_line(io, "progress")
    end
    @test_logs (:warn, "text") SimEK.with_messages(step_with_warning)
    @test endswith(String(take!(io)), empty_line)

    # The default interval is taken from the global setting
    default = SimEK.PROGRESS_INTERVAL[]
    try
        SimEK.PROGRESS_INTERVAL[] = 10.0
        @test SimEK.Progress(0.0, 1.0).interval == 10.0
    finally
        SimEK.PROGRESS_INTERVAL[] = default
    end
end

@testset "Model1D input checks" begin
    grid = column_grid(range(0, 0.01; length=11))
    electrolyte = Dict("Na+" => 10.0, "Cl-" => 10.0)
    fixed = (left=Reservoir(electrolyte; potential=1.0), right=Reservoir(electrolyte; potential=0.0))
    build(; initial=electrolyte, boundaries=fixed, kwargs...) =
        Model1D(grid; species=SPECIES, initial, boundaries, kwargs...)
    @test build() isa Model1D
    @test build().potential isa Electroneutrality                                    # default formulation
    @test_throws ArgumentError build(; initial=Dict("Na+" => 10.0, "Cl-" => 9.0))    # not electroneutral
    @test_throws ArgumentError build(; initial=Dict("Na+" => 10.0, "Br-" => 10.0))   # unknown species
    @test_throws ArgumentError build(; temperature=0.0)

    # Names of the domains and of the boundaries
    @test_throws ArgumentError build(; boundaries=(top=NoFlux(),))                    # not a boundary
    @test_throws ArgumentError build(; boundaries=(left=electrolyte,))                 # not a condition
    @test_throws ArgumentError build(; medium=(sand=PorousMedium(),))                  # not a domain
    @test_throws ArgumentError build(; initial=(sand=electrolyte,))
    layered = layered_grid(range(0, 0.01; length=11), :sand => (0.0, 0.01), :clay => (0.004, 0.006))
    @test_throws ArgumentError Model1D(layered; species=SPECIES, initial=electrolyte, medium=(sand=PorousMedium(),))
    @test_throws ArgumentError Model1D(layered; species=SPECIES, initial=(sand=electrolyte, clay=Dict("Na+" => 1.0)))
    # A boundary that is not listed is impermeable
    @test build(; boundaries=(left=fixed.left,)).boundaries[2] isa NoFlux
    # The reference node applies only if no boundary fixes the potential
    @test_throws ArgumentError build(; reference=0.005)

    # Electric boundary conditions
    @test_throws ArgumentError Reservoir(electrolyte)                                   # neither potential nor current
    @test_throws ArgumentError Reservoir(electrolyte; potential=1.0, current_density=1.0)
    current = Reservoir(electrolyte; current_density=1.0)
    controlled(potential; right=Reservoir(electrolyte; potential=0.0)) =
        build(; boundaries=(left=current, right=right), potential)
    @test controlled(Electroneutrality()) isa Model1D
    @test_throws ArgumentError controlled(Poisson())                                    # requires Electroneutrality
    @test_throws ArgumentError controlled(Laplace())
    @test_throws ArgumentError controlled(Electroneutrality(); right=current)          # no fixed potential
    @test_throws ArgumentError controlled(Electroneutrality(); right=NoFlux())        # no current can flow
end

@testset "Residual of the transport equations" begin
    # The residual evaluated by SimEK (without derivatives) agrees with the assembly of
    # VoronoiFVM, for the three formulations, with electroosmosis, with Darcy flow, for
    # electrode compartments, for layered columns, for a reference node and with water
    # dissociation
    c = Dict("Na+" => 10.0, "Cl-" => 10.0, "OH-" => 1.0e-3)
    species = [SPECIES; Species("H+", 1, 9.31e-9)]
    c["H+"] = 1.0e-3
    x = collect(range(0, 0.01; length=21))
    grid = column_grid(x; area=1.0e-3)
    layered = layered_grid(x, :sand => (0.0, 0.01), :clay => (0.004, 0.006))
    nacl = Dict("Na+" => 10.0, "Cl-" => 10.0)
    naoh = Dict("Na+" => 10.0, "OH-" => 10.0)
    sand = PorousMedium(;
        porosity=0.35,
        tortuosity=0.6,
        hydraulic_conductivity=1.0e-6,
        electroosmotic_permeability=1.0e-8,
        dispersion=Dispersivity(; longitudinal=1.0e-3),
    )
    clay = PorousMedium(;
        porosity=0.5,
        tortuosity=0.2,
        relative_permittivity=40.0,
        hydraulic_conductivity=1.0e-8,
        electroosmotic_permeability=3.0e-8,
    )
    electrodes(left, right; k_eo=0.0, K_h=0.0) = Model1D(
        grid;
        species,
        initial=c,
        medium=PorousMedium(; electroosmotic_permeability=k_eo, hydraulic_conductivity=K_h),
        boundaries=(left=left, right=right),
    )
    models = [
        small_model(),
        small_model(; potential=Laplace()),
        small_model(; medium=PorousMedium(; electroosmotic_permeability=1.0e-8)),
        electrodes(                                    # water flux toward the left compartment
            Compartment(c; volume=1.0e-4, flow=1.0e-7, current_density=5.0),
            Compartment(c; volume=1.0e-4, potential=0.0);
            k_eo=-1.0e-8,
        ),
        electrodes(                                    # compartments under voltage control
            Compartment(c; volume=1.0e-4, potential=1.0),
            Compartment(c; volume=1.0e-4, potential=0.0);
            k_eo=1.0e-8,
        ),
        electrodes(                                    # compartments with Darcy flow
            Compartment(c; volume=1.0e-4, potential=1.0, head=0.05),
            Compartment(c; volume=1.0e-4, potential=0.0);
            k_eo=-1.0e-8,
            K_h=1.0e-6,
        ),
        Model1D(                                       # Darcy flow from the right reservoir
            grid;
            species=SPECIES,
            initial=nacl,
            medium=PorousMedium(; hydraulic_conductivity=1.0e-6, electroosmotic_permeability=1.0e-8),
            boundaries=(
                left=Reservoir(naoh; potential=1.0),
                right=Reservoir(Dict("Na+" => 100.0, "Cl-" => 100.0); potential=0.0, head=0.05),
            ),
        ),
        Model1D(                                       # outflow boundary
            grid;
            species=SPECIES,
            initial=nacl,
            medium=PorousMedium(; hydraulic_conductivity=1.0e-6, electroosmotic_permeability=1.0e-8),
            boundaries=(left=Reservoir(naoh; potential=0.0, head=0.05), right=Outflow()),
        ),
        Model1D(                                       # inflow and outflow, reference node
            grid;
            species=SPECIES,
            initial=nacl,
            medium=PorousMedium(; porosity=0.4, hydraulic_conductivity=1.0e-6),
            boundaries=(left=Inflow(naoh; water_flux=1.0e-6), right=Outflow()),
        ),
        Model1D(                                       # layered column, mechanical dispersion
            layered;
            species=SPECIES,
            initial=(sand=nacl, clay=Dict("Na+" => 1.0, "Cl-" => 1.0)),
            medium=(sand=sand, clay=clay),
            boundaries=(left=Reservoir(naoh; potential=1.0, head=0.05), right=Reservoir(nacl; potential=0.0)),
        ),
        Model1D(                                       # layered column, Poisson formulation
            layered;
            species=SPECIES,
            initial=nacl,
            medium=(sand=sand, clay=clay),
            boundaries=(left=Reservoir(naoh; potential=1.0), right=Reservoir(nacl; potential=0.0)),
            potential=Poisson(),
        ),
        Model1D(                                       # closed column, interior reference node
            layered;
            species=SPECIES,
            initial=(sand=nacl, clay=naoh),
            medium=(sand=PorousMedium(; porosity=0.35), clay=PorousMedium(; porosity=0.5, tortuosity=0.2)),
            reference=0.005,
        ),
        Model1D(                                       # water dissociation, compartment without current
            grid;
            species,
            initial=c,
            medium=PorousMedium(; porosity=0.4),
            boundaries=(left=Compartment(c; volume=1.0e-4, current_density=0.0), right=Reservoir(c; potential=0.0)),
            reactions=[WaterDissociation()],
        ),
    ]
    for model in models
        solve_flow!(model)
        u = copy(model.state)
        u[1:(end - 1), :] .*= 1 .+ 0.1 .* sin.((1:(size(u, 1) - 1)) .+ 7 .* (1:size(u, 2))')   # perturbed state
        u[end, :] .+= 0.01 .* cos.(1:size(u, 2))
        SimEK.update_water_flux!(model.problem.data, u)
        (; water_Kw) = model.problem.data                      # different at each node; empty without the reaction
        water_Kw .*= 1 .+ 0.5 .* sin.(eachindex(water_Kw))
        state, f = SimEK.ode_function(model.problem, u, 0.0)
        r, r_vfvm = similar(vec(u)), similar(vec(u))
        f.f(r, vec(u), state, 0.0)
        SimEK.VoronoiFVM.eval_rhs!(r_vfvm, vec(u), state, 0.0)
        @test r ≈ r_vfvm rtol = 1.0e-12
    end
end
