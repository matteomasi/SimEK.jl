# Unit tests of the one-dimensional model on a small grid. Complete simulations compared with
# analytical solutions are in the examples/ folder.

using Test
using SimEK

const SPECIES = [Species("Na+", 1, 1.33e-9), Species("Cl-", -1, 2.03e-9), Species("OH-", -1, 5.27e-9)]

# NaCl in the column; NaOH (no Cl-) in the left reservoir at 1 V; NaCl in the right reservoir.
# The Poisson formulation is used unless another one is given.
function small_model(; potential=Poisson(), kwargs...)
    return Model1D(;
        length=0.01,
        grid=collect(range(0, 0.01; length=21)),
        species=SPECIES,
        initial=Dict("Na+" => 10.0, "Cl-" => 10.0),
        left=Reservoir(Dict("Na+" => 10.0, "OH-" => 10.0); potential=1.0),
        right=Reservoir(Dict("Na+" => 100.0, "Cl-" => 100.0); potential=0.0),
        potential,
        kwargs...,
    )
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
    run!(model, [100.0, 10.0]; progress=false)
    run!(model, [1000.0]; progress=false)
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
    vacuum = small_model(; relative_permittivity=1.0)
    run!(vacuum, [1000.0]; progress=false)
    @test concentration(vacuum, "Na+", 1000.0) ≈ na rtol = 1.0e-3
    # Both time integration methods give the same solution within their tolerance
    fbdf = small_model()
    run!(fbdf, [1000.0]; solver=:FBDF, progress=false)
    @test concentration(fbdf, "Na+", 1000.0) ≈ na rtol = 1.0e-3
end

@testset "Formulations of the potential equation" begin
    poisson = small_model()
    run!(poisson, [1000.0]; progress=false)

    # Electroneutrality: limit of the Poisson formulation for vanishing Debye length
    cc = small_model(; potential=Electroneutrality())
    run!(cc, [1000.0]; progress=false)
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
    run!(pf, [1000.0]; progress=false)
    @test electric_potential(pf, 1000.0) ≈ range(1.0, 0.0; length=21) atol = 1.0e-12
    @test voltage(pf, 1000.0) ≈ 1.0
end

@testset "Ohm's law in a uniform electrolyte" begin
    # Uniform NaCl in the column and in both reservoirs: no concentration gradients, so
    # i = σ U / L with the bulk conductivity σ of the medium
    electrolyte = Dict("Na+" => 10.0, "Cl-" => 10.0)
    n, τ, L, U = 0.4, 0.5, 0.01, 0.5
    σ = conductivity([10.0, 10.0], [1, -1], n * τ .* [1.33e-9, 2.03e-9])
    uniform(potential, left) = Model1D(;
        length=L,
        grid=collect(range(0, L; length=11)),
        species=SPECIES,
        initial=electrolyte,
        left,
        right=Reservoir(electrolyte; potential=0.0),
        potential,
        porosity=n,
        tortuosity=τ,
    )
    for potential in (Poisson(), Electroneutrality())
        model = uniform(potential, Reservoir(electrolyte; potential=U))
        run!(model, [100.0]; progress=false)
        @test all(current_density(model, 100.0) .≈ σ * U / L)
    end
    # Current control: the voltage follows from the applied current density
    model = uniform(Electroneutrality(), Reservoir(electrolyte; current_density=σ * U / L))
    @test voltage(model, 0.0) ≈ U
    run!(model, [100.0]; progress=false)
    @test voltage(model, 100.0) ≈ U
end

@testset "Current control" begin
    # Current density of the voltage-controlled model at t = 0, applied at the left boundary
    i0 = current_density(small_model(; potential=Electroneutrality()), 0.0)[1]
    model = small_model(;
        potential=Electroneutrality(), left=Reservoir(Dict("Na+" => 10.0, "OH-" => 10.0); current_density=i0)
    )
    @test voltage(model, 0.0) ≈ 1.0
    run!(model, [1000.0]; progress=false)
    @test all(current_density(model, 1000.0) .≈ i0)
    @test electric_potential(model, 1000.0)[end] ≈ 0.0 atol = 1.0e-12
    @test voltage(model, 1000.0) > 0
end

@testset "No applied current" begin
    # MgCl₂ diffuses between two reservoirs without applied current. With electroneutrality,
    # the zero-current condition gives the diffusion potential of a binary electrolyte,
    # φ(0) − φ(L) = −β (RT/F) ln(c(0)/c(L)), which depends only on the compositions of the
    # reservoirs. The discrete solution converges to it with second order in the grid spacing.
    ions = [Species("Mg+2", 2, 0.705e-9), Species("Cl-", -1, 2.03e-9)]
    mgcl2(c) = Dict("Mg+2" => c, "Cl-" => 2c)
    cL, cR, T = 1.0, 0.1, 298.15
    column(potential; left=Reservoir(mgcl2(cL); current_density=0.0), nodes=41) = Model1D(;
        length=1.0e-3,
        grid=collect(range(0, 1.0e-3; length=nodes)),
        species=ions,
        initial=mgcl2(cR),
        left,
        right=Reservoir(mgcl2(cR); potential=0.0),
        potential,
        porosity=0.4,
        tortuosity=0.5,
        temperature=T,
    )
    z, D, ν = [2, -1], [0.705e-9, 2.03e-9], [1, 2]
    β = sum(z .* ν .* D) / sum(z .^ 2 .* ν .* D)
    exact = -β * GAS_CONSTANT * T / FARADAY * log(cL / cR)
    model = column(Electroneutrality())
    run!(model, [1.0e5]; progress=false)
    @test voltage(model, 1.0e5) ≈ exact rtol = 2.0e-3
    coarse = column(Electroneutrality(); nodes=21)
    run!(coarse, [1.0e5]; progress=false)
    @test 3.5 < (voltage(coarse, 1.0e5) - exact) / (voltage(model, 1.0e5) - exact) < 4.5
    # Zero current along the column, relative to the current carried by Cl⁻ alone
    J = 0.4 * 0.5 * D[2] * 2 * (cL - cR) / 1.0e-3
    @test maximum(abs, current_density(model, 1.0e5)) < 1.0e-6 * FARADAY * J
    # Flux components at steady state: the flux of each ion is uniform and equal to that of
    # the electrolyte, −D_e ∇c_i, of which the diffusive part is −D_i ∇c_i, so that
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
    run!(fick, [100.0]; progress=false)
    @test maximum(abs, electric_potential(fick, 100.0)) < 1.0e-12
    charge = 2 .* concentration(fick, "Mg+2", 100.0) .- concentration(fick, "Cl-", 100.0)
    @test maximum(abs, charge) > 1.0e-2 * cL
    # A non-zero current density with Laplace, or zero current with Poisson, are rejected
    @test_throws ArgumentError column(Laplace(); left=Reservoir(mgcl2(cL); current_density=1.0))
    @test_throws ArgumentError column(Poisson())
end

@testset "Components of the species fluxes" begin
    # Uniform NaCl with an applied voltage, Darcy flow and electroosmosis: the concentrations
    # remain uniform, the electric field is uniform, and the diffusive flux vanishes
    electrolyte = Dict("Na+" => 10.0, "Cl-" => 10.0)
    n, τ, L, U, T = 0.4, 0.5, 0.01, 0.5, 298.15
    model = Model1D(;
        length=L,
        grid=collect(range(0, L; length=11)),
        species=SPECIES,
        initial=electrolyte,
        left=Reservoir(electrolyte; potential=U, head=0.01),
        right=Reservoir(electrolyte; potential=0.0),
        porosity=n,
        tortuosity=τ,
        hydraulic_conductivity=1.0e-6,
        electroosmotic_permeability=1.0e-9,
        temperature=T,
    )
    run!(model, [100.0]; progress=false)
    q_D, q_eo = darcy_flow(model, 100.0), electroosmotic_flow(model, 100.0)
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
    # Trace species between two reservoirs (c₀ at x = 0, none at x = L) under a uniform field
    # (Laplace formulation) and the electroosmotic water flux q = k_eo U / L. Each species
    # moves with the velocity v = q/n + τ D z F E / (R T), and its steady state is
    #     c(x) = c₀ (e^Pe − e^(Pe x/L)) / (e^Pe − 1),    Pe = v L / (τ D),
    # which the Scharfetter–Gummel flux reproduces at the nodes (constant velocity).
    L, U, n, τ, k_eo, c0 = 0.01, 0.2, 0.4, 0.5, 2.0e-8, 0.01
    trace = [Species("N", 0, 1.0e-9), Species("T+", 1, 1.0e-9), Species("A-", -1, 2.0e-9)]
    background = Dict("Na+" => 100.0, "Cl-" => 100.0)
    x = collect(range(0, L; length=21))
    model = Model1D(;
        length=L,
        grid=x,
        species=[SPECIES[1:2]; trace],
        initial=background,
        left=Reservoir(merge(background, Dict(s.name => c0 for s in trace)); potential=U),
        right=Reservoir(background; potential=0.0),
        potential=Laplace(),
        porosity=n,
        tortuosity=τ,
        electroosmotic_permeability=k_eo,
    )
    q = k_eo * U / L
    @test electroosmotic_flow(model, 0.0) ≈ q
    run!(model, [1.0e6]; progress=false)
    @test electroosmotic_flow(model, 1.0e6) ≈ q
    for s in trace
        v = q / n + τ * s.D * s.z * FARADAY / (GAS_CONSTANT * 298.15) * U / L
        Pe = v * L / (τ * s.D)
        exact = c0 .* (exp(Pe) .- exp.(Pe .* x ./ L)) ./ (exp(Pe) - 1)
        @test concentration(model, s.name, 1.0e6) ≈ exact atol = 1.0e-6 * c0
    end
    @test water_flow(model, 1.0e6) ≈ q                 # no Darcy flux
    @test darcy_flow(model, 1.0e6) == 0
    # Without electroosmotic permeability and head difference, there is no water flow
    @test electroosmotic_flow(small_model(), 0.0) == 0
    @test water_flow(small_model(), 0.0) == 0
    @test_throws ArgumentError small_model(; electroosmotic_permeability=Inf)
end

@testset "Darcy flow" begin
    # Trace species between two reservoirs with different heads: Darcy flux alone, and Darcy
    # flux against electroosmosis under a uniform field (Laplace formulation). The water
    # flux is q = [K_h (h(0) − h(L)) + k_eo U] / L, and the steady states are those of the
    # testset "Electroosmosis", with negative Péclet numbers for flow in the −x direction.
    L, n, τ, K_h, c0 = 0.01, 0.4, 0.5, 1.0e-7, 0.01
    trace = [Species("N", 0, 1.0e-9), Species("T+", 1, 1.0e-9), Species("A-", -1, 2.0e-9)]
    background = Dict("Na+" => 100.0, "Cl-" => 100.0)
    x = collect(range(0, L; length=21))
    column(; head, U=0.0, k_eo=0.0, hydraulic_conductivity=K_h) = Model1D(;
        length=L,
        grid=x,
        species=[SPECIES[1:2]; trace],
        initial=background,
        left=Reservoir(merge(background, Dict(s.name => c0 for s in trace)); potential=U, head),
        right=Reservoir(background; potential=0.0, head=0.0),
        potential=Laplace(),
        porosity=n,
        tortuosity=τ,
        electroosmotic_permeability=k_eo,
        hydraulic_conductivity,
    )
    for (head, U, k_eo) in ((0.02, 0.0, 0.0), (-0.06, 0.2, 2.0e-8))
        model = column(; head, U, k_eo)
        q_D, q_eo = K_h * head / L, k_eo * U / L
        @test water_flow(model, 0.0) ≈ q_D + q_eo
        @test darcy_flow(model, 0.0) ≈ q_D
        @test electroosmotic_flow(model, 0.0) ≈ q_eo atol = 1.0e-20
        run!(model, [1.0e6]; progress=false)
        @test water_flow(model, 1.0e6) ≈ q_D + q_eo
        for s in trace
            v = (q_D + q_eo) / n + τ * s.D * s.z * FARADAY / (GAS_CONSTANT * 298.15) * U / L
            Pe = v * L / (τ * s.D)
            exact = c0 .* (exp(Pe) .- exp.(Pe .* x ./ L)) ./ (exp(Pe) - 1)
            @test concentration(model, s.name, 1.0e6) ≈ exact atol = 1.0e-6 * c0
        end
    end
    @test occursin("Darcy flow", sprint(show, MIME("text/plain"), column(; head=0.02)))
    # Equal heads give no Darcy flux; different heads require a hydraulic conductivity
    @test water_flow(column(; head=0.0), 0.0) == 0
    @test_throws ArgumentError column(; head=0.02, hydraulic_conductivity=0.0)
    @test_throws ArgumentError column(; head=0.02, hydraulic_conductivity=-1.0e-7)
    @test_throws ArgumentError column(; head=NaN)
    @test_throws ArgumentError Compartment(background; volume=1.0e-4, potential=0.0, head=Inf)
end

@testset "Mechanical dispersion" begin
    # Trace species between two reservoirs with Darcy flux q and a uniform field (Laplace
    # formulation). Mechanical dispersion adds α_L v (v = q/n) to the pore diffusion
    # coefficient τ D in the term of the concentration gradient, but not in the electromigration
    # term. Each species therefore moves with the velocity v + τ D z F E / (R T) and spreads
    # with the coefficient τ D + α_L v; the steady state of the testset "Darcy flow" holds with
    # the Péclet number based on that coefficient.
    L, n, τ, K_h, c0, U, α_L = 0.01, 0.4, 0.5, 1.0e-7, 0.01, 0.2, 2.0e-3
    trace = [Species("N", 0, 1.0e-9), Species("T+", 1, 1.0e-9), Species("A-", -1, 2.0e-9)]
    background = Dict("Na+" => 100.0, "Cl-" => 100.0)
    x = collect(range(0, L; length=21))
    column(; dispersivity=α_L) = Model1D(;
        length=L,
        grid=x,
        species=[SPECIES[1:2]; trace],
        initial=background,
        left=Reservoir(merge(background, Dict(s.name => c0 for s in trace)); potential=U, head=0.02),
        right=Reservoir(background; potential=0.0),
        potential=Laplace(),
        porosity=n,
        tortuosity=τ,
        hydraulic_conductivity=K_h,
        dispersivity,
    )
    model = column()
    @test occursin("mechanical dispersion", sprint(show, MIME("text/plain"), model))
    run!(model, [1.0e6]; progress=false)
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
    uniform = Model1D(;
        length=L,
        grid=x,
        species=SPECIES[1:2],
        initial=electrolyte,
        left=Reservoir(electrolyte; potential=U, head=0.02),
        right=Reservoir(electrolyte; potential=0.0),
        porosity=n,
        tortuosity=τ,
        hydraulic_conductivity=K_h,
        dispersivity=0.1,
    )
    run!(uniform, [100.0]; progress=false)
    @test all(current_density(uniform, 100.0) .≈ σ * U / L)

    # Without applied current, the diffusion potential of a binary electrolyte does not depend
    # on the dispersion: the dispersive fluxes carry the charge α_L |q| ∇(Σ zᵢ cᵢ) = 0, and
    # φ(0) − φ(L) = −β (RT/F) ln(c(0)/c(L)) with β = Σ zᵢ νᵢ Dᵢ / Σ zᵢ² νᵢ Dᵢ
    ions = [Species("Mg+2", 2, 0.705e-9), Species("Cl-", -1, 2.03e-9)]
    mgcl2(c) = Dict("Mg+2" => c, "Cl-" => 2c)
    flowing(dispersivity) = Model1D(;
        length=1.0e-3,
        grid=collect(range(0, 1.0e-3; length=41)),
        species=ions,
        initial=mgcl2(0.1),
        left=Reservoir(mgcl2(1.0); current_density=0.0, head=1.0e-3),
        right=Reservoir(mgcl2(0.1); potential=0.0),
        porosity=n,
        tortuosity=τ,
        hydraulic_conductivity=1.0e-7,
        dispersivity,
    )
    z, D, ν = [2, -1], [0.705e-9, 2.03e-9], [1, 2]
    β = sum(z .* ν .* D) / sum(z .^ 2 .* ν .* D)
    exact = -β * GAS_CONSTANT * 298.15 / FARADAY * log(10.0)
    dispersed = flowing(1.0e-3)
    run!(dispersed, [1.0e5]; progress=false)
    @test voltage(dispersed, 1.0e5) ≈ exact rtol = 2.0e-3

    # Input checks
    @test_throws ArgumentError column(; dispersivity=-1.0e-3)
    @test_throws ArgumentError PorousMedium(; dispersivity=Inf)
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
        Model1D(;
            length=L,
            grid=x,
            species,
            initial=Dict("Na+" => 10.0, "Cl-" => 10.0),
            left,
            right,
            potential,
            porosity=0.4,
            tortuosity=0.5,
            hydraulic_conductivity=1.0e-6,
            electroosmotic_permeability=1.0e-9,
        )
    model = column()
    @test occursin("outflow", sprint(show, MIME("text/plain"), model))
    run!(model, [1.0e3, 1.0e6]; progress=false)
    for s in species
        @test concentration(model, s.name, 1.0e6) ≈ fill(inflow[s.name], length(x)) rtol = 1.0e-6
    end
    # Zero current during the transient, and a diffusion potential that vanishes at steady state
    @test maximum(abs, current_density(model, 1.0e3)) < 1.0e-6 * FARADAY * darcy_flow(model, 1.0e3) * 20
    @test maximum(abs, electric_potential(model, 1.0e3)) > 1.0e-4
    @test maximum(abs, electric_potential(model, 1.0e6)) < 1.0e-8
    # Without electrostatic interactions (Laplace formulation), the potential is uniform
    fick = column(; potential=Laplace())
    run!(fick, [1.0e3]; progress=false)
    @test all(iszero, electric_potential(fick, 1.0e3))

    # The outflow boundary may be on the left, with the flow in the −x direction
    mirrored = column(; left=Outflow(), right=Reservoir(inflow; potential=0.0, head=0.01))
    run!(mirrored, [1.0e3]; progress=false)
    @test concentration(mirrored, "N", 1.0e3) ≈ reverse(concentration(model, "N", 1.0e3)) rtol = 1.0e-3

    # Input checks: Darcy flux into the column through the outflow boundary, no fixed potential
    @test_throws ArgumentError column(; left=Reservoir(inflow; potential=0.0, head=-0.01))
    @test_throws ArgumentError column(; left=Reservoir(inflow; current_density=0.0, head=0.01))
    @test_throws ArgumentError Outflow(; head=NaN)
    # With geochemical reactions, the outflow node has the definitions of the column
    @test SimEK.node_conditions((solution=1,), 4, (solution=2,), nothing).solution == [2, 1, 1, 1]
end

@testset "Progress report" begin
    io = IOBuffer()
    p = SimEK.Progress(0.0, 1000.0; io, interval=2.0)
    SimEK.show_progress!(p, 100.0)
    @test isempty(take!(io))                 # no update during the first interval
    p.start -= 3.0                           # as if the run had started 3 s ago
    SimEK.show_progress!(p, 500.0)
    @test occursin("50 % (t = 500 s of 1000 s)", String(take!(io)))
    SimEK.show_progress!(p, 1000.0; final=true)
    @test occursin("100 %", String(take!(io)))   # the final line is always printed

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
    grid = collect(range(0, 0.01; length=11))
    electrolyte = Dict("Na+" => 10.0, "Cl-" => 10.0)
    build(; length=0.01, initial=electrolyte) = Model1D(;
        length,
        grid,
        species=SPECIES,
        initial,
        left=Reservoir(electrolyte; potential=1.0),
        right=Reservoir(electrolyte; potential=0.0),
    )
    @test build() isa Model1D
    @test build().potential isa Electroneutrality                                    # default formulation
    @test_throws ArgumentError build(; initial=Dict("Na+" => 10.0, "Cl-" => 9.0))    # not electroneutral
    @test_throws ArgumentError build(; initial=Dict("Na+" => 10.0, "Br-" => 10.0))   # unknown species
    @test_throws ArgumentError build(; length=0.02)                                   # grid does not span [0, L]

    # Electric boundary conditions
    @test_throws ArgumentError Reservoir(electrolyte)                                   # neither potential nor current
    @test_throws ArgumentError Reservoir(electrolyte; potential=1.0, current_density=1.0)
    current = Reservoir(electrolyte; current_density=1.0)
    controlled(potential; right=Reservoir(electrolyte; potential=0.0)) =
        Model1D(; length=0.01, grid, species=SPECIES, initial=electrolyte, left=current, right, potential)
    @test controlled(Electroneutrality()) isa Model1D
    @test_throws ArgumentError controlled(Poisson())                                    # requires Electroneutrality
    @test_throws ArgumentError controlled(Laplace())
    @test_throws ArgumentError controlled(Electroneutrality(); right=current)          # no fixed potential
end

@testset "Residual of the transport equations" begin
    # The residual evaluated by SimEK (without derivatives) agrees with the assembly of
    # VoronoiFVM, for the three formulations, with electroosmosis, with Darcy flow and for
    # electrode compartments
    c = Dict("Na+" => 10.0, "Cl-" => 10.0, "OH-" => 1.0e-3)
    species = [SPECIES; Species("H+", 1, 9.31e-9)]
    c["H+"] = 1.0e-3
    models = [
        small_model(),
        small_model(; potential=Laplace()),
        small_model(; electroosmotic_permeability=1.0e-8),
        Model1D(;
            length=0.01,
            grid=collect(range(0, 0.01; length=21)),
            species,
            initial=c,
            left=Compartment(c; volume=1.0e-4, flow=1.0e-7, current_density=5.0),
            right=Compartment(c; volume=1.0e-4, potential=0.0),
            potential=Electroneutrality(),
            area=1.0e-3,
            electroosmotic_permeability=-1.0e-8,   # water flux toward the left compartment
        ),
        Model1D(;                                  # compartments under voltage control
            length=0.01,
            grid=collect(range(0, 0.01; length=21)),
            species,
            initial=c,
            left=Compartment(c; volume=1.0e-4, potential=1.0),
            right=Compartment(c; volume=1.0e-4, potential=0.0),
            potential=Electroneutrality(),
            area=1.0e-3,
            electroosmotic_permeability=1.0e-8,
        ),
        Model1D(;                                  # Darcy flow from the right reservoir
            length=0.01,
            grid=collect(range(0, 0.01; length=21)),
            species=SPECIES,
            initial=Dict("Na+" => 10.0, "Cl-" => 10.0),
            left=Reservoir(Dict("Na+" => 10.0, "OH-" => 10.0); potential=1.0),
            right=Reservoir(Dict("Na+" => 100.0, "Cl-" => 100.0); potential=0.0, head=0.05),
            hydraulic_conductivity=1.0e-6,
            electroosmotic_permeability=1.0e-8,
        ),
        Model1D(;                                  # outflow boundary
            length=0.01,
            grid=collect(range(0, 0.01; length=21)),
            species=SPECIES,
            initial=Dict("Na+" => 10.0, "Cl-" => 10.0),
            left=Reservoir(Dict("Na+" => 10.0, "OH-" => 10.0); potential=0.0, head=0.05),
            right=Outflow(),
            hydraulic_conductivity=1.0e-6,
            electroosmotic_permeability=1.0e-8,
        ),
        Model1D(;                                  # Darcy flow with mechanical dispersion
            length=0.01,
            grid=collect(range(0, 0.01; length=21)),
            species=SPECIES,
            initial=Dict("Na+" => 10.0, "Cl-" => 10.0),
            left=Reservoir(Dict("Na+" => 10.0, "OH-" => 10.0); potential=1.0, head=0.05),
            right=Reservoir(Dict("Na+" => 100.0, "Cl-" => 100.0); potential=0.0),
            hydraulic_conductivity=1.0e-6,
            electroosmotic_permeability=1.0e-8,
            dispersivity=1.0e-3,
        ),
        Model1D(;                                  # compartments with Darcy flow
            length=0.01,
            grid=collect(range(0, 0.01; length=21)),
            species,
            initial=c,
            left=Compartment(c; volume=1.0e-4, potential=1.0, head=0.05),
            right=Compartment(c; volume=1.0e-4, potential=0.0),
            potential=Electroneutrality(),
            area=1.0e-3,
            hydraulic_conductivity=1.0e-6,
            electroosmotic_permeability=-1.0e-8,
        ),
    ]
    for model in models
        u = copy(model.state)
        u[1:(end - 1), :] .*= 1 .+ 0.1 .* sin.((1:(size(u, 1) - 1)) .+ 7 .* (1:size(u, 2))')   # perturbed state
        u[end, :] .+= 0.01 .* cos.(1:size(u, 2))
        state, f = SimEK.ode_function(model.problem, u, 0.0)
        r, r_vfvm = similar(vec(u)), similar(vec(u))
        f.f(r, vec(u), state, 0.0)
        SimEK.VoronoiFVM.eval_rhs!(r_vfvm, vec(u), state, 0.0)
        @test r ≈ r_vfvm rtol = 1.0e-12
    end
end
