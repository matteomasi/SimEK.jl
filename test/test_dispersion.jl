using Test
using SimEK
using SimEK: longitudinal_dispersivity, longitudinal_dispersion, transverse_dispersion

@testset "Dispersion models" begin
    q, n = 1.0e-5, 0.4                       # water flux (m/s) and porosity
    D1, D2 = 2.0e-9, 0.5e-9                  # aqueous diffusion coefficients (m²/s)

    # Linear dispersivities: coefficients proportional to |q|, the same for all species
    linear = Dispersivity(; longitudinal=1.0e-3, transverse=1.0e-4)
    @test longitudinal_dispersivity(linear) == 1.0e-3
    @test longitudinal_dispersion(linear, -q) ≈ 1.0e-3 * q
    @test transverse_dispersion(linear, -q, D1, n) ≈ 1.0e-4 * q
    @test transverse_dispersion(linear, q, D1, n) == transverse_dispersion(linear, q, D2, n)
    @test Dispersivity(; longitudinal=1.0e-3).transverse == 0

    # Without mechanical dispersion, all coefficients vanish
    @test longitudinal_dispersivity(nothing) == 0
    @test longitudinal_dispersion(nothing, q) == 0
    @test transverse_dispersion(nothing, q, D1, n) == 0
    @test PorousMedium().dispersion === nothing
    @test PorousMedium(; dispersion=linear).dispersion === linear

    # Compound-specific model: the longitudinal coefficient is |q| d/2
    d, δ = 1.0e-3, 6.2
    model = CompoundSpecific(; grain_size=d, δ)
    @test (model.δ, model.β) == (δ, 0.5)
    @test CompoundSpecific(; grain_size=d).δ == 6.0
    @test longitudinal_dispersivity(model) == d / 2
    @test longitudinal_dispersion(model, -q) ≈ q * d / 2

    # Transverse coefficient: zero without flow, increasing with |q| and symmetric in q
    @test transverse_dispersion(model, 0.0, D1, n) == 0
    flows = q .* (0.1:0.1:2.0)
    DT = [transverse_dispersion(model, qk, D1, n) for qk in flows]
    @test all(diff(DT) .> 0)
    @test transverse_dispersion(model, -q, D1, n) == transverse_dispersion(model, q, D1, n)

    # Small Péclet numbers: with β = 1/2, D_T ≈ n D Pe / √(2 + 4δ²) = |q| d / √(2 + 4δ²),
    # independent of the diffusion coefficient
    q_small = 1.0e-12
    expected = q_small * d / sqrt(2 + 4δ^2)
    @test transverse_dispersion(model, q_small, D1, n) ≈ expected rtol = 1.0e-6
    @test transverse_dispersion(model, q_small, D2, n) ≈ expected rtol = 1.0e-6

    # Large Péclet numbers: D_T ≈ n D Pe^β, so that the ratio between two species tends to
    # (D₁/D₂)^(1-β); the species with the larger diffusion coefficient disperses more
    q_large = 1.0
    ratio = transverse_dispersion(model, q_large, D1, n) / transverse_dispersion(model, q_large, D2, n)
    @test ratio ≈ (D1 / D2)^(1 - 0.5) rtol = 1.0e-3
    @test transverse_dispersion(model, q, D1, n) > transverse_dispersion(model, q, D2, n)

    # Limit for a species without diffusion: D_T ≈ n D^(1-β) (v d)^β for D → 0, which tends to
    # zero for β < 1 and to |q| d for β = 1
    @test transverse_dispersion(model, q, 0.0, n) == 0
    v = q / n
    @test transverse_dispersion(model, q, 1.0e-30, n) ≈ n * (1.0e-30)^0.5 * (v * d)^0.5 rtol = 1.0e-6
    linear_limit = CompoundSpecific(; grain_size=d, β=1.0)
    @test transverse_dispersion(linear_limit, q, 0.0, n) ≈ q * d
    @test transverse_dispersion(linear_limit, q, 1.0e-30, n) ≈ q * d rtol = 1.0e-9

    # Invalid parameters
    @test_throws ArgumentError Dispersivity(; longitudinal=-1.0e-3)
    @test_throws ArgumentError Dispersivity(; longitudinal=Inf)
    @test_throws ArgumentError Dispersivity(; longitudinal=1.0e-3, transverse=-1.0e-4)
    @test_throws ArgumentError CompoundSpecific(; grain_size=0.0)
    @test_throws ArgumentError CompoundSpecific(; grain_size=d, δ=0.0)
    @test_throws ArgumentError CompoundSpecific(; grain_size=d, β=0.0)
    @test_throws ArgumentError CompoundSpecific(; grain_size=d, β=1.5)
end
