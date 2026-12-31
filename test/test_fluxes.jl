# Unit tests of the Scharfetter–Gummel flux, sg_flux(D, z, c_k, c_l, Δψ, qh) = h J_kl.

using Test
using SimEK

@testset "Scharfetter–Gummel flux" begin
    D₀ = 1.0e-9   # m² s⁻¹

    @testset "Steady profiles between two nodes" begin
        # For a uniform field and a uniform water flux q, the steady profile between two nodes is
        #     c(s) = A + C exp(−x s),   s = ξ / h ∈ [0, 1],   x = z Δψ − q h / D,
        # and the flux is h J = −D x A (own derivation). The Scharfetter–Gummel flux reproduces it
        # exactly. The flux is linear in the concentrations of the two nodes, and two different
        # profiles therefore determine both of its coefficients.
        for z in (-2, 0, 1), Δψ in (-20.0, -0.5, 1.0e-3, 3.0), qh in (-20.0, 0.0, 2.0) .* D₀
            x = z * Δψ - qh / D₀
            iszero(x) && continue
            flux(A, C) = sg_flux(D₀, z, A + C, A + C * exp(-x), Δψ, qh)
            @test all(isapprox(flux(A, C), -D₀ * x * A; rtol=1.0e-10) for (A, C) in ((1.0, 2.0), (2.0, -0.5)))
        end
        # Without a potential difference, or for a neutral species, the flux follows Fick's law
        @test sg_flux(D₀, 1, 3.0, 1.0, 0.0) == sg_flux(D₀, 0, 3.0, 1.0, 25.0) == D₀ * (3.0 - 1.0)
        # Without diffusion, the flux is the upwind advective flux
        @test sg_flux(0.0, 1, 3.0, 1.0, 5.0, 2.0) == 2.0 * 3.0
        @test sg_flux(0.0, 1, 3.0, 1.0, 5.0, -2.0) == -2.0 * 1.0
        @test sg_flux(0.0, 1, 3.0, 1.0, 5.0) == 0
    end

    @testset "Derivatives" begin
        # Comparison with central differences, from diffusion to upwinding and for a zero diffusion coefficient
        c_k, c_l, δ = 3.0, 1.0, 1.0e-4
        difference(f) = (f(δ) - f(-δ)) / 2δ
        for D in (0.0, D₀), z in (-2, 1), Δψ in (-40.0, 0.0, 1.0e-4, 1.0), qh in (0.0, 2.0e-9)
            expected = (
                difference(x -> sg_flux(D, z, c_k + x, c_l, Δψ, qh)),
                difference(x -> sg_flux(D, z, c_k, c_l + x, Δψ, qh)),
                difference(x -> sg_flux(D, z, c_k, c_l, Δψ + x, qh)),
            )
            derivatives = SimEK.sg_flux_derivatives(D, z, c_k, c_l, Δψ, qh)
            @test all(isapprox.(derivatives, expected; rtol=1.0e-6, atol=1.0e-16))
        end
    end

    @testset "Monotonicity" begin
        # The flux does not decrease with c_k and does not increase with c_l for every field strength.
        # This property (non-negative Bernoulli coefficients) gives the non-negativity of the
        # concentrations with implicit time integration. For |x| > 50, VoronoiFVM sets the downstream
        # coefficient to zero (B(50) ≈ 1e-20).
        for x in (-700.0, -40.0, -1.0e-8, 0.0, 1.0, 40.0, 700.0)
            J_k, J_l = sg_flux(D₀, 1, 1.0, 0.0, x), sg_flux(D₀, 1, 0.0, 1.0, x)
            @test abs(x) > 50 ? J_k >= 0 >= J_l : J_k > 0 > J_l
        end
    end

    @testset "Accuracy for large concentration ratios" begin
        # Concentration ratio e^|x| across one edge (5e8 for |x| = 20, 2e17 for |x| = 40),
        # slightly away from Boltzmann equilibrium, so that the two terms of the flux nearly
        # cancel. The reference is the same expression evaluated in BigFloat arithmetic.
        bernoulli(x) = x / expm1(x)
        for x in (-40.0, -20.0, 20.0, 40.0)
            c_l = exp(-x) * (1 + 1.0e-6)
            reference = D₀ * (bernoulli(big(x)) - bernoulli(big(-x)) * big(c_l))
            @test sg_flux(D₀, 1, 1.0, c_l, x) ≈ Float64(reference) rtol = 1.0e-8
        end
    end
end
