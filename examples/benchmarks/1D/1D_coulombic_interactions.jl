#=
# Coulombic interactions in a flow-through column

When an electrolyte is transported through a porous medium without applied current, ions
with different diffusion coefficients tend to separate. The resulting charge separation
generates an electric field (diffusion potential), which slows down the faster ions and
accelerates the slower ones, so that the pore water remains electroneutral. The role of these
Coulombic interactions in flow-through porous media is discussed by
[Rolle et al. (2018)](@ref coulombic-references). In this example, the concentrations computed
with the Nernst–Planck model (NP), which accounts for Coulombic interactions, and with a
single-species model (SSM), in which each ion is transported independently, are compared with
analytical solutions, together with the diffusion potential.

A column of length ``L`` = 10 cm (porosity ``n`` = 0.4, tortuosity factor ``\tau`` = 0.5,
hydraulic conductivity ``K_h`` = 10⁻⁵ m/s) initially contains a MgCl₂ solution with
``c_b`` = 0.1 mol/m³ of Mg²⁺. A head difference of 0.8 mm drives a Darcy flux
``q`` = 8 × 10⁻⁸ m/s, i.e. a pore-water velocity ``v = q/n`` = 2 × 10⁻⁷ m/s. From ``t = 0``,
a MgCl₂ solution with ``c_0`` = 10 mol/m³ of Mg²⁺ enters the column from a reservoir at
``x = 0``, and the pore water leaves the column through an [`Outflow`](@ref) boundary at
``x = L``. The diffusion coefficient of Cl⁻ in water is almost three times that of Mg²⁺.

## Analytical solutions

In the SSM, each ion ``i`` is transported by advection and diffusion with its own diffusion
coefficient ``D_i``. In the NP model, the concentrations of an electroneutral solution of a
single binary electrolyte are ``c_i = \nu_i c``, where ``c`` is the concentration of the
electrolyte and ``\nu_i`` are the stoichiometric coefficients (``\nu_\mathrm{Mg} = 1``,
``\nu_\mathrm{Cl} = 2``). The condition of zero current, ``\sum_i z_i J_i = 0``, implies that
the electrolyte is transported with the diffusion coefficient

```math
D_e = \frac{(z_1 - z_2) D_1 D_2}{z_1 D_1 - z_2 D_2},
```

where the indices 1 and 2 denote the cation and the anion, and that the potential relative
to the inlet is

```math
\phi(x, t) - \phi(0, t) = -\beta \frac{R T}{F} \ln \frac{c(x, t)}{c_0},
\qquad \beta = \frac{\sum_i z_i \nu_i D_i}{\sum_i z_i^2 \nu_i D_i},
```

where ``R`` is the gas constant, ``T`` the temperature and ``F`` the Faraday constant. The
dimensionless coefficient ``\beta`` equals ``\sum_i t_i / z_i``, with
``t_i = z_i^2 \nu_i D_i / \sum_j z_j^2 \nu_j D_j`` the transference number of ion ``i``.
For MgCl₂, ``\beta \approx -0.385``; it is negative because Cl⁻ diffuses faster than Mg²⁺,
so that the potential decreases toward the more dilute pore water.

In both cases, the concentration in a semi-infinite column is given by the solution of
[Ogata and Banks (1961)](@ref coulombic-references), with ``D = D_i`` or ``D = D_e``:

```math
\frac{c - c_b}{c_0 - c_b} = \frac{1}{2} \left[
\operatorname{erfc}\left( \frac{x - v t}{2 \sqrt{\tau D t}} \right)
+ \exp\left( \frac{v x}{\tau D} \right)
\operatorname{erfc}\left( \frac{x + v t}{2 \sqrt{\tau D t}} \right) \right].
```

The profiles are compared up to 48 h, while the column can be regarded as semi-infinite;
the breakthrough curves at the outlet are not compared with this solution.

In SimEK, the NP model is computed with the [`Electroneutrality`](@ref) formulation and
the SSM with the [`Laplace`](@ref) formulation (uniform conductivity). The potential is fixed
at the inlet; because no current crosses the outflow boundary, the current density is zero
along the column, and the Laplace formulation yields a uniform potential, so that the ions
do not migrate.

The example script can be run from the repository root:

```console
julia --project=examples examples/benchmarks/1D/1D_coulombic_interactions.jl
```
=#

using SimEK
using Plots
using Printf
using SpecialFunctions: erfc, erfcx
default(; guidefontsize=13, tickfontsize=11, legendfontsize=10, linewidth=2)   # titles: default size

output = joinpath(@__DIR__, "output") #src
mkpath(output) #src

L = 0.1                                # column length (m)
porosity, tortuosity = 0.4, 0.5
K_h = 1.0e-5                           # hydraulic conductivity (m/s)
Δh = 8.0e-4                            # head difference (m)
cb, c0 = 0.1, 10.0                     # Mg²⁺ initially in the column and in the inflow (mol/m³)
times = collect(2.0:2.0:288.0) .* 3600 # output times (s), every 2 h for 12 d
profile_times = [16.0, 32.0, 48.0] .* 3600

ions = [Species("Mg+2", 2, 0.705e-9), Species("Cl-", -1, 2.03e-9)]
labels = Dict("Mg+2" => "Mg²⁺", "Cl-" => "Cl⁻")
mgcl2(c) = Dict("Mg+2" => c, "Cl-" => 2c)

function column(potential)
    return Model1D(;
        length=L,
        grid=collect(range(0, L; length=401)),   # uniform, 0.25 mm
        species=ions,
        initial=mgcl2(cb),
        left=Reservoir(mgcl2(c0); potential=0.0, head=Δh),
        right=Outflow(),
        potential,
        porosity,
        tortuosity,
        hydraulic_conductivity=K_h,
    )
end
np = column(Electroneutrality())
display(np) #src
println() #src
#md np

# The same column described by the SSM:
ssm = column(Laplace())
cases = (("NP", np, :solid), ("SSM", ssm, :dash))
elapsed = @elapsed for (_, model, _) in cases
    run!(model, times; progress=false)
end
@printf("Run time: %.1f s\n\n", elapsed)

# The analytical solutions, with the second term of the Ogata–Banks solution written with
# the scaled complementary error function to avoid overflow:
v = darcy_flow(np, times[end]) / porosity                          # pore-water velocity (m/s)
z, D, ν = [s.z for s in ions], [s.D for s in ions], [1, 2]
D_e = (z[1] - z[2]) * D[1] * D[2] / (z[1] * D[1] - z[2] * D[2])     # electrolyte (m²/s)
β = sum(z .* ν .* D) / sum(z .^ 2 .* ν .* D)                       # diffusion potential coefficient
RT_F = GAS_CONSTANT * 298.15 / FARADAY

function ogata_banks(x, t, D)
    Dp = tortuosity * D
    a, b = (x - v * t) / (2sqrt(Dp * t)), (x + v * t) / (2sqrt(Dp * t))
    return cb + (c0 - cb) / 2 * (erfc(a) + exp(-a^2) * erfcx(b))
end
potential_exact(x, t) = -β * RT_F * log(ogata_banks(x, t, D_e) / c0)

@printf(
    "Pore-water velocity v = %.3g m/s, Péclet number of the electrolyte v L/(τ D_e) = %.0f\n",
    v,
    v * L / (tortuosity * D_e)
)
@printf("Diffusion coefficients: Mg²⁺ %.3g, Cl⁻ %.3g, electrolyte D_e = %.3g m²/s\n", D[1], D[2], D_e)
@printf("β = %.4f; potential for c = c_b: %.1f mV\n\n", β, -β * RT_F * log(cb / c0) * 1000)
#md nothing #hide

# The deviations from the analytical solutions are given relative to the inflow
# concentration of each ion, and to the largest potential difference.
x = coordinates(np)
println("  t (h)   NP: Mg²⁺       Cl⁻          φ   SSM: Mg²⁺        Cl⁻")
for t in profile_times
    function deviation(model, k, Dk)
        c = concentration(model, ions[k].name, t)
        return maximum(abs.(c .- ν[k] .* ogata_banks.(x, t, Dk))) / (ν[k] * c0)
    end
    φ, φ_exact = electric_potential(np, t), potential_exact.(x, t)
    @printf(
        "%7.0f   %10.2e %10.2e %10.2e   %10.2e %10.2e\n",
        t / 3600,
        deviation(np, 1, D_e),
        deviation(np, 2, D_e),
        maximum(abs.(φ .- φ_exact)) / maximum(abs, φ_exact),
        deviation(ssm, 1, D[1]),
        deviation(ssm, 2, D[2])
    )
end

# In the SSM, the pore water does not remain electroneutral:
t = profile_times[end]
for (case, model, _) in cases
    charge = 2 .* concentration(model, "Mg+2", t) .- concentration(model, "Cl-", t)
    @printf(
        "Largest charge imbalance |Σ zᵢcᵢ| / (2c₀) at %.0f h, %-3s: %.2e\n",
        t / 3600,
        case,
        maximum(abs, charge) / (2c0)
    )
end
#md nothing #hide

# The figure shows (a) the concentration profiles after 48 h computed with the NP model and
# the SSM, (b) the electric potential at three times and (c) the breakthrough curves, i.e.
# the concentrations at the outflow boundary, ``c(L, t)``. In the NP model, the relative
# concentrations of Mg²⁺ and Cl⁻ coincide, and the front spreads with the diffusion
# coefficient of the electrolyte, which lies between those of the two ions. In the SSM, Cl⁻
# arrives at the outlet earlier and Mg²⁺ later than the electrolyte in the NP model.
colors = ["#0072B2", "#D55E00"]                   # ions (Okabe–Ito palette, colour-blind safe)
time_colors = ["#000000", "#CC79A7", "#009E73"]   # output times
marker = (; markerstrokewidth=0, markersize=3.5)
points = 1:16:length(x)
# (a) Concentrations; the analytical solutions are drawn first, below the lines
p1 = plot(;
    title=@sprintf("(a) Concentration, t = %.0f h", t / 3600), xlabel="x (cm)", ylabel="c/cᵢₙ", legend=:topright
)
for k in eachindex(ions), (case, _, _) in cases
    Dk = case == "NP" ? D_e : D[k]
    scatter!(p1, x[points] .* 100, ogata_banks.(x[points], t, Dk) ./ c0; color=colors[k], label="", marker...)
end
for (k, s) in enumerate(ions), (case, model, style) in cases
    c = concentration(model, s.name, t) ./ (ν[k] * c0)
    plot!(p1, x .* 100, c; color=colors[k], linestyle=style, label="SimEK, $(labels[s.name]), $case")
end
scatter!(p1, [NaN], [NaN]; color=:gray, label="analytical", marker...)
# (b) Electric potential in the NP model
p2 = plot(; title="(b) Electric potential, NP", xlabel="x (cm)", ylabel="φ (mV)", legend=:topright)
for (k, tk) in enumerate(profile_times)
    scatter!(p2, x[points] .* 100, potential_exact.(x[points], tk) .* 1000; color=time_colors[k], label="", marker...)
end
for (k, tk) in enumerate(profile_times)
    label = @sprintf("SimEK, t = %.0f h", tk / 3600)
    plot!(p2, x .* 100, electric_potential(np, tk) .* 1000; color=time_colors[k], label)
end
scatter!(p2, [NaN], [NaN]; color=:gray, label="analytical", marker...)
# (c) Breakthrough curves
breakthrough(model, name) = [concentration(model, name, tk)[end] for tk in times]
p3 = plot(; title="(c) Outlet, x = L", xlabel="t (d)", ylabel="c/cᵢₙ", legend=:bottomright)
for (k, s) in enumerate(ions), (case, model, style) in cases
    c = breakthrough(model, s.name) ./ (ν[k] * c0)
    plot!(p3, times ./ 86400, c; color=colors[k], linestyle=style, label="SimEK, $(labels[s.name]), $case")
end
figure = plot(p1, p2, p3; layout=@layout([a b; c _]), size=(1000, 800), margin=5Plots.mm)
savefig(figure, joinpath(output, "1D_coulombic_interactions.png")) #src
println("\nFigure saved in ", joinpath(output, "1D_coulombic_interactions.png")) #src
#md figure

#=
## [References](@id coulombic-references)

Ogata, A., Banks, R.B., 1961. A solution of the differential equation of longitudinal
dispersion in porous media. U.S. Geological Survey Professional Paper 411-A, A1–A7.
[https://doi.org/10.3133/pp411A](https://doi.org/10.3133/pp411A)

Rolle, M., Sprocati, R., Masi, M., Jin, B., Muniruzzaman, M., 2018. Nernst–Planck-based
description of transport, Coulombic interactions, and geochemical reactions in porous
media: Modeling approach and benchmark experiments. Water Resour. Res. 54, 3176–3195.
[https://doi.org/10.1002/2017WR022344](https://doi.org/10.1002/2017WR022344)
=#
