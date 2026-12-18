#=
# Coulombic interactions in a flow-through column

When an electrolyte is transported through a porous medium in the absence of an applied current, 
ions with different diffusion coefficients tend to migrate at different rates, 
giving rise to charge separation. The resulting diffusion potential generates an electric field 
that retards faster ions and accelerates slower ones, thereby maintaining local electroneutrality 
in the pore water. The role of these Coulombic interactions in solute transport through porous media 
is discussed by [Rolle et al. (2018)](@ref coulombic-references). 
In this example, the concentration profiles obtained with the Nernst–Planck model (NP), which accounts 
for Coulombic interactions, and the single-species model (SSM), which treats each ion independently, 
are compared with the corresponding analytical solutions. The resulting diffusion potential is also examined.

A column of length ``L`` = 10 cm (porosity ``n`` = 0.4, tortuosity factor ``\tau`` = 0.5,
hydraulic conductivity ``K_h`` = 10⁻⁵ m/s) initially contains a MgCl₂ solution with
``c_b`` = 0.1 mol/m³ of Mg²⁺. A hydraulic head gradient of 8 × 10⁻³, imposed across the
column, drives a Darcy flux
``q`` = 8 × 10⁻⁸ m/s, i.e. a pore-water velocity ``v = q/n`` = 2 × 10⁻⁷ m/s. From ``t = 0``,
a MgCl₂ solution with ``c_0`` = 10 mol/m³ of Mg²⁺ enters the column at ``x = 0``, 
and the pore water leaves the column at ``x = L``. 
The diffusion coefficient of Cl⁻ in water is almost three times the coefficient of Mg²⁺.

## Analytical solutions

In the SSM, each ion ``i`` is transported by advection and diffusion with its own diffusion
coefficient ``D_i``. In the NP model, the concentrations of an electroneutral solution of a
single binary electrolyte are ``c_i = \nu_i c``, where ``c`` is the concentration of the
electrolyte and ``\nu_i`` are the stoichiometric coefficients (``\nu_\mathrm{Mg} = 1``,
``\nu_\mathrm{Cl} = 2``). The condition of zero current, ``\sum_i z_i J_i = 0``, implies that
the electrolyte is transported with the following diffusion coefficient:

```math
D_e = \frac{(z_1 - z_2) D_1 D_2}{z_1 D_1 - z_2 D_2},
```

where the indices 1 and 2 denote the cation and the anion, and that the potential relative
to the inlet is:

```math
\phi(x, t) - \phi(0, t) = -\frac{\sum_i z_i \nu_i D_i}{\sum_i z_i^2 \nu_i D_i}
\frac{R T}{F} \ln \frac{c(x, t)}{c_0},
```

where ``R`` is the gas constant, ``T`` the temperature and ``F`` the Faraday constant.

In both cases, the concentration in a semi-infinite column is given by the solution of
[Ogata and Banks (1961)](@ref coulombic-references), with ``D = D_i`` or ``D = D_e``:

```math
\frac{c - c_b}{c_0 - c_b} = \frac{1}{2} \left[
\operatorname{erfc}\left( \frac{x - v t}{2 \sqrt{\tau D t}} \right)
+ \exp\left( \frac{v x}{\tau D} \right)
\operatorname{erfc}\left( \frac{x + v t}{2 \sqrt{\tau D t}} \right) \right].
```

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
i_h = 8.0e-3                           # hydraulic head gradient (–)
cb, c0 = 0.1, 10.0                     # Mg²⁺ initially in the column and in the inflow (mol/m³)
times = collect(2.0:2.0:288.0) .* 3600 # output times (s), every 2 h for 12 d
profile_times = [16.0, 32.0, 48.0] .* 3600

ions = [Species("Mg+2", 2, 0.705e-9), Species("Cl-", -1, 2.03e-9)]
labels = Dict("Mg+2" => "Mg²⁺", "Cl-" => "Cl⁻")
mgcl2(c) = Dict("Mg+2" => c, "Cl-" => 2c)

#md nothing #hide

# Define the geometry and the mesh (uniform grid of 0.25 mm)
geometry = Geometry1D()
add_domain!(geometry, Interval1D(0.0, L))
grid = mesh(geometry; h=2.5e-4)
medium = PorousMedium(; porosity, tortuosity, hydraulic_conductivity=K_h)

# Creates the 1D model. The potential is fixed at 0 V at the inlet, and the pore water leaves 
# the column through an outflow boundary, with head set to 0 m.
function column(potential)
    return Model1D(
        grid;
        species=ions,
        initial=mgcl2(cb),
        medium,
        boundaries=(left=Reservoir(mgcl2(c0); potential=0.0, head=i_h * L), right=Outflow()),
        potential,
    )
end
np = column(Electroneutrality())
solve_flow!(np)                 # steady water flow, solved before the transport
display(np) #src
println() #src
#md np

# The same column described by the SSM:
ssm = column(Laplace())
solve_flow!(ssm)
cases = (("NP", np, :solid), ("SSM", ssm, :dot))
for (name, model, _) in cases #src
    println(name) #src
    run!(model, times) #src
end #src
#md for (_, model, _) in cases
#md     run!(model, times; progress=false)
#md end

# The analytical solutions, with the second term of the Ogata–Banks solution written with
# the scaled complementary error function to avoid overflow:
v = darcy_flow(np) / porosity                                      # pore-water velocity (m/s)
z, D, ν = [s.z for s in ions], [s.D for s in ions], [1, 2]
D_e = (z[1] - z[2]) * D[1] * D[2] / (z[1] * D[1] - z[2] * D[2])     # electrolyte (m²/s)
RT_F = GAS_CONSTANT * 298.15 / FARADAY
diffusion_potential(c) = -sum(z .* ν .* D) / sum(z .^ 2 .* ν .* D) * RT_F * log(c / c0)   # relative to the inlet (V)

function ogata_banks(x, t, D)
    Dp = tortuosity * D
    a, b = (x - v * t) / (2sqrt(Dp * t)), (x + v * t) / (2sqrt(Dp * t))
    return cb + (c0 - cb) / 2 * (erfc(a) + exp(-a^2) * erfcx(b))
end
potential_exact(x, t) = diffusion_potential(ogata_banks(x, t, D_e))
x = coordinates(np) #hide

@printf(
    "Pore-water velocity v = %.3g m/s, Péclet number of the electrolyte v L/(τ D_e) = %.0f\n",
    v,
    v * L / (tortuosity * D_e)
)
@printf("Diffusion coefficients: Mg²⁺ %.3g, Cl⁻ %.3g, electrolyte D_e = %.3g m²/s\n", D[1], D[2], D_e)
@printf("Potential for c = c_b: %.1f mV\n\n", diffusion_potential(cb) * 1000)
#md nothing #hide

# The deviations from the analytical solutions are given relative to the inflow #src
# concentration of each ion, and to the largest potential difference. #src
println("  t (h)   NP: Mg²⁺       Cl⁻          φ   SSM: Mg²⁺        Cl⁻") #src
for t in profile_times #src
    function deviation(model, k, Dk) #src
        c = concentration(model, ions[k].name, t) #src
        return maximum(abs.(c .- ν[k] .* ogata_banks.(x, t, Dk))) / (ν[k] * c0) #src
    end #src
    φ, φ_exact = electric_potential(np, t), potential_exact.(x, t) #src
    @printf( #src
        "%7.0f   %10.2e %10.2e %10.2e   %10.2e %10.2e\n", #src
        t / 3600, #src
        deviation(np, 1, D_e), #src
        deviation(np, 2, D_e), #src
        maximum(abs.(φ .- φ_exact)) / maximum(abs, φ_exact), #src
        deviation(ssm, 1, D[1]), #src
        deviation(ssm, 2, D[2]) #src
    ) #src
end #src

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

# The figure shows (a) the breakthrough curves, (b) the electric potential and (d) the
# current density at three times, (c) the concentration profiles after 48 h, and the
# diffusive and electromigration fluxes of (e) Mg²⁺ and (f) Cl⁻ after 48 h, computed with
# [`species_flux`](@ref). In the NP model, the normalized concentration profiles of Mg²⁺
# and Cl⁻ coincide,the current density is zero throughout the column, and the
# electromigration flux accelerates Mg²⁺ and retards Cl⁻. 
# In the SSM, the potential is uniform and the electromigration flux is therefore zero. 
# Each ion therefore diffuses independently according to its own diffusion coefficient, 
# and the two ions reach the outlet at different times. 
# The resulting current density is not uniform, indicating that
# charge conservation is not satisfied. The advective flux, ``q \bar{c}``, is not shown.

#hide-begin
colors = ["#0072B2", "#D55E00"]                   # ions (Okabe–Ito palette, colour-blind safe)
light_colors = ["#56B4E9", "#E69F00"]             # ions, electromigration fluxes
time_colors = ["#000000", "#CC79A7", "#009E73"]   # output times
marker = (; markerstrokewidth=0, markersize=3.5)
points = 1:16:length(x)
xm = (x[1:(end - 1)] .+ x[2:end]) ./ 2           # midpoints between the nodes (fluxes)
time_label(tk) = @sprintf("t = %.0f h", tk / 3600)
# Vertical range with space for a legend above the curves
function headroom(curves, f)
    return (lo=minimum(minimum, curves); hi=maximum(maximum, curves); (lo - 0.05(hi - lo), hi + f * (hi - lo)))
end

# (a) Breakthrough curves
breakthrough(model, name) = [concentration(model, name, tk)[end] for tk in times]
p1 = plot(; title="(a) Outlet, x = L", xlabel="t (d)", ylabel=raw"$c/c_\mathrm{in}$", legend=:bottomright)
for (k, s) in enumerate(ions), (case, model, style) in cases
    c = breakthrough(model, s.name) ./ (ν[k] * c0)
    plot!(p1, times ./ 86400, c; color=colors[k], linestyle=style, label="SimEK, $(labels[s.name]), $case")
end

# (b) Electric potential
φ_np = [electric_potential(np, tk) .* 1000 for tk in profile_times]
p2 = plot(;
    title="(b) Electric potential", xlabel="x (cm)", ylabel="φ (mV)", ylims=headroom(φ_np, 0.7), legend=:topright
)
for (k, tk) in enumerate(profile_times)
    scatter!(p2, x[points] .* 100, potential_exact.(x[points], tk) .* 1000; color=time_colors[k], label="", marker...)
end
for (k, tk) in enumerate(profile_times)
    plot!(p2, x .* 100, φ_np[k]; color=time_colors[k], label="SimEK, NP, $(time_label(tk))")
end
for (k, tk) in enumerate(profile_times)
    label = k == 1 ? "SimEK, SSM" : ""
    plot!(p2, x .* 100, electric_potential(ssm, tk) .* 1000; color=:black, linestyle=:dot, label)
end
scatter!(p2, [NaN], [NaN]; color=:gray, label="analytical", marker...)

# (c) Concentrations
p3 = plot(;
    title="(c) Concentration, $(time_label(t))", xlabel="x (cm)", ylabel=raw"$c/c_\mathrm{in}$", legend=:topright
)
for k in eachindex(ions), (case, _, _) in cases
    Dk = case == "NP" ? D_e : D[k]
    scatter!(p3, x[points] .* 100, ogata_banks.(x[points], t, Dk) ./ c0; color=colors[k], label="", marker...)
end
for (k, s) in enumerate(ions), (case, model, style) in cases
    c = concentration(model, s.name, t) ./ (ν[k] * c0)
    plot!(p3, x .* 100, c; color=colors[k], linestyle=style, label="SimEK, $(labels[s.name]), $case")
end
scatter!(p3, [NaN], [NaN]; color=:gray, label="analytical", marker...)

# (d) Current density
i_ssm = [current_density(ssm, tk) .* 1000 for tk in profile_times]
p4 = plot(;
    title="(d) Current density", xlabel="x (cm)", ylabel="i (mA m⁻²)", ylims=headroom(i_ssm, 0.7), legend=:topright
)
for (k, tk) in enumerate(profile_times)
    label = k == 1 ? "SimEK, NP" : ""
    plot!(p4, xm .* 100, current_density(np, tk) .* 1000; color=:black, label)
end
for (k, tk) in enumerate(profile_times)
    plot!(p4, xm .* 100, i_ssm[k]; color=time_colors[k], linestyle=:dot, label="SimEK, SSM, $(time_label(tk))")
end

# (e, f) Diffusive and electromigration fluxes of each ion
function flux_panel(k, title)
    name = ions[k].name
    np_flux, ssm_flux = species_flux(np, name, t), species_flux(ssm, name, t)
    curves = [np_flux.diffusion, np_flux.electromigration, ssm_flux.diffusion] .* 1e9
    p = plot(;
        title="$title $(labels[name]) fluxes, $(time_label(t))",
        xlabel="x (cm)",
        ylabel="J (nmol m⁻² s⁻¹)",
        ylims=headroom([curves; [[0.0]]], 0.7),
        legend=:topright,
    )
    plot!(p, xm .* 100, curves[1]; color=colors[k], label="SimEK, diffusion, NP")
    plot!(p, xm .* 100, curves[2]; color=light_colors[k], label="SimEK, electromigration, NP")
    plot!(p, xm .* 100, curves[3]; color=colors[k], linestyle=:dot, label="SimEK, diffusion, SSM")
    plot!(
        p,
        xm .* 100,
        ssm_flux.electromigration .* 1e9;
        color=light_colors[k],
        linestyle=:dot,
        label="SimEK, electromigration, SSM",
    )
    return p
end
p5, p6 = flux_panel(1, "(e)"), flux_panel(2, "(f)")
figure = plot(p1, p2, p3, p4, p5, p6; layout=(3, 2), size=(1000, 1200), margin=5Plots.mm)
savefig(figure, joinpath(output, "1D_coulombic_interactions.png")) #src
println("\nFigure saved in ", joinpath(output, "1D_coulombic_interactions.png")) #src
#hide-end
#md figure #hide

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
