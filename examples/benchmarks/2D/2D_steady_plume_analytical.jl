#=
# Coulombic interactions in a two-dimensional plume

A solution injected through part of the inlet of a flow-through system forms a plume that 
spreads transversely by diffusion and mechanical dispersion. In the plume, 
the electric field that maintains electroneutrality couples the transport of the ions, 
causing their transverse spreading to differ from that of uncharged solutes with the 
same diffusion coefficients.

In this benchmark, the steady-state distribution of a NaCl plume in a homogeneous porous 
medium is computed using two approaches: the Nernst–Planck model (NP), which accounts for 
Coulombic interactions between ions, and a single-species model (SSM), which transports 
each ion independently. The results are compared with analytical solutions.

The section is ``L`` = 1 m long and ``H`` = 12 cm high, with porosity ``n`` = 0.41, 
tortuosity factor ``\tau`` = 0.41, hydraulic conductivity ``K_h`` = 1.27 × 10⁻² m/s, and
the longitudinal and transverse dispersivities ``\alpha_L`` = 0.5 mm and ``\alpha_T`` =
0.05 mm. 

A uniform flow along ``x`` crosses the section with the seepage velocity ``v`` =
1 m/d and the Darcy flux ``q = n v``. The section initially contains a NaCl solution of
``c_b`` = 0.1 mol/m³. The same solution enters through the inlet at ``x = 0``, except between
``y = a`` = 5.5 cm and ``y = b`` = 6.5 cm, where a solution of ``c_0`` = 1 mol/m³ enters. The
water leaves the section at ``x = L``. 
The diffusion coefficient of Cl⁻ in water is about 1.5 times that of Na⁺.

## Analytical solutions

In SimEK, the molar flux of species ``i`` per unit bulk area (mol m⁻² s⁻¹) is

```math
\mathbf{J}_i = \mathbf{q} c_i - (D_i^* \mathbf{I} + \mathbf{D}_D) \nabla c_i
- D_i^* z_i c_i \frac{F}{R T} \nabla \phi,
```

where ``c_i`` is the concentration in the pore water, ``D_i^* = n \tau D_i`` the effective
diffusion coefficient, ``D_i`` the diffusion coefficient in water, ``z_i`` the charge number,
``\phi`` the electric potential, ``R`` the gas constant, ``T`` the temperature and ``F`` the
Faraday constant. The mechanical dispersion tensor ``\mathbf{D}_D`` has the components
``\alpha_L |\mathbf{q}|`` along the flow and ``\alpha_T |\mathbf{q}|`` in the transverse direction, 
with the same value for both ions.

In the SSM, each ion is transported with its own diffusion coefficient. In the NP model,
electroneutrality requires equal concentrations of Na⁺ and Cl⁻,
``c_\mathrm{Na} = c_\mathrm{Cl} = c``. Because the mechanical dispersion tensor is the same
for both ions and does not enter the electromigration term, the condition of zero current,
``\mathbf{J}_\mathrm{Na} - \mathbf{J}_\mathrm{Cl} = 0``, is satisfied everywhere by the
potential

```math
\phi - \phi_\mathrm{ref} = -\frac{D_\mathrm{Na} - D_\mathrm{Cl}}{D_\mathrm{Na} + D_\mathrm{Cl}}
\frac{R T}{F} \ln \frac{c}{c_\mathrm{ref}},
```

where ``\phi_\mathrm{ref}`` and ``c_\mathrm{ref}`` are the potential and the concentration at
a reference point. With this potential, NaCl is transported with the mechanical dispersion
tensor of the ions and with the effective diffusion coefficient

```math
D_e^* = \frac{2 D_\mathrm{Na}^* D_\mathrm{Cl}^*}{D_\mathrm{Na}^* + D_\mathrm{Cl}^*}.
```

At steady state, and if the longitudinal dispersion is neglected compared with advection,
the concentration satisfies ``q \, \partial c / \partial x = D_T \, \partial^2 c / \partial y^2``,
where ``D_T = D^* + \alpha_T q`` is the transverse hydrodynamic dispersion coefficient, with
``D^* = D_e^*`` in the NP model and ``D^* = D_i^*`` in the SSM. This equation has the form of
the one-dimensional diffusion equation, substituting time with ``x / q`` 
([Domenico and Palciauskas, 1982](@ref plume-references)). For the source between
``y = a`` and ``y = b``, the no-flow boundaries at ``y = 0`` and ``y = H`` are represented
by successive reflections of the source ([Crank, 1975](@ref plume-references)), 
and the solution is:

```math
\frac{c - c_b}{c_0 - c_b} = \frac{1}{2} \sum_{m=-\infty}^{\infty} \left[
\operatorname{erf}\left( \frac{y - a + 2 m H}{s} \right)
- \operatorname{erf}\left( \frac{y - b + 2 m H}{s} \right)
+ \operatorname{erf}\left( \frac{y + b + 2 m H}{s} \right)
- \operatorname{erf}\left( \frac{y + a + 2 m H}{s} \right) \right],
\qquad s = 2 \sqrt{\frac{D_T x}{q}}.
```

In SimEK, the NP model uses the [`Electroneutrality`](@ref) formulation of the potential, and
the SSM the [`Laplace`](@ref) formulation (uniform conductivity). Since no current is applied, 
the Laplace formulation yields a uniform potential, and the ions do not
migrate. The steady states are computed by [`steady_state!`](@ref).

The example script can be run from the repository root:

```console
julia --project=examples examples/benchmarks/2D/2D_steady_plume_analytical.jl
```
=#

using SimEK
using Plots
using Printf
using SpecialFunctions: erf
default(; guidefontsize=13, colorbar_titlefontsize=13, tickfontsize=11, legendfontsize=10, linewidth=2)   # titles: default size

output = joinpath(@__DIR__, "output") #src
mkpath(output) #src

L, H = 1.0, 0.12                       # length and height of the section (m)
a, b = 0.055, 0.065                    # ends of the source on the inlet (m)
porosity, tortuosity = 0.41, 0.41
α_L, α_T = 5.0e-4, 5.0e-5              # longitudinal and transverse dispersivities (m)
v = 1.0 / 86400                        # seepage velocity (m/s)
q = porosity * v                       # Darcy flux (m/s)
cb, c0 = 0.1, 1.0                      # NaCl in the section and in the source (mol/m³)
profile_x = [0.25, 0.5, 1.0]           # positions of the transverse profiles (m)

ions = [Species("Na+", 1, 1.33e-9), Species("Cl-", -1, 2.03e-9)]
labels = Dict("Na+" => "Na⁺", "Cl-" => "Cl⁻")
nacl(c) = Dict("Na+" => c, "Cl-" => c)

#md nothing #hide

# Geometry definition and mesh generation
geometry = Geometry2D(; thickness=0.01)
add_domain!(geometry, Rectangle(; width=L, height=H))
add_boundary!(geometry, :source, Segment((0.0, a), (0.0, b)))
grid = mesh(geometry; h=(0.005, 1.0e-3))
medium = PorousMedium(;
    porosity, tortuosity, hydraulic_conductivity=1.27e-2, dispersion=Dispersivity(; longitudinal=α_L, transverse=α_T)
)

# The Model2D is created as a function of the formulation for the electric potential
function section(potential)
    return Model2D(
        grid;
        species=ions,
        initial=nacl(cb),
        medium,
        boundaries=(source=Inflow(nacl(c0); water_flux=q), left=Inflow(nacl(cb); water_flux=q), right=Outflow()),
        potential,
    )
end
np = section(Electroneutrality())
display(np) #src
println() #src
#md np

# The SSM uses the `Laplace` formulation. The steady states of both models are then computed:
ssm = section(Laplace())
cases = (("NP", np, :solid), ("SSM", ssm, :dot))
for (name, model, _) in cases #src
    println(name) #src
    steady_state!(model) #src
end #src
#md for (_, model, _) in cases
#md     steady_state!(model; progress=false)
#md end

# Analytical solutions
D_star = [porosity * tortuosity * s.D for s in ions]      # effective diffusion (m²/s)
D_e = 2 * D_star[1] * D_star[2] / (D_star[1] + D_star[2]) # electrolyte (m²/s)
function plume(x, y, D)
    s = 2sqrt((D + α_T * q) * x / q)
    f = sum(
        erf((y - a + 2m * H) / s) - erf((y - b + 2m * H) / s) + erf((y + b + 2m * H) / s) - erf((y + a + 2m * H) / s)
        for m in -3:3
    )
    return cb + (c0 - cb) * f / 2
end
RT_F = GAS_CONSTANT * 298.15 / FARADAY
k = (ions[1].D - ions[2].D) / (ions[1].D + ions[2].D)
potential_exact(x, y) = -k * RT_F * log(plume(x, y, D_e) / plume(L, 0.0, D_e))

@printf("Darcy flux q = %.3g m/s; transverse dispersion coefficients (m²/s):\n", q)
@printf("  NP, electrolyte: %.3g; SSM, Na⁺: %.3g, Cl⁻: %.3g\n", D_e + α_T * q, (D_star .+ α_T * q)...)
#md nothing #hide

# The deviations from the analytical solutions on the transverse profiles are calculated #src
# relative to c₀, and to the largest potential difference. #src
y = collect(range(0, H; length=241)) #hide
println("  x (m)   NP: Na⁺          φ   SSM: Na⁺        Cl⁻") #src
for x in profile_x #src
    points = [(x, yk) for yk in y] #src
    deviation(model, name, D) = maximum(abs.(concentration(model, name; at=points) .- plume.(x, y, D))) / c0 #src
    φ, φ_exact = electric_potential(np; at=points), potential_exact.(x, y) #src
    @printf( #src
        "%7.2f   %10.2e %10.2e   %10.2e %10.2e\n", #src
        x, #src
        deviation(np, "Na+", D_e), #src
        maximum(abs.(φ .- φ_exact)) / maximum(abs, φ_exact), #src
        deviation(ssm, "Na+", D_star[1]), #src
        deviation(ssm, "Cl-", D_star[2]) #src
    ) #src
end #src

# The figure shows (a) the concentration of NaCl in the NP model, normalized by ``c_0`` and
# drawn as a colour map with the plot recipe of SimEK; (b) the transverse profiles of Na⁺ and
# (d) of the potential in the NP model at three distances from the inlet; and (c) the outlet
# profiles of Na⁺ and Cl⁻ in both models. The values on the profiles are interpolated by
# [`concentration`](@ref) and [`electric_potential`](@ref) with the keyword `at`. In the NP
# model, the profiles of Na⁺ and Cl⁻ coincide and lie between those of the two ions in the
# SSM: the electric field retards the transverse spreading of Cl⁻ and accelerates that of
# Na⁺. In the SSM, the potential is uniform. The differences between SimEK and the analytical
# solutions are of the order of 10⁻³ ``c_0``; they decrease as the grid spacing along the flow
# is refined, whereas a finer spacing across the flow has little effect.

#hide-begin
colors = ["#0072B2", "#D55E00"]                   # ions (Okabe–Ito palette, colour-blind safe)
x_colors = ["#000000", "#CC79A7", "#009E73"]      # positions of the profiles
marker = (; markerstrokewidth=0, markersize=3.5)
every = 1:6:length(y)                             # points of the analytical solutions
x_label(x) = @sprintf("x = %.2g m", x)
c_label = raw"$c/c_0$"                            # normalized concentration
profile(model, name, x) = concentration(model, name; at=[(x, yk) for yk in y])
ylims_profile = (2.0, 10.0)                       # transverse range of the profiles (cm)

# (a) Colour map of the normalized concentration
p1 = plot(
    np,
    concentration(np, "Na+") ./ c0;
    title="(a) NaCl, NP",
    aspect_ratio=:auto,
    color=:viridis,
    colorbar_title=c_label,
    xlabel="x (m)",
    ylabel="y (m)",
)

# (b) Transverse profiles of Na⁺, NP
p2 = plot(; title="(b) Na⁺, NP", xlabel=c_label, ylabel="y (cm)", ylims=ylims_profile)
for (j, x) in enumerate(profile_x)
    scatter!(p2, plume.(x, y[every], D_e) ./ c0, y[every] .* 100; color=x_colors[j], label="", marker...)
end
for (j, x) in enumerate(profile_x)
    plot!(p2, profile(np, "Na+", x) ./ c0, y .* 100; color=x_colors[j], label="SimEK, $(x_label(x))")
end
scatter!(p2, [NaN], [NaN]; color=:gray, label="analytical", marker...)

# (c) Profiles of Na⁺ and Cl⁻ at the outlet, NP and SSM
p3 = plot(; title="(c) Outlet, x = L", xlabel=c_label, ylabel="y (cm)", ylims=ylims_profile)
for (i, s) in enumerate(ions), (case, _, _) in cases
    D = case == "NP" ? D_e : D_star[i]
    case == "NP" && i == 2 && continue          # the same analytical profile as Na⁺
    scatter!(p3, plume.(L, y[every], D) ./ c0, y[every] .* 100; color=colors[i], label="", marker...)
end
for (i, s) in enumerate(ions), (case, model, style) in cases
    c = profile(model, s.name, L) ./ c0
    plot!(p3, c, y .* 100; color=colors[i], linestyle=style, label="SimEK, $(labels[s.name]), $case")
end
scatter!(p3, [NaN], [NaN]; color=:gray, label="analytical", marker...)

# (d) Transverse profiles of the potential, NP and SSM
p4 = plot(; title="(d) Electric potential", xlabel="φ (mV)", ylabel="y (cm)", ylims=ylims_profile)
for (j, x) in enumerate(profile_x)
    scatter!(p4, potential_exact.(x, y[every]) .* 1000, y[every] .* 100; color=x_colors[j], label="", marker...)
end
for (j, x) in enumerate(profile_x)
    φ = electric_potential(np; at=[(x, yk) for yk in y]) .* 1000
    plot!(p4, φ, y .* 100; color=x_colors[j], label="SimEK, NP, $(x_label(x))")
end
plot!(
    p4,
    electric_potential(ssm; at=[(L, yk) for yk in y]) .* 1000,
    y .* 100;
    color=:black,
    linestyle=:dot,
    label="SimEK, SSM",
)
scatter!(p4, [NaN], [NaN]; color=:gray, label="analytical", marker...)

layout = @layout [a{0.4h}; [b c d]]
figure = plot(p1, p2, p3, p4; layout, size=(1200, 900), margin=5Plots.mm)
savefig(figure, joinpath(output, "2D_steady_plume_analytical.png")) #src
println("\nFigure saved in ", joinpath(output, "2D_steady_plume_analytical.png")) #src
#hide-end
#md figure #hide

#=
## [References](@id plume-references)

Crank, J., 1975. The Mathematics of Diffusion, 2nd ed. Clarendon Press, Oxford.

Domenico, P.A., Palciauskas, V.V., 1982. Alternative boundaries in solid waste management.
Ground Water 20(3), 303–311.
[https://doi.org/10.1111/j.1745-6584.1982.tb01351.x](https://doi.org/10.1111/j.1745-6584.1982.tb01351.x)
=#
