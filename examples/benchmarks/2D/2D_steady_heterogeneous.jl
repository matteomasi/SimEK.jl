#=
# Flow-through 2D setup with high-permeability inclusions

This benchmark reproduces the two flow-through experiments simulated by 
[Rolle et al. (2018, Fig. 7)](@ref het-references) based on the experiments of 
[Muniruzzaman et al. (2014)](@ref het-references). 
In both experiments, an electrolyte is transported through a two-dimensional 
porous medium containing two high-permeability inclusions. 

The first experiment involves injecting NaCl solution into Milli-Q water, 
while in the second MgCl₂ solution is injected into NaBr background solution. 
Flow focusing into the inclusions enhances transverse mixing, while Coulombic 
interactions between the ions influence the transverse concentration profiles at the outlet. 

The benchmark reproduces the experimental setup using `Model2D` and computes the 
corresponding steady state. The measured outlet profiles are reported in the cited 
papers and are not shown here.

The setup consists of a 1 m long and 12 cm high porous matrix with 
two high-permeability inclusions. The inclusions are 20 cm long, 
1 cm thick and located between 70 and 90 cm from the inlet. The porosity is 0.41, 
the mean seepage velocity is 1 m/d and the temperature is 20 °C. 
Two electrolyte solutions are injected through a 1 cm wide source centred at 
``y`` = 6 cm, while the rest of the inlet receives the ambient solution. 

The two simulated cases are:

| Case | Source | Ambient solution |
|:-----|:-------|:-----------------|
| (a) | 0.80 mol/m³ NaCl | Milli-Q water |
| (b) | 0.44 mol/m³ MgCl₂ in 1.70 mol/m³ NaBr | 1.70 mol/m³ NaBr |

The mechanical dispersion is described by a compound-specific dispersion model
([Rolle et al. (2018, Fig. 7)](@ref het-references)), [`CompoundSpecific`](@ref), 
with ``\delta`` = 6.2 and the grain diameter ``d = 0.01 \sqrt{K_h}`` (``d`` in m, ``K_h`` 
in m/s). The tortuosity factor is assumed equal to the porosity.

The example script can be run from the repository root:

```console
julia --project=examples examples/benchmarks/2D/2D_steady_heterogeneous.jl
```
=#

using SimEK
using Plots
using Printf
default(; guidefontsize=13, colorbar_titlefontsize=13, tickfontsize=11, legendfontsize=10, linewidth=2)   # titles: default size

output = joinpath(@__DIR__, "output") #src
mkpath(output) #src

L, H = 1.0, 0.12                       # length and height of the section (m)
porosity = 0.41
v = 1.0 / 86400                        # mean seepage velocity (m/s)
q = porosity * v                       # Darcy flux at the inlet (m/s)
temperature = 293.15                   # K
c_w = sqrt(10.0^-14.17 * 1.0e6)        # H⁺ and OH⁻ in pure water at 20 °C (mol/m³)

# Diffusion coefficients in water at 20 °C (m²/s)
ions = Dict(
    "Na+" => Species("Na+", 1, 1.20e-9),
    "Cl-" => Species("Cl-", -1, 1.81e-9),
    "Mg+2" => Species("Mg+2", 2, 0.63e-9),
    "Br-" => Species("Br-", -1, 1.86e-9),
    "H+" => Species("H+", 1, 8.65e-9),
    "OH-" => Species("OH-", -1, 4.76e-9),
)
labels = Dict("Na+" => "Na⁺", "Cl-" => "Cl⁻", "Mg+2" => "Mg²⁺")
cases = (
    a=(
        species=["Na+", "Cl-", "H+", "OH-"],
        source=Dict("Na+" => 0.80, "Cl-" => 0.80, "H+" => c_w, "OH-" => c_w),
        ambient=Dict("H+" => c_w, "OH-" => c_w),
    ),
    b=(
        species=["Mg+2", "Cl-", "Na+", "Br-"],
        source=Dict("Mg+2" => 0.44, "Cl-" => 0.88, "Na+" => 1.70, "Br-" => 1.70),
        ambient=Dict("Na+" => 1.70, "Br-" => 1.70),
    ),
)

#md nothing #hide

# Geometry definition
geometry = Geometry2D(; thickness=0.01)
add_domain!(geometry, :matrix, Rectangle(; width=L, height=H))
add_domain!(geometry, :inclusion, Rectangle(; width=0.20, height=0.010, position=(0.80, 0.040), base=:center))
add_domain!(geometry, :inclusion, Rectangle(; width=0.20, height=0.010, position=(0.80, 0.080), base=:center))
add_boundary!(geometry, :source, Segment((0.0, 0.055), (0.0, 0.065)))
#md geometry

# Generate the mesh
grid = mesh(geometry; h=(0.01, 5.0e-4))
display(grid) #src
#md grid

# Definition of the porous media
function glass_beads(K_h)
    dispersion = CompoundSpecific(; grain_size=0.01sqrt(K_h), δ=6.2)
    return PorousMedium(; porosity, tortuosity=porosity, hydraulic_conductivity=K_h, dispersion)
end
media = (matrix=glass_beads(1.27e-2), inclusion=glass_beads(4.12e-2))

# A model is created for each case
function section(case)
    return Model2D(
        grid;
        species=[ions[name] for name in case.species],
        initial=case.ambient,
        medium=media,
        temperature,
        boundaries=(source=Inflow(case.source; water_flux=q), left=Inflow(case.ambient; water_flux=q), right=Outflow()),
    )
end
models = (a=section(cases.a), b=section(cases.b))
display(models.b) #src
println() #src
#md models.b

# The steady Darcy flow is computed first
for model in models
    solve_flow!(model)
end
q_D = darcy_flow(models.a)                        # Darcy flux in each element (m/s)
v_element = [hypot(q_D[1, e], q_D[2, e]) / porosity for e in axes(q_D, 2)]
@printf("Seepage velocity: %.2f to %.2f m/d\n", 86400 .* extrema(v_element)...)
#md nothing #hide

# Steady state computation
for (name, model) in pairs(models) #src
    println("Case ($name)") #src
    steady_state!(model) #src
end #src
#md for model in models
#md     steady_state!(model; progress=false)
#md end

# The figure shows the normalized concentration of (a) Na⁺ in case (a) and (b) Mg²⁺ in case (b), 
# and the transverse outlet profiles of (c) Na⁺ and Cl⁻ in case (a) and (d) Mg²⁺ and Cl⁻ in case (b). 
# Concentrations are normalized by the corresponding ion concentration in the source solution,
# ``C_\mathrm{in}``. In case (a), electroneutrality couples Na⁺ and Cl⁻, resulting in identical profiles. 
# In case (b), the ambient Na⁺ and Br⁻ ions compensate for charge separation, allowing Mg²⁺ 
# and Cl⁻ to spread transversely at different rates.

#hide-begin
colors = ["#0072B2", "#D55E00"]                   # ions (Okabe–Ito palette, colour-blind safe)
y = collect(range(0, H; length=481))
outlet = [(L, yk) for yk in y]
inclusions = ([0.7, 0.9, 0.9, 0.7, 0.7], [0.035, 0.035, 0.045, 0.045, 0.035], [0.075, 0.075, 0.085, 0.085, 0.075])

function colour_map(model, name, c_in, title)
    p = plot(
        model,
        concentration(model, name) ./ c_in;
        title,
        aspect_ratio=:auto,
        color=:viridis,
        colorbar_title=raw"$C/C_\mathrm{in}$",
        xlabel="x (m)",
        ylabel="y (m)",
    )
    for yk in inclusions[2:3]
        plot!(p, inclusions[1], yk; color=:white, linewidth=1, label="")
    end
    return p
end
p1 = colour_map(models.a, "Na+", 0.80, "(a) Na⁺, case (a), NaCl in Milli-Q water")
p2 = colour_map(models.b, "Mg+2", 0.44, "(b) Mg²⁺, case (b), MgCl₂ in NaBr solution")

function profiles(model, names, c_in, title)
    p = plot(; title, xlabel=raw"$C/C_\mathrm{in}$", ylabel="y (cm)", legend=:topright)
    for (k, name) in enumerate(names)
        c = concentration(model, name; at=outlet) ./ c_in[k]
        plot!(p, c, y .* 100; color=colors[k], linestyle=k == 1 ? :solid : :dash, label="SimEK, $(labels[name])")
    end
    return p
end
p3 = profiles(models.a, ["Na+", "Cl-"], [0.80, 0.80], "(c) Outlet, case (a)")
p4 = profiles(models.b, ["Mg+2", "Cl-"], [0.44, 0.88], "(d) Outlet, case (b)")

layout = @layout [a{0.22h}; b{0.22h}; [c d]]
figure = plot(p1, p2, p3, p4; layout, size=(1200, 1000), margin=5Plots.mm)
savefig(figure, joinpath(output, "2D_steady_heterogeneous.png")) #src
println("\nFigure saved in ", joinpath(output, "2D_steady_heterogeneous.png")) #src
#hide-end
#md figure #hide

# Transverse fluxes of Na⁺ and Cl⁻ of case (a). The transverse component of a flux is 
# taken perpendicular to the local Darcy flux and, as in that figure, the direction 
# from the core of the plume, at ``y`` = 6 cm, to its fringe is positive. 
# The total flux is the sum of the dispersive flux, which comprises diffusion
# and dispersion, and the migration flux. The fluxes are
# given per unit cross-sectional area of the porous medium, in mol m⁻² d⁻¹:
xy = coordinates(models.a; elements=true)              # centroids of the elements (m)
side = sign.(xy[2, :] .- H / 2)                        # +1 above the core of the plume, -1 below
normal = side' .* [-q_D[2:2, :]; q_D[1:1, :]] ./ sqrt.(sum(abs2, q_D; dims=1))
transverse(J) = 86400 .* vec(sum(J .* normal; dims=1))
fluxes = Dict()
for name in ("Na+", "Cl-")
    J = species_flux(models.a, name)
    fluxes[name] = (
        total=transverse(J.total .- J.darcy),
        dispersive=transverse(J.diffusion .+ J.dispersion),
        electromigration=transverse(J.electromigration),
    )
end

# The figure shows the (a, b) total, (c, d) dispersive and (e, f) migration fluxes for the case (a), 
# NaCl injection.
# The total fluxes of Na⁺ and Cl⁻ coincide, and show high values close to the inlet
# and in the high-permeability inclusions where the flow is focused and lateral mixing is enhanced.
# However, the contributions of the individual flux components differ: the dispersive flux of Cl⁻,
# which has the larger diffusion coefficient, exceeds that of Na⁺, and electromigration compensates
# the difference, with a positive flux of Na⁺ and a negative flux of Cl⁻.

#hide-begin
rows = (
    (:total, "total flux", 1.0e-3, raw"$10^{-3}$ mol m$^{-2}$ d$^{-1}$"),
    (:dispersive, "dispersive flux", 1.0e-3, raw"$10^{-3}$ mol m$^{-2}$ d$^{-1}$"),
    (:electromigration, "migration flux", 1.0e-4, raw"$10^{-4}$ mol m$^{-2}$ d$^{-1}$"),
)
letters = Iterators.Stateful('a':'f')
panels = []
for (component, what, scale, unit) in rows, name in ("Na+", "Cl-")
    p = plot(
        models.a,
        fluxes[name][component] ./ scale;
        title="($(popfirst!(letters))) $(labels[name]), $what",
        aspect_ratio=:auto,
        color=:jet,
        clims=(-2, 2),
        colorbar_title=unit,
        xlabel="x (m)",
        ylabel="y (m)",
    )
    for yk in inclusions[2:3]
        plot!(p, inclusions[1], yk; color=:black, linewidth=1, label="")
    end
    push!(panels, p)
end
flux_figure = plot(panels...; layout=(3, 2), size=(1600, 800), margin=5Plots.mm)
savefig(flux_figure, joinpath(output, "2D_steady_heterogeneous_fluxes.png")) #src
println("Figure saved in ", joinpath(output, "2D_steady_heterogeneous_fluxes.png")) #src
#hide-end
#md flux_figure #hide

#=
## [References](@id het-references)

Muniruzzaman, M., Haberer, C.M., Grathwohl, P., Rolle, M., 2014. Multicomponent ionic
dispersion during transport of electrolytes in heterogeneous porous media: Experiments and
model-based interpretation. Geochim. Cosmochim. Acta 141, 656–669.
[https://doi.org/10.1016/j.gca.2014.06.020](https://doi.org/10.1016/j.gca.2014.06.020)

Rolle, M., Sprocati, R., Masi, M., Jin, B., Muniruzzaman, M., 2018. Nernst–Planck-based
description of transport, Coulombic interactions, and geochemical reactions in porous
media: Modeling approach and benchmark experiments. Water Resour. Res. 54, 3176–3195.
[https://doi.org/10.1002/2017WR022344](https://doi.org/10.1002/2017WR022344)
=#
