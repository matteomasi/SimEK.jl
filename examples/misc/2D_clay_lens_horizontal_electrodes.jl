#=
# Electrokinetic extraction of nickel from a clay lens, with ideal electrodes

This example simulates the extraction of nickel from a clay lens within a sandy porous medium in 2D.
The 2D domain represents a vertical cross-section of the porous medium, with water flow directed 
from left to right. Because its hydraulic conductivity is much lower than that of the surrounding 
sand, groundwater flows around the clay lens, and nickel is transported out of it mainly by diffusion.

When an electric field is applied between horizontal electrodes placed below and above the lens,
the Ni²⁺ transport occurs by electromigration and electroosmotic advection, towards the cathode.

The section is 1 m long and 40 cm high. The lens is 50 cm long and 5 cm thick and is located at the
centre of the section. The two electrodes are 50 cm long and 1 cm thick. The anode is placed 10 cm
below the centre of the lens, and the cathode 10 cm above it. The applied voltage is 5 V. The
properties of the porous media are listed in the following table:

| Property | Sand | Clay |
|:---------|:-----|:-----|
| Porosity (–) | 0.4 | 0.5 |
| Tortuosity factor (–) | 0.5 | 0.4 |
| Hydraulic conductivity (m/s) | 10⁻⁴ | 10⁻⁸ |
| Electroosmotic permeability (m² V⁻¹ s⁻¹) | 2.5 × 10⁻⁹ | 5 × 10⁻⁹ |
| Longitudinal dispersivity (mm) | 1 | – |
| Transverse dispersivity (mm) | 0.1 | – |

The pore water contains 10 mol/m³ NaCl throughout the domain and, within the clay lens, an additional 
1 mol/m³ NiCl₂.

The horizontal electrodes are ideal solid electrodes in direct contact with the sand ([`Electrode`](@ref)). 
They are assumed to be impermeable to water, and water electrolysis is neglected. The electric current is 
transferred across the electrode–pore-water interface by the ions in the pore water.


A more comprehensive setup, including the simulation of electrode wells, 
water electrolysis and nickel precipitation, is presented in the example 
[Electrokinetic extraction of nickel from a clay lens with pH control](2D_clay_lens_porous_wells.md).

Geochemical reactions involving nickel, including sorption and precipitation, are not considered.
Mechanical dispersion is not considered in the clay.

The example script can be run from the repository root:

```console
julia --project=examples examples/misc/2D_clay_lens_horizontal_electrodes.jl
```
=#

using SimEK
using Plots
using Printf
default(; guidefontsize=13, colorbar_titlefontsize=13, tickfontsize=11, legendfontsize=10, linewidth=2)   # titles: default size

output = joinpath(@__DIR__, "output") #src
mkpath(output) #src

L, H = 1.0, 0.4            # length and height of the section (m)
U = 5.0                    # applied voltage (V)
Δh = 0.01                  # difference in hydraulic head along the section (m)

species = [Species("Ni+2", 2, 0.70e-9), Species("Na+", 1, 1.33e-9), Species("Cl-", -1, 2.03e-9)]
background = Dict("Na+" => 10.0, "Cl-" => 10.0)                         # mol/m³
contaminated = Dict("Ni+2" => 1.0, "Na+" => 10.0, "Cl-" => 12.0)        # mol/m³
#md nothing #hide

# The section consists of two domains, the sand and the clay lens. The electrodes are defined as
# internal boundaries, whose interior is excluded from the model (see [`add_boundary!`](@ref)).
geometry = Geometry2D()
add_domain!(geometry, :sand, Rectangle(; width=L, height=H))
add_domain!(geometry, :clay, Rectangle(; width=0.5, height=0.05, position=(0.5, 0.2), base=:center))
add_boundary!(geometry, :anode, Rectangle(; width=0.5, height=0.01, position=(0.5, 0.1), base=:center))
add_boundary!(geometry, :cathode, Rectangle(; width=0.5, height=0.01, position=(0.5, 0.3), base=:center))
grid = mesh(geometry; h=(0.01, 0.005))
display(grid) #src
println() #src
#md grid

# Properties of the porous media
media = (
    sand=PorousMedium(;
        porosity=0.4,
        tortuosity=0.5,
        hydraulic_conductivity=1.0e-4,
        electroosmotic_permeability=2.5e-9,
        dispersion=Dispersivity(; longitudinal=1.0e-3, transverse=1.0e-4),
    ),
    clay=PorousMedium(;
        porosity=0.5, tortuosity=0.4, hydraulic_conductivity=1.0e-8, electroosmotic_permeability=5.0e-9
    ),
)

# The groundwater flows from left to right, driven by a difference in hydraulic head of 1 cm. 
# Water electrolysis at the electrodes is neglected, which is the default setting of `Electrode`.
# The two models differ only in the potential applied at the anode.
function section(voltage)
    return Model2D(
        grid;
        species,
        initial=(sand=background, clay=contaminated),
        medium=media,
        boundaries=(
            left=Inflow(background; head=Δh),
            right=Outflow(),
            anode=Electrode(; potential=voltage),
            cathode=Electrode(; potential=0.0),
        ),
    )
end
models = (on=section(U), off=section(0.0))
labels = map(voltage -> @sprintf("%g V applied", voltage), (on=U, off=0.0))
display(models.on) #src
println() #src
#md models.on

# Both models are run for 2 days, with results every 2 hours
hour = 3600.0
times = collect(2.0:2.0:48.0) .* hour
for (name, model) in pairs(models)
    println(labels[name], " voltage") #src
    run!(model, times; solver=:FBDF, linear_solver=:iterative)
end

# The mean concentration of Ni²⁺ in the lens is computed from its values at regularly spaced points
points = [(x, y) for x in range(0.255, 0.745; length=50), y in range(0.1775, 0.2225; length=10)]
lens_mean(model, t) = sum(concentration(model, "Ni+2", t; at=vec(points))) / length(points)
t = output_times(models.on)
c_ratio = map(model -> [lens_mean(model, tk) for tk in t] ./ lens_mean(model, first(t)), models)
t_map = 24hour
k = findfirst(==(t_map), t)
@printf("Mean concentration of Ni²⁺ in the lens after 24 h, relative to the initial value:\n")
@printf("  %s voltage: %.2f, %s voltage: %.2f\n", labels.off, c_ratio.off[k], labels.on, c_ratio.on[k])

# The figure shows the concentration of Ni²⁺ (a, b), the electric potential (c, d), the hydraulic head
# (e, f) and the electroosmotic flow (g, h) after 24 h, with an applied voltage of 0 V (left) and 5 V
# (right), and the mean concentration of Ni²⁺ in the lens, relative to its initial value, as a function
# of time (i).
#
# When no voltage is applied (0 V), nickel diffuses from the lens into the sand, where it is 
# transported by groundwater. Instead, when 5 V is applied between the electrodes,  
# electromigration and electroosmotic flow drive nickel upwards through the lens towards
# the cathode, where it is partly removed.
#
# The hydraulic head, computed with [`head`](@ref), includes the pressure contribution
# induced by electroosmosis. In the sand, the head is nearly unchanged between the two
# cases, since its high hydraulic conductivity requires only a small pressure gradient
# to sustain flow. In the clay lens, the head increases when 5 V is applied, due to the
# electroosmotic contribution.
#
# The electroosmotic flow is computed with [`electroosmotic_flow`](@ref). 
# Even at 0 V, a weak electroosmotic flow occurs due to the diffusion potential.

#hide-begin
lens = ([0.25, 0.75, 0.75, 0.25, 0.25], [0.175, 0.175, 0.225, 0.225, 0.175])
at_time = @sprintf("t = %g h", t_map / hour)
function colour_map(model, values, title, unit; kwargs...)
    p = plot(model, values; title, colorbar_title=unit, xlabel="x (m)", ylabel="y (m)", kwargs...)
    plot!(p, lens...; color=:white, linewidth=1, label="")
    return p
end

per_day = 1000 * 86400
magnitude(J) = hypot.(J[1, :], J[2, :]) .* per_day

# Limits of the colour scale
scale_limits(fluxes) = (1.0e-3, exp10(ceil(log10(maximum(maximum ∘ magnitude, fluxes)))))

# The arrows are drawn at regularly spaced points
xy = coordinates(models.on; elements=true)             # centroids of the elements (m)
arrow_points = vec([(x, y) for x in range(0.04, 0.96; length=13), y in 0.04:0.04:0.36])
around = [findall(e -> abs(xy[1, e] - x) < 0.01 && abs(xy[2, e] - y) < 0.005, axes(xy, 2)) for (x, y) in arrow_points]
function flux_map(name, J, title, unit, limits; len=0.032, head=0.011)      # lengths of the arrow and of its head (m)
    values = max.(magnitude(J), limits[1])
    p = colour_map(models[name], values, title, unit; color=:jet, clims=limits, colorbar_scale=:log10)
    lines = (white=(Float64[], Float64[]), black=(Float64[], Float64[]))
    for ((x, y), elements) in zip(arrow_points, around)
        jx, jy = (sum(J[i, elements]) / length(elements) for i in 1:2)
        value = hypot(jx, jy) * per_day
        value > limits[1] || continue
        u, v = (jx, jy) ./ hypot(jx, jy)
        x2, y2 = x + u * len / 2, y + v * len / 2
        side(s) = (x2 - head * (u * cosd(30) - v * s), y2 - head * (v * cosd(30) + u * s))
        (xa, ya), (xb, yb) = side(sind(30)), side(-sind(30))
        xs, ys = lines[log(value / limits[1]) < 0.3 * log(limits[2] / limits[1]) ? :white : :black]
        append!(xs, (x2 - u * len, x2, NaN, xa, x2, xb, NaN))
        append!(ys, (y2 - v * len, y2, NaN, ya, y2, yb, NaN))
    end
    for (color, (xs, ys)) in pairs(lines)
        isempty(xs) || plot!(p, xs, ys; color, linewidth=1, label="")
    end
    return p
end

function potential(name, letter, unit, scale)
    title = "($letter) Electric potential, $(labels[name]), $at_time"
    return colour_map(
        models[name], electric_potential(models[name], t_map) .* scale, title, "φ ($unit)"; color=:viridis
    )
end
h = map(model -> head(model, t_map) .* 1000, models)               # mm
function hydraulic_head(name, letter)
    title = "($letter) Hydraulic head, $(labels[name]), $at_time"
    return colour_map(models[name], h[name], title, "h (mm)"; color=:viridis, clims=(0, maximum(maximum, h)))
end
q_eo = map(model -> electroosmotic_flow(model, t_map), models)     # m s⁻¹
function electroosmosis(name, letter)
    title = "($letter) Electroosmotic flow, $(labels[name]), $at_time"
    return flux_map(name, q_eo[name], title, "|q| (mm/d)", scale_limits(q_eo))
end
function nickel(name, letter)
    title = "($letter) Ni²⁺, $(labels[name]), $at_time"
    c = concentration(models[name], "Ni+2", t_map)
    return colour_map(models[name], c, title, "c (mol/m³)"; color=:viridis, clims=(0, 1))
end
p1, p2 = nickel(:off, "a"), nickel(:on, "b")
p3, p4 = potential(:off, "c", "mV", 1000), potential(:on, "d", "V", 1)
p5, p6 = hydraulic_head(:off, "e"), hydraulic_head(:on, "f")
p7, p8 = electroosmosis(:off, "g"), electroosmosis(:on, "h")
colors = ["#D55E00", "#0072B2"]                   # Okabe–Ito palette, colour-blind safe
p9 = plot(; title="(i) Mean concentration of Ni²⁺ in the lens", xlabel="t (h)", ylabel=raw"$c/c_0$", ylims=(0, 1.05))
plot!(p9, t ./ hour, c_ratio.off; color=colors[2], linestyle=:dash, label="$(labels.off) voltage")
plot!(p9, t ./ hour, c_ratio.on; color=colors[1], label="$(labels.on) voltage")
layout = @layout [a b; c d; e f; g h; i{0.22h}]
figure = plot(p1, p2, p3, p4, p5, p6, p7, p8, p9; layout, size=(1400, 1680), margin=5Plots.mm)
savefig(figure, joinpath(output, "2D_clay_lens_horizontal_electrodes.png")) #src
println("\nFigure saved in ", joinpath(output, "2D_clay_lens_horizontal_electrodes.png")) #src
#hide-end
#md figure #hide

# The components of the flux of Ni²⁺ in each element are computed with [`species_flux`](@ref).
fluxes = map(model -> species_flux(model, "Ni+2", t_map), models)     # mol m⁻² s⁻¹
#md nothing #hide

# The figure shows the fluxes of Ni²⁺ after 24 h due to diffusion (a, b), electromigration (c, d),
# advection with the Darcy flow (e, f), mechanical dispersion (g, h) and electroosmotic flux (i, j),
# with an applied voltage of 0 V (left) and 5 V (right). 

#hide-begin
components = (
    (:diffusion, "Diffusion"),
    (:electromigration, "Electromigration"),
    (:darcy, "Advection (Darcy)"),
    (:dispersion, "Dispersion"),
    (:electroosmosis, "Electroosmotic flux"),
)
limits = scale_limits([f[component] for f in fluxes for (component, _) in components])
letters = Iterators.Stateful('a':'j')
panels = []
for (component, what) in components, name in (:off, :on)
    title = "($(popfirst!(letters))) $what, $(labels[name]), $at_time"
    push!(panels, flux_map(name, fluxes[name][component], title, "|J| (mmol m⁻² d⁻¹)", limits))
end
flux_figure = plot(panels...; layout=(5, 2), size=(1400, 1450), margin=5Plots.mm)
savefig(flux_figure, joinpath(output, "2D_clay_lens_horizontal_electrodes_fluxes.png")) #src
println("Figure saved in ", joinpath(output, "2D_clay_lens_horizontal_electrodes_fluxes.png")) #src
#hide-end
#md flux_figure #hide
