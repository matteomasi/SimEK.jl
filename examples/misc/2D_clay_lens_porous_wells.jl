#=
# Electrokinetic extraction of nickel from a clay lens with pH control

This example simulates nickel extraction from a clay lens using a model that accounts for electrode wells, 
water electrolysis and geochemical reactions.
The geometry, electrode positions and porous-medium properties are the same as in the example 
[Electrokinetic extraction of nickel from a clay lens, with ideal electrodes](2D_clay_lens_horizontal_electrodes.md).

Water electrolysis produces H⁺ at the anode and OH⁻ at the cathode. Unless neutralised, these ions migrate 
into the porous medium, creating acidic and alkaline zones. In particular, the high pH near the cathode can 
cause nickel to precipitate as Ni(OH)₂ before it reaches the electrode well, reducing its extraction. 

To investigate this effect, two cases are compared:

- **Without pH control:** groundwater is supplied to both electrode wells without pH-adjusting chemicals.
- **With pH control:** NaOH is added to the groundwater supplied to the anode well, and HCl to that supplied to 
  the cathode well, to neutralise the H⁺ and OH⁻ produced by electrolysis, respectively.

The electrode wells are modelled as well-mixed compartments (see [`Compartment`](@ref)). 
They are lined with a layer of clay, 1 cm thick, which prevents the groundwater from flowing through them, 
while allowing ions to migrate through it by electromigration. A constant current is applied, corresponding 
to a mean current density of 0.4 A/m² at the electrode surfaces.

Aqueous speciation and the precipitation of Ni(OH)₂ and NiCO₃ are computed by PhreeqcRM under the assumption 
of local equilibrium, using the `minteq.v4.dat` database. Sorption is neglected. The PhreeqcRM library must be 
configured before running the example (see [Installation](../../guide/installation.md)).

!!! note
    The grid and coupling step are deliberately coarse to limit computation time. 
    The resulting numerical dispersion affects the simulation results. A finer grid and shorter 
    coupling step are recommended for quantitative analyses.

The example script can be run from the repository root:

```console
julia --project=examples examples/misc/2D_clay_lens_porous_wells.jl
```
=#

using SimEK
using Plots
using Printf
default(; guidefontsize=13, colorbar_titlefontsize=13, tickfontsize=11, legendfontsize=10, linewidth=2)   # titles: default size

output = joinpath(@__DIR__, "output") #src
mkpath(output) #src

library = phreeqcrm_library()
library === nothing && error("The PhreeqcRM library is not set; see set_phreeqcrm_library")
database = joinpath(dirname(dirname(library)), "database", "minteq.v4.dat")

# Estimate the amount of NaOH and HCl required to buffer electrolysis reactions
i = 0.4                       # mean current density at the surface of the anode (A/m²)
area = 2 * (0.5 + 0.01)       # area of the surface of each electrode, for a thickness of 1 m (m²)
I = i * area                  # current (A)
Q = 5.0e-7                    # flow rate of the solution supplied to each well (m³/s)
k_eo = 5.0e-9                 # electroosmotic permeability of the clay (m²/(V s))
Q_eo = k_eo * I / 0.023       # electroosmotic flow through the lining, with a conductivity of 0.023 S/m (m³/s)
NaOH = I / (FARADAY * (Q + Q_eo))     # mol/m³
HCl = I / (FARADAY * Q)               # mol/m³
@printf("NaOH: %.2f mol/m³, HCl: %.2f mol/m³\n", NaOH, HCl)

# The PHREEQC input defines the groundwater (solution 1), the pore water of the clay lens (solution 2) and
# the solutions supplied to the anode and cathode wells for pH control (solutions 3 and 4). The dissolved
# oxygen, O(0), defines the redox potential. Nickel at very low concentration (10⁻⁶ mol/m³) is added to 
# decrease the number of iterations of PhreeqcRM to converge.
groundwater = "pH 7.5;  Na 10;  C(4) 5;  Cl 10 charge;  O(0) 0.5;  Ni 1e-6"
input = """
SOLUTION 1      # groundwater
    $groundwater
SOLUTION 2      # pore water of the clay lens
    pH 7.5;  Na 10;  C(4) 5;  Cl 12 charge;  O(0) 0.5;  Ni 1
END
SOLUTION 3      # supplied to the anode well
    $groundwater
REACTION 3
    NaOH 1
    $NaOH mmol
SAVE SOLUTION 3
END
SOLUTION 4      # supplied to the cathode well
    $groundwater
REACTION 4
    HCl 1
    $HCl mmol
SAVE SOLUTION 4
END
EQUILIBRIUM_PHASES 1
    Ni(OH)2 0 0
    NiCO3 0 0
SELECTED_OUTPUT 1
    -reset false
    -pH true
    -totals Ni
    -equilibrium_phases Ni(OH)2 NiCO3
END
"""
reactions = PhreeqcRM(; database, input, threads=4)

# The aqueous species of the system are returned by [`transported_species`](@ref). To reduce the number of
# unknowns, the neutral species that have a negligible effect on the results are excluded from the transport.
# Charged species are not excluded, because the solution of the transported ions must be electroneutral.
excluded = ["O2", "H2", "NiCl2", "Ni(OH)2", "NaHCO3"]
species = filter(s -> s.name ∉ excluded, transported_species(reactions))
#md nothing #hide

# The minteq database does not contain diffusion coefficients. They are assigned to the main ions; the other species
# have the default value of 10⁻⁹ m²/s (see [Transported species](@ref)).
D = Dict("H+" => 9.31e-9, "OH-" => 5.27e-9, "Na+" => 1.33e-9, "Cl-" => 2.03e-9, "Ni+2" => 7.0e-10)     # m²/s
for s in species
    s.D = get(D, s.name, s.D)
end

# Geometry, grid and properties of the porous media.
L, H = 1.0, 0.4            # length and height of the section (m)
Δh = 0.005                 # difference in hydraulic head along the section (m)

geometry = Geometry2D()
add_domain!(geometry, :sand, Rectangle(; width=L, height=H))
add_domain!(geometry, :clay, Rectangle(; width=0.5, height=0.05, position=(0.5, 0.2), base=:center))
for y in (0.1, 0.3)        # lining of the wells
    add_domain!(geometry, :lining, Rectangle(; width=0.52, height=0.03, position=(0.5, y), base=:center))
end
add_boundary!(geometry, :anode, Rectangle(; width=0.5, height=0.01, position=(0.5, 0.1), base=:center))
add_boundary!(geometry, :cathode, Rectangle(; width=0.5, height=0.01, position=(0.5, 0.3), base=:center))
grid = mesh(geometry; h=(0.02, 0.01))

sand = PorousMedium(;
    porosity=0.4,
    tortuosity=0.5,
    hydraulic_conductivity=1.0e-4,
    electroosmotic_permeability=2.5e-9,
    dispersion=Dispersivity(; longitudinal=1.0e-3, transverse=1.0e-4),
)
clay = PorousMedium(; porosity=0.5, tortuosity=0.4, hydraulic_conductivity=1.0e-8, electroosmotic_permeability=k_eo)
#md nothing #hide

# Define the wells and the 2D model
function well(solution; electric...)
    return Compartment(;
        initial=(solution=1, equilibrium_phases=1),
        volume=0.05,                   # m³
        flow=Q,
        supply=(; solution),
        head=Δh / 2,
        electric...,
    )
end
function section(anolyte, catholyte)
    return Model2D(
        grid;
        species,
        initial=(
            sand=(solution=1, equilibrium_phases=1),
            clay=(solution=2, equilibrium_phases=1),
            lining=(solution=1, equilibrium_phases=1),
        ),
        medium=(; sand, clay, lining=clay),
        boundaries=(
            left=Inflow(; solution=1, head=Δh),
            right=Outflow(),
            anode=well(anolyte; current_density=i),
            cathode=well(catholyte; potential=0.0),
        ),
        reactions,
    )
end
models = (off=section(1, 1), on=section(3, 4))
labels = (off="without pH control", on="with pH control")
display(models.on) #src
println() #src
#md models.on

# Run the models
hour = 3600.0
times = collect(2.0:2.0:48.0) .* hour
for (name, model) in pairs(models)
    println("Simulation ", labels[name]) #src
    run!(model, times; coupling_step=1800.0, solver=:FBDF, linear_solver=:iterative)
end

# Get the results with selected_output()
pH(model, t) = selected_output(model, t)["pH"]
dissolved(model, t) = 1000 .* selected_output(model, t)["Ni(mol/kgw)"]                            # mol/m³
precipitated(model, t) = 1000 .* sum(selected_output(model, t)[s] for s in ("Ni(OH)2", "NiCO3"))  # mol/m³
#md nothing #hide

# The bulk electrical conductivity of the porous medium is computed with [`conductivity`](@ref) from the
# concentrations and the effective diffusion coefficients of the ions, ``D_i^* = n \tau D_i``, where ``n`` is the
# porosity and ``\tau`` is the tortuosity factor.
in_lens(x, y; δ=0.0) = abs(x - 0.5) < 0.25 + δ && abs(y - 0.2) < 0.025 + δ                    # δ: tolerance (m)
in_lining(x, y; δ=0.0) = abs(x - 0.5) < 0.26 + δ && min(abs(y - 0.1), abs(y - 0.3)) < 0.015 + δ
medium(x, y) = in_lens(x, y) || in_lining(x, y) ? clay : sand
centroids = Tuple.(eachcol(coordinates(models.on; elements=true)))                  # of the elements (m)
function bulk_conductivity(model, t)
    c = stack(concentration(model, s.name, t; at=centroids) for s in species)       # elements × species (mol/m³)
    z, D = [s.z for s in species], [s.D for s in species]
    nτ = [medium(x, y).porosity * medium(x, y).tortuosity for (x, y) in centroids]
    return [conductivity(c[k, :], z, nτ[k] .* D) for k in eachindex(centroids)]     # S/m
end
#md nothing #hide

# The figure shows the pH (a, b), the concentration of dissolved nickel (c, d), the amount of Ni(OH)₂ per unit
# volume of pore water (e, f) and the bulk electrical conductivity (g, h) after 24 h, without (left) and with
# (right) pH control. The nickel balance (i, j) is shown as a function of time. The balance includes the nickel
# dissolved in the lens, in the sand and in the linings, the nickel precipitated as Ni(OH)₂, the nickel discharged
# through the outlet, and the nickel collected by the wells, which is computed as the difference from the initial
# amount.
#
# Without pH control, the OH⁻ produced at the cathode is transported through the lining into the sand. Ni(OH)₂
# precipitates in a narrow zone, where nickel migrating from the lens meets the alkaline front. After 48 h, about
# 95 % of the nickel has precipitated, and less than 1 % has been collected by the wells.
#
# With pH control, the pH of the porous medium remains between 7.0 and 8.0, and the precipitation of nickel is
# negligible. After 48 h, 75 % of the nickel has been collected by the wells. The remaining nickel is dissolved in
# the sand and in the lining of the cathode well.
#
# The pH control has little effect on the rate at which nickel is removed from the lens. In both cases, less than
# 1 % of the nickel remains in the lens after 48 h.
#
# Without pH control, the conductivity increases near the cathode, where Na⁺ accumulates and OH⁻ converts HCO₃⁻
# into CO₃²⁻, and decreases near the anode, where H⁺ converts HCO₃⁻ into H₂CO₃. With pH control, it increases near
# both electrodes, because of the addition of NaOH and HCl.

#hide-begin
t = output_times(models.on)
x, y = eachrow(coordinates(models.on))
δ = 1.0e-6                                        # tolerance on the coordinates (m)
lens_nodes, lining_nodes = in_lens.(x, y; δ), in_lining.(x, y; δ)
in_well(y0) = @. abs(x - 0.5) < 0.25 + δ && abs(y - y0) < 0.005 + δ
anode, cathode = findfirst(in_well(0.1)), findfirst(in_well(0.3))
in_medium = .!(in_well(0.1) .| in_well(0.3))

# Volume of pore water represented by each node (m³ per metre of thickness), with the mean porosity of
# the surrounding elements
function cell_widths(s)
    u = sort(unique(s))
    return (([diff(u); 0.0] .+ [0.0; diff(u)]) ./ 2)[indexin(s, u)]
end
mean_porosity = [sum(medium(a + i, b + j).porosity for i in (-δ, δ), j in (-δ, δ)) / 4 for (a, b) in zip(x, y)]
pore_water = mean_porosity .* cell_widths(x) .* cell_widths(y) .* in_medium

# Nickel balance. At the outlet, dissolved nickel is transported by the water flow only.
at_outlet = x .> L - δ
near_outlet = first.(centroids) .> maximum(x[.!at_outlet])
function nickel_balance(model)
    outflow(tk) = begin
        q = water_flow(model, tk)[1, near_outlet]
        sum(q) / length(q) * sum(dissolved(model, tk)[at_outlet] .* cell_widths(y)[at_outlet])
    end
    rate = outflow.(t)
    outlet = [0.0; cumsum(diff(t) .* (rate[1:(end - 1)] .+ rate[2:end]) ./ 2)]
    amount_in(nodes) = [sum((pore_water .* dissolved(model, tk))[nodes]) for tk in t]
    lens, lining, sand = amount_in(lens_nodes), amount_in(lining_nodes), amount_in(.!(lens_nodes .| lining_nodes))
    solid = [sum(pore_water .* precipitated(model, tk)) for tk in t]
    total = lens[1] + lining[1] + sand[1]
    wells = total .- lens .- lining .- sand .- solid .- outlet
    return map(v -> v ./ total, (; lens, sand, lining, solid, wells, outlet))
end
balance = map(nickel_balance, models)

outline(x1, x2, y1, y2) = ([x1, x2, x2, x1, x1], [y1, y1, y2, y2, y1])
outlines = (outline(0.25, 0.75, 0.175, 0.225), outline(0.24, 0.76, 0.085, 0.115), outline(0.24, 0.76, 0.285, 0.315))
t_map = 24hour
function colour_map(model, values, title, unit; line=:white, kwargs...)
    p = plot(model, values; title, colorbar_title=unit, xlabel="x (m)", ylabel="y (m)", kwargs...)
    foreach(o -> plot!(p, o...; color=line, linewidth=1, label=""), outlines)      # lens and linings
    return p
end
letters = Iterators.Stateful('a':'j')
case_title(what, name) = @sprintf("(%s) %s, %s, t = %g h", popfirst!(letters), what, labels[name], t_map / hour)
largest(f) = maximum(model -> maximum(f(model, t_map)[in_medium]), models)
σ = map(model -> 1000 .* bulk_conductivity(model, t_map), models)          # mS/m
panels = []
for (f, what, unit, color, clims) in (
        (pH, "pH", "pH", :RdYlBu, (5, 10)),
        (dissolved, "Dissolved Ni", "c (mol/m³)", :viridis, (0, largest(dissolved))),
        (precipitated, "Ni(OH)₂", "c (mol/m³)", :viridis, (0, largest(precipitated))),
    ),
    name in (:off, :on)

    line = f === pH ? :gray : :white
    push!(panels, colour_map(models[name], f(models[name], t_map), case_title(what, name), unit; color, clims, line))
end
for name in (:off, :on)
    title, clims = case_title("Bulk conductivity", name), extrema(vcat(σ...))
    push!(panels, colour_map(models[name], σ[name], title, "σ (mS/m)"; color=:viridis, clims))
end
parts = (                                          # Okabe–Ito palette, colour-blind safe
    lens=("lens", "#0072B2"),
    sand=("sand", "#56B4E9"),
    lining=("lining", "#000000"),
    solid=("Ni(OH)₂", "#D55E00"),
    wells=("wells", "#009E73"),
    outlet=("outlet", "#CC79A7"),
)
for name in (:off, :on)
    title = "($(popfirst!(letters))) Nickel balance, $(labels[name])"
    p = plot(; title, xlabel="t (h)", ylabel="fraction of initial Ni", ylims=(-0.02, 1.02), legend=:outerright)
    for (part, (label, color)) in pairs(parts)
        plot!(p, t ./ hour, balance[name][part]; color, label)
    end
    push!(panels, p)
end
figure = plot(panels...; layout=(5, 2), size=(1400, 1650), margin=5Plots.mm)
savefig(figure, joinpath(output, "2D_clay_lens_porous_wells.png")) #src
println("\nFigure saved in ", joinpath(output, "2D_clay_lens_porous_wells.png")) #src
#hide-end
#md figure #hide

# The following figure shows the pH of the electrolytes in the wells as a function of time. Without pH control, 
# the pH decreases to 3.3 in the anode well and increases to 11.1 in the cathode well after 48 h. With pH control, 
# it remains between 7.4 and 7.6 in both wells.

#hide-begin
well_figure = plot(; xlabel="t (h)", ylabel="pH", ylims=(3, 12), legend=:outerright, size=(900, 350), margin=5Plots.mm)
for (name, linestyle) in ((:off, :dash), (:on, :solid)),
    (node, well, color) in ((anode, "anode", "#D55E00"), (cathode, "cathode", "#0072B2"))

    values = [pH(models[name], tk)[node] for tk in t]
    plot!(well_figure, t ./ hour, values; color, linestyle, label="$well, $(labels[name])")
end
savefig(well_figure, joinpath(output, "2D_clay_lens_porous_wells_ph.png")) #src
println("Figure saved in ", joinpath(output, "2D_clay_lens_porous_wells_ph.png")) #src
#hide-end
#md well_figure #hide

# The water flow is the sum of the Darcy flow, which is constant and is the same in the two cases, and of the
# electroosmotic flow, which changes with the electric potential. The following figure refers to the case with pH
# control. It shows the hydraulic head due to the Darcy flow ([`darcy_head`](@ref), a), the hydraulic head after
# 24 h, including the contribution of electroosmosis ([`head`](@ref), b), the Darcy flow ([`darcy_flow`](@ref), c)
# and the electroosmotic flow after 24 h ([`electroosmotic_flow`](@ref), d).

#hide-begin
magnitude(J) = hypot.(J[1, :], J[2, :])

# Map of the magnitude of a vector field, given in each element, with a logarithmic colour scale. The arrows show
# the direction of the field at regularly spaced points.
arrow_points = vec([(x, y) for x in range(0.04, 0.96; length=13), y in 0.04:0.04:0.36])
around = [findall(((a, b),) -> abs(a - x) < 0.01 && abs(b - y) < 0.005, centroids) for (x, y) in arrow_points]
function vector_map(model, J, title, unit, limits; len=0.032, head=0.011)      # lengths of the arrow and of its head (m)
    values = max.(magnitude(J), limits[1])
    p = colour_map(model, values, title, unit; color=:jet, clims=limits, colorbar_scale=:log10)
    lines = (white=(Float64[], Float64[]), black=(Float64[], Float64[]))
    for ((x, y), elements) in zip(arrow_points, around)
        isempty(elements) && continue
        jx, jy = (sum(J[i, elements]) / length(elements) for i in 1:2)
        value = hypot(jx, jy)
        value > limits[1] || continue
        u, v = (jx, jy) ./ value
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

model = models.on
mm_per_day = 1000 * 86400
h_D, h = 1000 .* darcy_head(model), 1000 .* head(model, t_map)      # mm
h_limits = extrema([h_D; h])
q_limits = (0.01, 100.0)
flow_figure = plot(
    colour_map(model, h_D, "(a) Head, Darcy flow", "h (mm)"; color=:viridis, clims=h_limits),
    colour_map(model, h, "(b) Head, with electroosmosis, t = 24 h", "h (mm)"; color=:viridis, clims=h_limits),
    vector_map(model, darcy_flow(model) .* mm_per_day, "(c) Darcy flow", "|q| (mm/d)", q_limits),
    vector_map(
        model,
        electroosmotic_flow(model, t_map) .* mm_per_day,
        "(d) Electroosmotic flow, t = 24 h",
        "|q| (mm/d)",
        q_limits,
    );
    layout=(2, 2),
    size=(1400, 620),
    margin=5Plots.mm,
)
savefig(flow_figure, joinpath(output, "2D_clay_lens_porous_wells_water_flow.png")) #src
println("Figure saved in ", joinpath(output, "2D_clay_lens_porous_wells_water_flow.png")) #src
#hide-end
#md flow_figure #hide

# The flux of dissolved nickel is the sum of the fluxes of its aqueous species, whose components in each element
# are computed with [`species_flux`](@ref).
nickel = [s.name for s in species if startswith(s.name, "Ni")]
nickel_flux(model, t) = map(+, (species_flux(model, name, t) for name in nickel)...)     # mol m⁻² s⁻¹
fluxes = map(model -> nickel_flux(model, t_map), models)
#md nothing #hide

# The figure shows the magnitude (colours) and the direction (arrows) of the components of this flux after 24 h,
# without (left) and with (right) pH control: diffusion (a, b), electromigration (c, d), advection with the Darcy
# flow (e, f), mechanical dispersion (g, h) and electroosmotic flux (i, j).
#
# In the lens, nickel is transported towards the cathode by electromigration and electroosmosis, whereas advection
# with the Darcy flow is negligible. These fluxes are nearly the same in the two cases, and the pH control has
# therefore little effect on the removal of nickel from the lens. In the sand, nickel is also displaced towards the
# outlet by advection with the Darcy flow, which is the largest component of the flux.
#
# Without pH control, the fluxes towards the cathode decrease sharply at the alkaline front, where nickel
# precipitates. With pH control, they extend through the lining to the cathode well.

#hide-begin
components = (
    (:diffusion, "Diffusion"),
    (:electromigration, "Electromigration"),
    (:darcy, "Advection (Darcy)"),
    (:dispersion, "Dispersion"),
    (:electroosmosis, "Electroosmotic flux"),
)
daily = map(J -> map(component -> component .* (1000 * 86400), J), fluxes)      # mmol m⁻² d⁻¹
letters = Iterators.Stateful('a':'j')
panels = []
for (component, what) in components, name in (:off, :on)
    J, title = daily[name][component], case_title(what, name)
    push!(panels, vector_map(models[name], J, title, "|J| (mmol m⁻² d⁻¹)", (1.0e-3, 100.0)))
end
flux_figure = plot(panels...; layout=(5, 2), size=(1400, 1450), margin=5Plots.mm)
savefig(flux_figure, joinpath(output, "2D_clay_lens_porous_wells_fluxes.png")) #src
println("Figure saved in ", joinpath(output, "2D_clay_lens_porous_wells_fluxes.png")) #src
#hide-end
#md flux_figure #hide
