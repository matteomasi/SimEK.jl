#=
# Mechanical dispersion: PHREEQC benchmark

Mechanical dispersion arises from pore-scale variations in water velocity and is represented 
as a contribution to solute spreading along the flow direction. Since it transports dissolved 
species with the pore water, it does not directly contribute to electromigration. 
In SimEK `Model1D`, the mechanical dispersion coefficient ``\alpha_L |q|``, where ``\alpha_L`` is the longitudinal 
dispersivity (m) and ``q`` is the water flux (m/s), is added to the effective diffusion coefficient 
in the concentration-gradient term only (see [Mechanical dispersion](@ref dispersion)).

PHREEQC adopts the same formulation. Advective transport accounts for mechanical dispersion by 
mixing neighbouring cells with a common mixing factor for all species, while multicomponent molecular 
diffusion is treated separately. In this example, electrolyte transport through a column is simulated 
for two values of longitudinal dispersivity and the results are compared with those obtained 
using the Nernst–Planck module of PHREEQC ([Appelo, 2017](@ref dispersion-references)).
The PHREEQC version used to perform the simulations is 3.9.0.

PHREEQC does not account for an externally applied electric potential in its advective transport formulation. 
Accordingly, no electric current is imposed in this benchmark, and the ions interact through the diffusion 
potential alone, as in [Coulombic interactions in a flow-through column](1D_coulombic_interactions.md).


## Setup

The column (``L`` = 10 cm, ``n`` = 0.4, ``\tau`` = 0.5, ``K_h`` = 10⁻⁵ m/s) is the same as in
[Coulombic interactions in a flow-through column](1D_coulombic_interactions.md): a hydraulic
head gradient of 8 × 10⁻³, imposed across the column, drives a pore-water velocity
``v`` = 2 × 10⁻⁷ m/s. The pore water
initially contains 0.01 mol/m³ of MgCl₂ at pH 7, and a solution with ``c_0`` = 1 mol/m³ of
MgCl₂ enters the column at ``x = 0``. The mechanical dispersion coefficients for
``\alpha_L`` = 1 mm and 10 mm, ``\alpha_L v`` = 2 × 10⁻¹⁰ and 2 × 10⁻⁹ m²/s, are
respectively smaller and larger than the pore diffusion coefficient of MgCl₂,
6.2 × 10⁻¹⁰ m²/s. The speciation is computed by PhreeqcRM with the database
`minteq.v4.dat`, with the same diffusion coefficients as in
[Surface complexation: PHREEQC benchmark](1D_complexation_phreeqc.md).

## Reference solution

The reference solution is computed by PHREEQC with the input file
`data/1D_dispersion_phreeqc.phr`, on 100 cells of 1 mm with a time step of 5000 s (the
residence time of the water in a cell). The pore diffusion coefficient ``\tau D_w`` is
obtained with the porosity exponent ``\ln \tau / \ln n = 0.7565`` of `-multi_d`. PHREEQC
computes the diffusive fluxes from the activity gradients, whereas SimEK uses the
concentration gradients; the ionic strength of the inflow is therefore kept low
(3 × 10⁻³ mol/kgw).

The PhreeqcRM library must be set (see [Installation](../../../guide/installation.md)). 

The benchmark script can be run from the repository root:

```console
julia --project=examples examples/benchmarks/1D/1D_dispersion_phreeqc.jl
```
=#

using SimEK
using Plots
using Printf
default(; guidefontsize=13, tickfontsize=11, legendfontsize=10, linewidth=2)   # titles: default size

output = joinpath(@__DIR__, "output") #src
mkpath(output) #src

library = phreeqcrm_library()
library === nothing && error("The PhreeqcRM library is not set; see set_phreeqcrm_library")
database = joinpath(dirname(dirname(library)), "database", "minteq.v4.dat")
#md nothing #hide

# The reactions of the database are redefined with the diffusion coefficients (`-dw`).
# SOLUTION 1 is the initial pore water and SOLUTION 2 the inflow.
input = """
SOLUTION_SPECIES
H+ = H+;  log_k 0;  -dw 9.31e-9
Mg+2 = Mg+2;  log_k 0;  -dw 0.705e-9
Cl- = Cl-;  log_k 0;  -dw 2.03e-9
H2O = OH- + H+;  log_k -13.997;  delta_h 55.81 kJ;  -gamma 3.5 0;  -dw 5.27e-9
SOLUTION 1
pH 7;  Mg 0.01;  Cl 0.02 charge
SOLUTION 2
pH 7;  Mg 1;  Cl 2 charge
END
"""
#md nothing #hide

# Create an instance of PhreeqcRM and read the database, and the input file.
reactions = PhreeqcRM(; database, input)
#md nothing #hide

# Get the list of all aqueous species (except water) to be transported.
# The default diffusion coefficient of 10⁻⁹ m²/s is assigned to the
# species without `-dw`.
species = transported_species(reactions)

L = 0.1                                # column length (m)
porosity, tortuosity = 0.4, 0.5
K_h = 1.0e-5                           # hydraulic conductivity (m/s)
i_h = 8.0e-3                           # hydraulic head gradient (–)
c0 = 1.0                               # Mg²⁺ in the inflow (mol/m³)
dispersivities = [1.0e-3, 1.0e-2]      # m
ref_files = ["1mm", "10mm"]            # suffixes of the reference files (dispersivities in mm)
#md nothing #hide

# Define the geometry and create the mesh. 
# The column consists of a single domain, discretised on a uniform grid of 0.25 mm.
geometry = Geometry1D()
add_domain!(geometry, Interval1D(0.0, L))
grid = mesh(geometry; h=2.5e-4)

# Creates the 1D model (as a function of the longitudinal dispersivity).
# The current density is zero along the column, and the reference potential is set at the inlet (left).
# The longitudinal dispersivity is set using ([`Dispersivity`](@ref)).
function column(α_L)
    medium = PorousMedium(;
        porosity, tortuosity, hydraulic_conductivity=K_h, dispersion=Dispersivity(; longitudinal=α_L)
    )
    return Model1D(
        grid;
        species,
        initial=(solution=1,),
        medium,
        boundaries=(left=Reservoir(; solution=2, potential=0.0, head=i_h * L), right=Outflow()),
        reactions,
    )
end
models = [column(α) for α in dispersivities]
display(models[2]) #src
println() #src
#md models[2]

# Run the models
Δt = 5000.0                            # time step of PHREEQC (s)
times = collect(2:2:200) .* Δt
t_p = 60Δt                             # time of the profiles (s)
for (α, model) in zip(dispersivities, models) #src
    @printf("Dispersivity α_L = %.0f mm\n", α * 1000) #src
    run!(model, times; coupling_step=Δt) #src
end #src
#md foreach(solve_flow!, models) #hide
#md for model in models
#md     run!(model, times; coupling_step=Δt, progress=false)
#md end
#md nothing #hide

# Read the output from PHREEQC, which contains the profiles at ``t_p`` = 3 × 10⁵ s
# and the concentrations at the outlet after each time step.
#hide-begin
function read_table(file)
    lines = filter(!isempty, strip.(readlines(file)))
    header = split(lines[1], '\t') # separator is tab 
    rows = [parse.(Float64, split(line, '\t')) for line in lines[2:end]]
    return Dict(String(h) => [row[k] for row in rows] for (k, h) in enumerate(header))
end
data = joinpath(pkgdir(SimEK), "examples", "benchmarks", "1D", "data")
profiles = [read_table(joinpath(data, "1D_dispersion_phreeqc_profiles_$suffix.tsv")) for suffix in ref_files]
outlets = [read_table(joinpath(data, "1D_dispersion_phreeqc_outlet_$suffix.tsv")) for suffix in ref_files]
#hide-end
#md nothing #hide

# PHREEQC does not compute the potential without an applied potential. The reference
# potential is obtained from the PHREEQC concentrations with the condition of zero current:
#
# ```math
# \frac{\partial \phi}{\partial x} = -\frac{R T}{F}
# \frac{\sum_i z_i D_i \, \partial c_i / \partial x}{\sum_i z_i^2 D_i c_i},
# ```
#
# where ``D_i`` are the diffusion coefficients in water; it is integrated from the inlet,
# where ``\phi = 0``.
#hide-begin
D = Dict(s.name => s.D for s in species)
z = Dict(s.name => s.z for s in species)
RT_F = GAS_CONSTANT * 298.15 / FARADAY
ions = ["Mg+2" => "Mg", "MgOH+" => "MgOH", "Cl-" => "Cl", "H+" => "H", "OH-" => "OH"]   # species => column

function zero_current_potential(ref)
    φ = zeros(length(ref["x_m"]))
    for k in 1:(length(φ) - 1)
        Δc(col) = ref[col][k + 1] - ref[col][k]
        c̄(col) = (ref[col][k + 1] + ref[col][k]) / 2
        numerator = sum(z[name] * D[name] * Δc(col) for (name, col) in ions)
        denominator = sum(z[name]^2 * D[name] * c̄(col) for (name, col) in ions)
        φ[k + 1] = φ[k] - RT_F * numerator / denominator
    end
    return φ
end
#hide-end
#md nothing #hide

# Maximum deviations from PHREEQC: the concentrations relative to the inflow concentration #src
# of each ion, the potential relative to the largest potential difference. #src
x = coordinates(models[1]) #src
node(xq) = argmin(abs.(x .- xq)) #src
println("\nMaximum deviation from PHREEQC (concentrations relative to the inflow, potential") #src
println("relative to the largest potential difference)") #src
println("  α_L (mm)   Mg²⁺ at t_p   Cl⁻ at t_p    φ at t_p   Mg²⁺ at x = L") #src
for (k, α) in enumerate(dispersivities) #src
    model, ref, out = models[k], profiles[k], outlets[k] #src
    nodes = node.(ref["x_m"]) #src
    profile_deviation(name, col, c_in) = maximum(abs.(concentration(model, name, t_p)[nodes] .- ref[col])) / c_in #src
    φ, φ_ref = electric_potential(model, t_p)[nodes], zero_current_potential(ref) #src
    common = [j for j in eachindex(out["time_s"]) if out["time_s"][j] in times] #src
    outlet = [concentration(model, "Mg+2", out["time_s"][j])[end] - out["Mg"][j] for j in common] #src
    @printf( #src
        "%10.0f %13.2e %12.2e %11.2e %15.2e\n", #src
        α * 1000, #src
        profile_deviation("Mg+2", "Mg", c0), #src
        profile_deviation("Cl-", "Cl", 2c0), #src
        maximum(abs.(φ .- φ_ref)) / maximum(abs, φ_ref), #src
        maximum(abs, outlet) / c0 #src
    ) #src
end #src

# The figure shows (a) the concentration of Mg²⁺ at the outlet as a function of the number of
# pore volumes, ``v t / L``, and (b) the concentration of Mg²⁺, (c) the electric potential
# and (d) the components of the flux of Mg²⁺ at ``t_p`` = 3 × 10⁵ s (0.6 pore volumes). The
# fluxes are computed with [`species_flux`](@ref); the advective flux is not shown.

#hide-begin
x = coordinates(models[1])
v = darcy_flow(models[1]) / porosity             # pore-water velocity (m/s)
colors = ["#0072B2", "#D55E00"]                  # dispersivities (Okabe–Ito palette, colour-blind safe)
styles = [:solid, :dot]                          # dispersivities
component_colors = ["#009E73", "#0072B2", "#CC79A7"]
marker = (; markerstrokewidth=0, markersize=3.5)
xm = (x[1:(end - 1)] .+ x[2:end]) ./ 2          # midpoints between the nodes (fluxes)
α_label(α) = @sprintf("\$\\alpha_\\mathrm{L}\$ = %.0f mm", α * 1000)
reference_symbol(p) = scatter!(p, [NaN], [NaN]; color=:gray, label="PHREEQC", marker...)

# (a) Concentration of Mg²⁺ at the outlet
p1 = plot(; title="(a) Mg²⁺ at the outlet, x = L", xlabel="pore volumes", ylabel=raw"$c/c_0$", legend=:bottomright)
for (k, α) in enumerate(dispersivities)
    out = outlets[k]
    points = 1:4:length(out["time_s"])
    scatter!(p1, v .* out["time_s"][points] ./ L, out["Mg"][points] ./ c0; color=colors[k], label="", marker...)
    c = [concentration(models[k], "Mg+2", t)[end] for t in times] ./ c0
    plot!(p1, v .* times ./ L, c; color=colors[k], linestyle=styles[k], label="SimEK, $(α_label(α))")
end
reference_symbol(p1)

# (b) Concentration profiles of Mg²⁺
p2 = plot(; title="(b) Mg²⁺, t = 0.6 pore volumes", xlabel="x (cm)", ylabel=raw"$c/c_0$", legend=:bottomleft)
for (k, α) in enumerate(dispersivities)
    ref = profiles[k]
    points = 2:3:length(ref["x_m"])
    scatter!(p2, ref["x_m"][points] .* 100, ref["Mg"][points] ./ c0; color=colors[k], label="", marker...)
    c = concentration(models[k], "Mg+2", t_p) ./ c0
    plot!(p2, x .* 100, c; color=colors[k], linestyle=styles[k], label="SimEK, $(α_label(α))")
end
reference_symbol(p2)

# (c) Electric potential
p3 = plot(; title="(c) Electric potential, t = 0.6 pore volumes", xlabel="x (cm)", ylabel="φ (mV)", legend=:bottomleft)
for (k, α) in enumerate(dispersivities)
    ref = profiles[k]
    points = 2:3:length(ref["x_m"])
    φ_ref = zero_current_potential(ref)
    scatter!(p3, ref["x_m"][points] .* 100, φ_ref[points] .* 1000; color=colors[k], label="", marker...)
    φ = electric_potential(models[k], t_p) .* 1000
    plot!(p3, x .* 100, φ; color=colors[k], linestyle=styles[k], label="SimEK, $(α_label(α))")
end
reference_symbol(p3)

# (d) Components of the flux of Mg²⁺
fluxes = [species_flux(model, "Mg+2", t_p) for model in models]
components = [(:dispersion, "dispersion"), (:diffusion, "diffusion"), (:electromigration, "electromigration")]
J = [getproperty(f, c) .* 1e9 for f in fluxes for (c, _) in components]   # nmol m⁻² s⁻¹
lo, hi = minimum(minimum, [J; [[0.0]]]), maximum(maximum, J)
p4 = plot(;
    title="(d) Mg²⁺ fluxes, t = 0.6 pore volumes",
    xlabel="x (cm)",
    ylabel="J (nmol m⁻² s⁻¹)",
    ylims=(lo - 0.05(hi - lo), hi + 0.45(hi - lo)),   # space for the legend above the curves
    legend=:top,
    legend_columns=2,
)
for (k, flux) in enumerate(fluxes), ((c, _), color) in zip(components, component_colors)
    plot!(p4, xm .* 100, getproperty(flux, c) .* 1e9; color, linestyle=styles[k], label="")
end
for (j, ((_, label), color)) in enumerate(zip(components, component_colors))
    plot!(p4, [NaN], [NaN]; color, label)
    if j <= length(dispersivities)
        plot!(p4, [NaN], [NaN]; color=:black, linestyle=styles[j], label=α_label(dispersivities[j]))
    else
        plot!(p4, [NaN], [NaN]; linealpha=0, label=" ")
    end
end

figure = plot(p1, p2, p3, p4; layout=(2, 2), size=(1000, 800), margin=5Plots.mm)
savefig(figure, joinpath(output, "1D_dispersion_phreeqc.png")) #src
println("Figure saved in ", joinpath(output, "1D_dispersion_phreeqc.png")) #src
#hide-end
#md figure #hide

#=
## [References](@id dispersion-references)

Appelo, C.A.J., 2017. Solute transport solved with the Nernst–Planck equation for concrete
pores with ‘free’ water and a double layer. Cem. Concr. Res. 101, 102–113.
[https://doi.org/10.1016/j.cemconres.2017.08.030](https://doi.org/10.1016/j.cemconres.2017.08.030)
=#
