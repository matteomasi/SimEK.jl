# Boundary conditions at the ends of the domain (electrodes and hydraulic heads).

"Boundary condition for the concentrations and the electric potential."
abstract type BoundaryCondition end

"""
    Reservoir(concentrations; potential, head=0.0)
    Reservoir(concentrations; current_density, head=0.0)
    Reservoir(; solution, potential, head=0.0)
    Reservoir(; solution, current_density, head=0.0)

Defines a boundary condition at an end of the domain in contact with a well-mixed reservoir 
of constant composition (Dirichlet condition). 

The `concentrations` keyword accepts a dictionary mapping species names to concentrations (mol m⁻³); 
species not listed are assumed to be absent. The reservoir composition must satisfy electroneutrality.

In models coupled with PhreeqcRM (using the `reactions` keyword of [`Model1D`](@ref))), the composition is 
specified by the number of a `SOLUTION` defined in the PHREEQC input.

The boundary condition for the electric potential is specified using one of the
following keyword arguments:
- `potential`: fixed electric potential (V), a Dirichlet condition (voltage control);
- `current_density`: specified electric current density (A m⁻²) at the boundary, 
   expressed per unit cross-sectional area of the porous medium (current control). 
   It is positive at the anode, where current enters the domain, and negative at the 
   cathode. The potential at the boundary is computed by the model. In two dimensions, 
   a non-zero current density is the mean value over the boundary, and the potential is 
   uniform along the boundary. Current control requires the 
   [`Electroneutrality`](@ref) formulation and a fixed potential at another boundary. 
   A zero current density represents the absence of an externally applied current. 
   It is also allowed in conjunction with the [`Laplace`](@ref) formulation, 
   in which case the potential is uniform.

The piezometric head of the reservoir (m, `head`) is assumed to be constant. A Darcy flux
(pressure-driven flow) is established when a hydraulic head gradient is imposed across the
column by the heads specified at the boundaries; this flux requires that a positive
hydraulic conductivity of the porous medium is specified (see the section Water flow of
[`Model1D`](@ref)).

# Examples
```julia
Reservoir(Dict("Na+" => 10.0, "Cl-" => 10.0); potential=3.0)
Reservoir(Dict("Na+" => 10.0, "Cl-" => 10.0); current_density=5.0, head=0.1)
Reservoir(; solution=2, potential=3.0)
```
"""
struct Reservoir <: BoundaryCondition
    concentrations::Dict{String,Float64}
    solution::Union{Int,Nothing}
    potential::Union{Float64,Nothing}
    current_density::Union{Float64,Nothing}
    head::Float64
end

function Reservoir(
    concentrations::AbstractDict;
    potential::Union{Real,Nothing}=nothing,
    current_density::Union{Real,Nothing}=nothing,
    head::Real=0.0,
)
    c = Dict(String(k) => Float64(v) for (k, v) in concentrations)
    return _reservoir(c, nothing, potential, current_density, head)
end

function Reservoir(;
    solution::Integer,
    potential::Union{Real,Nothing}=nothing,
    current_density::Union{Real,Nothing}=nothing,
    head::Real=0.0,
)
    return _reservoir(Dict{String,Float64}(), Int(solution), potential, current_density, head)
end

function _reservoir(concentrations, solution, potential, current_density, head)
    electric = _electric_condition("Reservoir", potential, current_density)
    return Reservoir(concentrations, solution, electric..., _head(head))
end

function _head(head)
    isfinite(head) || throw(ArgumentError("The hydraulic head must be finite, got $head"))
    return Float64(head)
end

function _electric_condition(type, potential, current_density)
    xor(potential === nothing, current_density === nothing) ||
        throw(ArgumentError("$type requires either a potential or a current density, but not both"))
    return potential === nothing ? nothing : Float64(potential),
    current_density === nothing ? nothing : Float64(current_density)
end

@doc raw"""
    Compartment(concentrations; volume, flow=0.0, supply=Dict(), potential, head=0.0)
    Compartment(concentrations; volume, flow=0.0, supply=Dict(), current_density, head=0.0)
    Compartment(; initial, volume, flow=0.0, supply=nothing, potential, head=0.0)
    Compartment(; initial, volume, flow=0.0, supply=nothing, current_density, head=0.0)

Defines a boundary condition coupling the porous medium to an electrode compartment, modelled as 
a well-mixed solution whose composition evolves through species exchange with the porous medium, 
water electrolysis and external solution supply (see [Electrode compartments](@ref electrode-compartments)).

The initial composition is specified by `concentrations`, a dictionary of concentrations (mol m⁻³).
The following keyword arguments are available:
- `volume`: volume of the compartment (m³), which remains constant;
- `flow`: rate at which a solution is supplied to the compartment (m³ s⁻¹). The solution in the
  compartment flows out at the same rate;
- `supply`: composition of the supplied solution, as a dictionary of concentrations (mol m⁻³). By
  default, deionised water is supplied;
- `potential` or `current_density`: boundary condition for the electric potential, as for a
  [`Reservoir`](@ref);
- `head`: piezometric head (m).

In a model coupled with PhreeqcRM, `initial` contains the numbers of the PHREEQC definitions of the
compartment, and `supply` the number of the supplied solution. The solution in the compartment reacts
at every coupling step.

The initial and the supplied solutions must be electroneutral. The species produced by electrolysis,
H⁺ at the anode and OH⁻ at the cathode, must be included in the model; both are required if the
potential is specified at all electrodes.

# Examples
```julia
electrolyte = Dict("Na+" => 10.0, "Cl-" => 10.0)
acid = Dict("H+" => 10.0, "Cl-" => 10.0)
Compartment(electrolyte; volume=1.0e-4, potential=5.0)
Compartment(electrolyte; volume=1.0e-4, flow=1.0e-8, supply=acid, potential=0.0)
Compartment(; initial=(solution=2, equilibrium_phases=2), volume=1.0e-4, potential=0.0)
Compartment(; initial=(solution=2,), volume=1.0e-4, flow=1.0e-8, supply=(solution=3,), potential=0.0)
```
"""
struct Compartment <: BoundaryCondition
    concentrations::Dict{String,Float64}
    initial::Union{NamedTuple,Nothing}
    volume::Float64
    flow::Float64
    supply::Dict{String,Float64}
    supply_solution::Union{Int,Nothing}
    potential::Union{Float64,Nothing}
    current_density::Union{Float64,Nothing}
    head::Float64
end

function Compartment(
    concentrations::AbstractDict;
    volume::Real,
    flow::Real=0.0,
    supply=Dict{String,Float64}(),
    potential::Union{Real,Nothing}=nothing,
    current_density::Union{Real,Nothing}=nothing,
    head::Real=0.0,
)
    supply isa AbstractDict ||
        throw(ArgumentError("`supply` must be a dictionary of concentrations, got $(repr(supply))"))
    c, c_s = (Dict{String,Float64}(String(k) => v for (k, v) in values) for values in (concentrations, supply))
    return _compartment(c, nothing, volume, flow, c_s, nothing, potential, current_density, head)
end

function Compartment(;
    initial::NamedTuple,
    volume::Real,
    flow::Real=0.0,
    supply=nothing,
    potential::Union{Real,Nothing}=nothing,
    current_density::Union{Real,Nothing}=nothing,
    head::Real=0.0,
)
    supply === nothing ||
        supply isa NamedTuple{(:solution,),<:Tuple{Integer}} ||
        throw(ArgumentError("`supply` must contain the number of a PHREEQC solution, e.g. (solution=3,)"))
    solution = supply === nothing ? nothing : Int(supply.solution)
    empty = Dict{String,Float64}()
    return _compartment(empty, initial, volume, flow, empty, solution, potential, current_density, head)
end

function _compartment(concentrations, initial, volume, flow, supply, solution, potential, current_density, head)
    volume > 0 || throw(ArgumentError("The volume of a compartment must be positive"))
    flow >= 0 || throw(ArgumentError("The flow rate of a compartment must be non-negative"))
    electric = _electric_condition("Compartment", potential, current_density)
    return Compartment(
        concentrations, initial, Float64(volume), Float64(flow), supply, solution, electric..., _head(head)
    )
end

"""
    Electrode(; potential, electrolysis=false)
    Electrode(; current_density, electrolysis=false)


```julia
Electrode(; potential, electrolysis=false)
Electrode(; current_density, electrolysis=false)
```

Defines a boundary condition for a solid electrode in direct contact with the porous medium 
(see [Solid electrodes](@ref solid-electrodes)). The electrode is impermeable to water. 
The electric boundary condition is specified by either `potential` or `current_density`, 
as for a `Reservoir`.

The `electrolysis` keyword determines how the electric current is transferred from the electrode surface:

- `false` (default): the current is carried by the ions in the pore water, each contributing in proportion 
  to its contribution to the electrical conductivity. This idealised condition neglects electrode reactions.
- `true`: the current is carried by water electrolysis, producing H⁺ at the anode and OH⁻ at the cathode. 
  The electrode surface is impermeable to all other species. Both H⁺ and OH⁻ must be included in the model. 
  (Disclaimer: this is an experimental feature!)

# Examples
```julia
Electrode(; potential=5.0)
Electrode(; current_density=1.0)
Electrode(; potential=5.0, electrolysis=true)
```
"""
struct Electrode <: BoundaryCondition
    potential::Union{Float64,Nothing}
    current_density::Union{Float64,Nothing}
    electrolysis::Bool
end

function Electrode(;
    potential::Union{Real,Nothing}=nothing, current_density::Union{Real,Nothing}=nothing, electrolysis::Bool=false
)
    return Electrode(_electric_condition("Electrode", potential, current_density)..., electrolysis)
end

@doc raw"""
    Outflow(; head=0.0)

Boundary condition at the downstream end (outlet) of the domain, such as the outlet of a column 
from which the effluent is collected. Solutes are assumed to leave the domain exclusively 
by advection:

```math
\mathbf{J}_i \cdot \boldsymbol{\nu} = q_\mathrm{out} c_i,
```

where ``\boldsymbol{\nu}`` is the outward unit normal vector and ``q_\mathrm{out} \ge 0``
(m s⁻¹) is the water flux out of the domain. The diffusive and electromigration fluxes
across the boundary are therefore zero, which corresponds to the outlet condition of
Danckwerts. If water enters the domain through the boundary, for example by electroosmosis,
it is assumed to carry no solutes; in the absence of water flow, the boundary is
impermeable to the solutes.

The electric current across an outflow boundary is assumed to be zero. In one dimension,
the current density is consequently zero along the whole column. If the potential is not
fixed at any boundary of the model, it is set to zero at the node of the outflow boundary,
unless another reference node is selected (keyword `reference` of [`Model1D`](@ref)).

The piezometric `head` (m) at the boundary is constant. The Darcy flux is required to be
directed out of the domain, or to vanish.

# Example
```julia
Outflow()             # head 0
Outflow(; head=0.05)
```
"""
struct Outflow <: BoundaryCondition
    head::Float64
end

Outflow(; head::Real=0.0) = Outflow(_head(head))

@doc raw"""
    Inflow(concentrations; water_flux)
    Inflow(concentrations; head)
    Inflow(; solution, water_flux)
    Inflow(; solution, head)

Defines a boundary condition for water entering the domain with a constant composition, 
such as at the inlet of a column supplied by a pump. The composition of the inflowing water
is specified, but, unlike at a [`Reservoir`](@ref) boundary condition, fluxes are specified 
instead of concentrations.
The total flux of each species across the boundary is a Danckwerts boundary condition:

```math
\mathbf{J}_i \cdot \boldsymbol{\nu} = -q_\mathrm{in} c_{i,\mathrm{in}},
```

where ``\boldsymbol{\nu}`` is the outward unit normal vector, ``q_\mathrm{in} \ge 0``
(m s⁻¹) is the water flux into the domain, and ``c_{i,\mathrm{in}}`` (mol m⁻³) are the
concentrations of the inflowing water. 

The concentrations of the inflowing water are given by `concentrations`, a dictionary that
maps species names to concentrations; species that are not listed are assumed to be absent.
The composition of the inflowing water is required to be electroneutral. In a model coupled
with PhreeqcRM (keyword `reactions` of [`Model1D`](@ref)), the composition is instead
defined by the number of a `solution` in the PHREEQC input. The concentrations of the
transported species in this solution are computed by PhreeqcRM when the model is created,
and they remain constant.

The water flow through the boundary is specified by one of the following keyword
arguments:
- `water_flux`: the water flux into the domain, ``q_\mathrm{in}`` (m s⁻¹), that is, the
  volume of water that enters per unit area of the boundary and per unit time, for example
  the pumping rate divided by the cross-sectional area of a column;
- `head`: the constant piezometric head (m) at the boundary, from which the water flux is
  computed (see the section Water flow of [`Model1D`](@ref)). The Darcy flux is then
  required to be directed into the domain, or to vanish.

If water leaves the domain through the boundary, for example by electroosmosis, the
solutes leave with it, as at an [`Outflow`](@ref) boundary. The electric current across the
boundary is assumed to be zero.

# Examples
```julia
Inflow(Dict("Na+" => 10.0, "Cl-" => 10.0); water_flux=1.0e-6)
Inflow(Dict("Na+" => 10.0, "Cl-" => 10.0); head=0.05)
Inflow(; solution=2, water_flux=1.0e-6)
```
"""
struct Inflow <: BoundaryCondition
    concentrations::Dict{String,Float64}
    solution::Union{Int,Nothing}
    water_flux::Union{Float64,Nothing}
    head::Union{Float64,Nothing}
end

function Inflow(
    concentrations::AbstractDict; water_flux::Union{Real,Nothing}=nothing, head::Union{Real,Nothing}=nothing
)
    c = Dict(String(k) => Float64(v) for (k, v) in concentrations)
    return _inflow(c, nothing, water_flux, head)
end

function Inflow(; solution::Integer, water_flux::Union{Real,Nothing}=nothing, head::Union{Real,Nothing}=nothing)
    return _inflow(Dict{String,Float64}(), Int(solution), water_flux, head)
end

function _inflow(concentrations, solution, water_flux, head)
    xor(water_flux === nothing, head === nothing) ||
        throw(ArgumentError("An Inflow requires either a water flux or a head, but not both"))
    water_flux === nothing ||
        0 <= water_flux < Inf ||
        throw(ArgumentError("The water flux of an Inflow must be finite and non-negative, got $water_flux"))
    return Inflow(
        concentrations,
        solution,
        water_flux === nothing ? nothing : Float64(water_flux),
        head === nothing ? nothing : _head(head),
    )
end

@doc raw"""
    NoFlux()

Create a boundary condition for an impermeable and electrically insulating boundary, such
as the closed end of a column or the wall of a container. The fluxes of the solutes, of the
water and of the electric current across the boundary are zero:

```math
\mathbf{J}_i \cdot \boldsymbol{\nu} = 0, \qquad
\mathbf{q} \cdot \boldsymbol{\nu} = 0, \qquad
\mathbf{i} \cdot \boldsymbol{\nu} = 0,
```

where ``\boldsymbol{\nu}`` is the outward unit normal vector, ``\mathbf{q}`` (m s⁻¹) the
water flux and ``\mathbf{i}`` (A m⁻²) the current density. A boundary to which no condition
is assigned when the model is created is a `NoFlux` boundary (see the keyword `boundaries`
of [`Model1D`](@ref)).
"""
struct NoFlux <: BoundaryCondition end

"Whether the potential is fixed at the boundary (voltage control)."
fixed_potential(b::BoundaryCondition) = b.potential !== nothing
fixed_potential(::Union{Outflow,Inflow,NoFlux}) = false

# Concentrations of the water that enters through a boundary (mol m⁻³): the inflowing water, or the
# solution supplied to a compartment
supplied_concentrations(b::Inflow) = b.concentrations
supplied_concentrations(b::Compartment) = b.supply
supplied_concentrations(::BoundaryCondition) = Dict{String,Float64}()

# Current density applied at a boundary without fixed potential (A m⁻²)
applied_current_density(b::BoundaryCondition) = b.current_density
applied_current_density(::Union{Outflow,Inflow,NoFlux}) = 0.0

# Whether a non-zero current density is applied at a boundary
_has_applied_current(b::BoundaryCondition) = !fixed_potential(b) && !iszero(applied_current_density(b))

# Summary of a boundary condition for the display of a model
function _electric_summary(b)
    return fixed_potential(b) ? "φ = $(_format(b.potential)) V" : "i = $(_format(b.current_density)) A/m²"
end
_summary(b::Reservoir) = "reservoir, $(_electric_summary(b)), head $(_format(b.head)) m"
function _summary(b::Compartment)
    return "compartment of $(_format(b.volume)) m³, $(_electric_summary(b)), head $(_format(b.head)) m"
end
function _summary(b::Electrode)
    return "electrode, $(_electric_summary(b)), $(b.electrolysis ? "with" : "without") electrolysis"
end
_summary(b::Outflow) = "outflow, head $(_format(b.head)) m"
function _summary(b::Inflow)
    return b.head === nothing ? "inflow, water flux $(_format(b.water_flux)) m/s" : "inflow, head $(_format(b.head)) m"
end
_summary(::NoFlux) = "no flux"

# Water condition of a boundary: (:head, h), with h the piezometric head (m), or (:flux, q),
# with q ≥ 0 the specified water flux into the domain (m s⁻¹)
water_condition(b::Union{Reservoir,Compartment,Outflow}) = (:head, b.head)
water_condition(b::Inflow) = b.head === nothing ? (:flux, b.water_flux) : (:head, b.head)
water_condition(::Union{Electrode,NoFlux}) = (:flux, 0.0)

# Return the numbers of the PHREEQC definitions that set the initial composition of the
# boundary nodes, for example (solution=2,), or nothing if the nodes take the definitions of
# their domain
function phreeqc_definitions(b::Reservoir)
    b.solution === nothing &&
        throw(ArgumentError("A PHREEQC solution should be specified: use Reservoir(; solution=n, …)"))
    return (solution=b.solution,)
end

function phreeqc_definitions(b::Compartment)
    b.initial === nothing && throw(
        ArgumentError("A PHREEQC definition should be specified: " * "use Compartment(; initial=(solution=n,), …)")
    )
    return b.initial
end

# The nodes of the other boundaries have the initial definitions of their domain; the composition of
# the inflowing water is computed separately (see `boundary_solution`)
phreeqc_definitions(::Union{Electrode,Inflow,Outflow,NoFlux}) = nothing

# Return the number of the PHREEQC solution of a reservoir, of the inflowing water, or of the solution
# supplied to a compartment (nothing for deionised water)
boundary_solution(b::Reservoir) = phreeqc_definitions(b).solution
boundary_solution(b::Compartment) = b.supply_solution
boundary_solution(::BoundaryCondition) = nothing
function boundary_solution(b::Inflow)
    b.solution === nothing &&
        throw(ArgumentError("A PHREEQC solution should be specified: use Inflow(; solution=n, …)"))
    return b.solution
end
