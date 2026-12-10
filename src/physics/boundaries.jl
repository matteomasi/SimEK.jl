# Boundary conditions at the ends of the domain (electrodes and hydraulic heads).

"Boundary condition for the concentrations and the electric potential."
abstract type BoundaryCondition end

"""
    Reservoir(concentrations; potential, head=0.0)
    Reservoir(concentrations; current_density, head=0.0)
    Reservoir(; solution, potential, head=0.0)
    Reservoir(; solution, current_density, head=0.0)

Create a boundary condition for an end of the domain that is in contact with a well-mixed
reservoir of constant composition. The concentrations of the reservoir are prescribed at
the boundary as Dirichlet conditions. They are given by `concentrations`, a dictionary
that maps species names to concentrations (mol m⁻³); species that are not listed are
assumed to be absent. The composition of the reservoir is required to be electroneutral.
In a model with geochemical reactions, the composition is instead defined by the number of
a `solution` in the PHREEQC input.

The boundary condition for the electric potential is specified using one of the
following keyword arguments:
- `potential`: fixed electric potential (V), a Dirichlet condition (voltage control);
- `current_density`: fixed electric current density (A m⁻²) applied at the boundary, per
  unit cross-sectional area of the medium (current control). It is positive at the anode,
  where the current flows into the domain, and negative at the cathode. The potential of
  the boundary is then computed. Current control requires the
  [`Electroneutrality`](@ref) formulation and a fixed potential at the other boundary. A
  current density of zero describes a system without applied current; it is also allowed
  with the [`Laplace`](@ref) formulation, which then gives a uniform potential.

The piezometric `head` (m) of the reservoir is constant. A Darcy flux (pressure-driven
flow) results when the heads at the two boundaries differ; it requires a positive hydraulic
conductivity of the medium (see the section Water flow of [`Model1D`](@ref)).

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
        throw(ArgumentError("A $type requires either a potential or a current density, but not both"))
    return potential === nothing ? nothing : Float64(potential),
    current_density === nothing ? nothing : Float64(current_density)
end

@doc raw"""
    Compartment(concentrations; volume, flow=0.0, current_density, head=0.0)
    Compartment(concentrations; volume, flow=0.0, potential, head=0.0)
    Compartment(; initial, volume, flow=0.0, current_density, head=0.0)
    Compartment(; initial, volume, flow=0.0, potential, head=0.0)

Create a boundary condition for an end of the column that is in contact with an electrode
compartment, defined as a well-mixed solution of volume ``V`` (m³, `volume`). The
compartment can be optionally flushed with deionised water at the volumetric rate ``Q`` (m³ s⁻¹, `flow`),
and an equal volume of solution flows out. The concentrations in the compartment change as
a result of the fluxes exchanged with the column, the outflow and water electrolysis at the
electrode:

```math
V \frac{\mathrm{d} c_i}{\mathrm{d} t} = \mp A J_i - (Q + A q_\mathrm{in}) c_i + R_i,
```

with ``A`` the cross-sectional area of the column (the `area` of the model), ``J_i`` the
flux at the boundary in the ``+x`` direction (``-`` at the left, ``+`` at the right
boundary) and ``q_\mathrm{in} \ge 0`` the water flux from the column into the compartment,
which overflows. A compartment from which water flows into the column is refilled with
deionised water, so that its volume and its piezometric `head` (m) remain constant.
Electrolysis produces H⁺ at the anode
(``\mathrm{2\,H_2O \to O_2 + 4\,H^+ + 4\,e^-}``) and OH⁻ at the cathode
(``\mathrm{2\,H_2O + 2\,e^- \to H_2 + 2\,OH^-}``), at the rate ``R_i = I / F``, where ``I``
is the current; the gases are assumed to escape.

The initial composition is given by `concentrations` (mol m⁻³) or, in a model with
geochemical reactions, by the numbers of PHREEQC definitions, e.g.
`initial=(solution=2, equilibrium_phases=2)`; with geochemical reactions, the solution of
the compartment reacts at every coupling step, like the pore water.

The boundary condition for the electric potential is specified as for a
[`Reservoir`](@ref), by either `potential` or `current_density`. Under current control, the
electrolysis rate is computed from the applied current, which is equal at both electrodes.
Under voltage control, where the potential is prescribed at both boundaries, the
electrolysis rate is computed from the current between the compartment and the column.
The charge produced by electrolysis is thus equal to the charge transferred to the column,
and the compartment remains electroneutral. In this case, the anode is identified as the
electrode at which the current enters the column, and both H⁺ and OH⁻ must be included
among the species of the model.
"""
struct Compartment <: BoundaryCondition
    concentrations::Dict{String,Float64}
    initial::Union{NamedTuple,Nothing}
    volume::Float64
    flow::Float64
    potential::Union{Float64,Nothing}
    current_density::Union{Float64,Nothing}
    head::Float64
end

function Compartment(
    concentrations::AbstractDict;
    volume::Real,
    flow::Real=0.0,
    potential::Union{Real,Nothing}=nothing,
    current_density::Union{Real,Nothing}=nothing,
    head::Real=0.0,
)
    c = Dict(String(k) => Float64(v) for (k, v) in concentrations)
    return _compartment(c, nothing, volume, flow, potential, current_density, head)
end

function Compartment(;
    initial::NamedTuple,
    volume::Real,
    flow::Real=0.0,
    potential::Union{Real,Nothing}=nothing,
    current_density::Union{Real,Nothing}=nothing,
    head::Real=0.0,
)
    return _compartment(Dict{String,Float64}(), initial, volume, flow, potential, current_density, head)
end

function _compartment(concentrations, initial, volume, flow, potential, current_density, head)
    volume > 0 || throw(ArgumentError("The volume of a compartment must be positive"))
    flow >= 0 || throw(ArgumentError("The flushing rate of a compartment must be non-negative"))
    electric = _electric_condition("Compartment", potential, current_density)
    return Compartment(concentrations, initial, Float64(volume), Float64(flow), electric..., _head(head))
end

@doc raw"""
    Outflow(; head=0.0)

Boundary condition at the end (outlet) of the domain, such as the outlet of a column 
from which the effluent is collected. Unlike a [`Reservoir`](@ref), the solute
concentrations are not prescribed but determined by the solution within the domain. 
Solutes are assumed to leave the domain exclusively by advection:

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
the current density is consequently zero along the whole domain, and the potential is prescribed 
at the other boundary, where it serves as the reference.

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

"Whether the potential is fixed at the boundary (voltage control)."
fixed_potential(b::BoundaryCondition) = b.potential !== nothing
fixed_potential(::Outflow) = false

# Current density applied at a boundary without fixed potential (A m⁻²)
applied_current_density(b::BoundaryCondition) = b.current_density
applied_current_density(::Outflow) = 0.0

# PHREEQC definitions of the boundary node in a model with geochemical reactions
function phreeqc_definitions(b::Reservoir)
    b.solution === nothing && throw(ArgumentError("With geochemical reactions, reservoirs are PHREEQC solutions"))
    return (solution=b.solution,)
end

function phreeqc_definitions(b::Compartment)
    b.initial === nothing &&
        throw(ArgumentError("With geochemical reactions, compartments are given by PHREEQC definitions (`initial`)"))
    return b.initial
end

# The node of an outflow boundary has the initial definitions of the medium
phreeqc_definitions(::Outflow) = nothing
