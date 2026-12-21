# Reaction module
# Built-in kinetic reactions and PhreeqcRM coupling

# Supertype of the built-in reactions
abstract type KineticReaction end

@doc raw"""
    WaterDissociation(; pKw=14.0, rate=1.4e8)

Define the water dissociation reaction, ``\mathrm{H_2O \rightleftharpoons H^+ + OH^-}``, as a
kinetic reaction for a model that is not using the coupling with PhreeqcRM (keyword `reactions` of
[`Model1D`](@ref)). The reaction rate per unit bulk volume (mol m⁻³ s⁻¹) is:

```math
r = n k \left( c_\mathrm{H} c_\mathrm{OH} - K_w \right),
```

where ``n`` is the porosity, ``k`` (m³ mol⁻¹ s⁻¹, `rate`) the rate constant of the
recombination, ``c_\mathrm{H}`` and ``c_\mathrm{OH}`` (mol m⁻³) the pore-water
concentrations of H⁺ and OH⁻, and ``K_w = 10^{-\mathrm{p}K_w} \times 10^6`` (mol² m⁻⁶) the
ionic product of water. Concentrations are used in place of activities.
In an electrode compartment ([`Compartment`](@ref)), the same rate law applies to the
solution of the compartment, without the porosity.

The default rate constant, 1.4 × 10⁸ m³ mol⁻¹ s⁻¹, corresponds to the recombination rate 
constant measured by Eigen (1972) at 25 °C, 1.4 × 10¹¹ L mol⁻¹ s⁻¹ . The reaction is
therefore much faster than the transport, keeping the product ``c_\mathrm{H} c_\mathrm{OH}`` 
close to ``K_w`` (local equilibrium). The relaxation time of the reaction,
``1 / [k (c_\mathrm{H} + c_\mathrm{OH})]``, is about 4 × 10⁻⁵ s in pure water; because the
transport equations are integrated with implicit methods, this time does not constraint the
time step. With a smaller rate constant, the product of the concentrations can deviate from
``K_w`` where the acid and alkaline fronts meet. The values of `rate` and `pKw` (–) parameters
should be specifiedat the temperature of the case study, as no temperature correction is applied; 
the defaults are the values at 25 °C.


The species `H+` and `OH-` are required among the species of the model. Since PhreeqcRM
computes the equilibrium of water itself, this reaction is not combined with
[`PhreeqcRM`](@ref).

# Example
```julia
model = Model1D(grid; species, initial, boundaries, temperature=293.15,
    reactions=[WaterDissociation(; pKw=14.17)])         # pKw at 20 °C
```
"""
struct WaterDissociation <: KineticReaction
    pKw::Float64
    rate::Float64
end

function WaterDissociation(; pKw::Real=14.0, rate::Real=1.4e8)
    isfinite(pKw) || throw(ArgumentError("pKw must be finite, got $pKw"))
    0 < rate < Inf || throw(ArgumentError("The rate constant must be finite and positive, got $rate"))
    return WaterDissociation(Float64(pKw), Float64(rate))
end

# Ionic product of water (mol² m⁻⁶)
ionic_product(w::WaterDissociation) = 10.0^(-w.pKw) * 1.0e6

"""
    PhreeqcRM(; database, input, threads=1)

Set up the coupling with PhreeqcRM, using the `reactions` keyword of [`Model1D`](@ref). The
geochemical system is defined by the following keywords:
- `database`: the path to the PHREEQC database file;
- `input`: either the path to a PHREEQC input file or the input text itself. The input
  defines the solutions, reactants and selected output.

The model's initial and boundary conditions refer to these definitions by their
identifiers; for example, `(solution=1,)` refers to `SOLUTION 1`. The `threads` keyword sets
the number of threads used by PhreeqcRM (a value ≤ 0 uses all available processors).

Transport and geochemical reactions are computed sequentially at each coupling step 
of [`run!`](@ref) (see [Coupling with geochemical reactions](@ref coupling)).

# Example
```julia
reactions = PhreeqcRM(; database="phreeqc.dat", input="column.pqi")
```
"""
struct PhreeqcRM
    database::String
    input::String
    threads::Int
end

function PhreeqcRM(; database::AbstractString, input::AbstractString, threads::Integer=1)
    _check_phreeqc_files(database, input)
    return PhreeqcRM(String(database), String(input), Int(threads))
end

function Base.show(io::IO, r::PhreeqcRM)
    input = _is_input_file(r.input) ? repr(r.input) : "text of $(count('\n', r.input) + 1) lines"
    print(io, "PhreeqcRM(database=", repr(r.database), ", input=", input, ", threads=", r.threads, ")")
    return nothing
end

# The PHREEQC input is a file or a text of several lines. The text is excluded first, because
# `isfile` raises an error on Linux if it is longer than a file name can be.
_is_input_file(input) = !occursin('\n', input) && isfile(input)

# Error if the PHREEQC database is not found, or if the input is neither a file nor a text of
# several lines
function _check_phreeqc_files(database, input)
    isfile(database) || throw(ArgumentError("PHREEQC database not found: $database"))
    _is_input_file(input) || occursin('\n', input) || throw(ArgumentError("PHREEQC input file not found: $input"))
    return nothing
end

# Reactions of a model from the keyword `reactions`: nothing, a vector of built-in reactions,
# or the coupling with PhreeqcRM
_reactions(::Nothing) = nothing
_reactions(r::PhreeqcRM) = r

function _reactions(reactions::AbstractVector)
    any(r -> r isa PhreeqcRM, reactions) &&
        any(r -> r isa KineticReaction, reactions) &&
        throw(ArgumentError("PhreeqcRM cannot be combined with built-in reactions"))
    # Any other element, including PhreeqcRM(…) alone in a vector
    all(r -> r isa KineticReaction, reactions) || throw(
        ArgumentError(
            "`reactions` must be `nothing`, a vector of built-in reactions, e.g., [WaterDissociation()], or PhreeqcRM(…)",
        ),
    )
    count(r -> r isa WaterDissociation, reactions) <= 1 ||
        throw(ArgumentError("WaterDissociation is given more than once in `reactions`"))
    return KineticReaction[r for r in reactions]
end

function _reactions(r)
    return throw(
        ArgumentError(
            "`reactions` must be `nothing`, a vector of built-in reactions, e.g., [WaterDissociation()], or PhreeqcRM(…)",
        ),
    )
end

# Water dissociation among the reactions of a model, or nothing
function _water_dissociation(reactions::AbstractVector)
    j = findfirst(r -> r isa WaterDissociation, reactions)
    return j === nothing ? nothing : reactions[j]
end

_water_dissociation(::Union{Nothing,PhreeqcRM}) = nothing
