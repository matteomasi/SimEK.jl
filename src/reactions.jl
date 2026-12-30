# Reaction module
# Built-in reactions and PhreeqcRM coupling

# Supertype of the built-in reactions
abstract type BuiltInReaction end

@doc raw"""
    WaterDissociation(; pKw=14.0)

Define the water dissociation reaction, ``\mathrm{H_2O \rightleftharpoons H^+ + OH^-}``, for a model
that is not using the coupling with PhreeqcRM (keyword `reactions` of [`Model1D`](@ref) and
[`Model2D`](@ref)). H⁺ and OH⁻ are assumed to be at local equilibrium in the pore water and in the
electrode compartments:

```math
c_\mathrm{H} c_\mathrm{OH} = K_w,
```

where ``c_\mathrm{H}`` and ``c_\mathrm{OH}`` (mol m⁻³) are the pore-water concentrations of H⁺ and
OH⁻, and ``K_w = 10^{-\mathrm{p}K_w} \times 10^6`` (mol² m⁻⁶) is the ionic product of water.
Concentrations are used in place of activities. The default value of `pKw` (–) refers to 25 °C, and
no temperature correction is applied.

The species `H+` and `OH-` are required among the species of the model. Their specified
concentrations are adjusted to equilibrium without changing the difference
``c_\mathrm{H} - c_\mathrm{OH}``. If neither concentration is specified, both are set to their 
equilibrium values at pH 7.

Since PhreeqcRM computes the equilibrium of water itself, this reaction cannot be used in model using 
[`PhreeqcRM`](@ref) coupling.

# Example
```julia
model = Model1D(grid; species, initial, boundaries, temperature=293.15,
    reactions=[WaterDissociation(; pKw=14.17)])         # pKw at 20 °C
```
"""
struct WaterDissociation <: BuiltInReaction
    pKw::Float64
    function WaterDissociation(; pKw::Real=14.0)
        isfinite(pKw) || throw(ArgumentError("pKw must be finite, got $pKw"))
        return new(Float64(pKw))
    end
end

# Ionic product of water (mol² m⁻⁶)
ionic_product(w::WaterDissociation) = 10.0^(-w.pKw) * 1.0e6

"""
    PhreeqcRM(; database, input, threads=1)

Set up the coupling with PhreeqcRM, using the `reactions` keyword of [`Model1D`](@ref) and
[`Model2D`](@ref). The geochemical system is defined by the following keywords:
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
        any(r -> r isa BuiltInReaction, reactions) &&
        throw(ArgumentError("PhreeqcRM cannot be combined with built-in reactions"))
    # Any other element, including PhreeqcRM(…) alone in a vector
    all(r -> r isa BuiltInReaction, reactions) || throw(
        ArgumentError(
            "`reactions` must be `nothing`, a vector of built-in reactions, e.g., [WaterDissociation()], or PhreeqcRM(…)",
        ),
    )
    count(r -> r isa WaterDissociation, reactions) <= 1 ||
        throw(ArgumentError("WaterDissociation is given more than once in `reactions`"))
    return BuiltInReaction[r for r in reactions]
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

# Ionic product of water at each node (mol² m⁻⁶), for the equilibrium of H⁺ and OH⁻ during transport.
# With PhreeqcRM, it is the product of the initial concentrations `c` (species × nodes) computed by
# PHREEQC. An empty vector is returned if the equilibrium is not included.
function _ionic_product(reactions::PhreeqcRM, species, c)
    i, j = (findfirst(s -> s.name == name, species) for name in ("H+", "OH-"))
    return i === nothing || j === nothing ? Float64[] : c[i, :] .* c[j, :]
end
function _ionic_product(reactions, species, c)
    water = _water_dissociation(reactions)
    return water === nothing ? Float64[] : fill(ionic_product(water), size(c, 2))
end
