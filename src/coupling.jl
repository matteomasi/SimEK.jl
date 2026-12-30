# Coupling of transport and geochemical reactions using the sequential non-iterative (SNIA) approach.
# Over each coupling step, the transport equations are integrated first, and the reactions
# are then computed in every node with the transported concentrations.

"""
`Coupling` is a structure that contains the information needed for the coupling of transport 
and geochemical reactions, i.e., a chemistry object, the columns of the transported
species in PhreeqcRM, the list of nodes where reactions are computed, the nodes of each electrode 
compartment, and the PhreeqcRM selected output.
"""
struct Coupling
    chemistry::Chemistry
    columns::Vector{Int}
    nodes::Vector{Int}
    compartments::Vector{Vector{Int}}
    selected::Vector{Dict{String,Vector{Float64}}}
end

# Default diffusion coefficient (m² s⁻¹) of the aqueous species 
# (for the species without `-dw` in PHREEQC)
const DEFAULT_DIFFUSION = 1.0e-9

"""
    transported_species(reactions::PhreeqcRM; default_diffusion=1.0e-9) -> Vector{Species}

Return the species that are transported in a model with PhreeqcRM coupling, i.e., all
aqueous species of the PHREEQC system defined by `reactions` except H2O. 

The species of the system are determined by the elements of the solutions and reactants defined 
in the input. Each [`Species`](@ref) contains the charge number and the diffusion coefficient 
at 25 °C, as defined by `-dw` in the database or in a `SOLUTION_SPECIES` block of the input. The
species without `-dw` are assigned the diffusion coefficient `default_diffusion`
(m² s⁻¹); the default value, 10⁻⁹ m² s⁻¹ (same as in PHREEQC when using
multicomponent diffusion, with option `-multi_d` of `TRANSPORT`).

The vector can be inspected and modified before it is passed to [`Model1D`](@ref) or
[`Model2D`](@ref) with the keyword `species`. The diffusion coefficient of a species can be changed by assigning a new
value to its field `D`, as in the example below. Removing a species from the vector excludes 
it from transport, but it remains in the PhreeqcRM cells and participates in geochemical reactions.
If `species` keyword is not specified, the model transports all species returned 
by this function, using the `default_diffusion` as default value.


# Example
The diffusion coefficient of CaOH⁺ is set to 7 × 10⁻¹⁰ m² s⁻¹, and the other values are
kept:
```julia
reactions = PhreeqcRM(; database="path/to/phreeqc.dat", input)
species = transported_species(reactions)
i = findfirst(s -> s.name == "CaOH+", species)
species[i].D = 7.0e-10 # Assign a new diffusion coefficient to the species
model = Model1D(grid; species, initial=(solution=1,), boundaries, reactions)
```
"""
function transported_species(reactions::PhreeqcRM; default_diffusion::Real=DEFAULT_DIFFUSION)
    # A PhreeqcRM instance of one cell, in which the input is run but no cell is initialized
    chemistry = Chemistry(LibPhreeqcRM.RM_Create(1, 1), 1)
    try
        _load!(chemistry, reactions.database, reactions.input, nothing)
        # List of the aqueous species except H2O, in which the species without `-dw` are
        # assigned `default_diffusion`
        return [_with_diffusion(s, default_diffusion) for s in aqueous_species(chemistry) if s.name != "H2O"]
    finally
        close(chemistry)
    end
end

# Takes a species `s` and a default diffusion coefficient `D` (m² s⁻¹), and returns a species:
# - if `s` has a diffusion coefficient in the database (`-dw`), `s` is returned as it is;
# - if `s` has no diffusion coefficient (PhreeqcRM gives zero), `s` is returned with the
#   specified diffusion coefficient `D`.
_with_diffusion(s::Species, D::Real) = s.D > 0 ? s : Species(s.name, s.z, D)

"""
    select_species(chemistry, species) -> (Vector{Species}, columns)

Returns the transported species and the index of the corresponding column in the PhreeqcRM 
concentration matrix ([`species_concentrations`](@ref)). These indices are used at each coupling 
step to exchange concentrations between the transport model and PhreeqcRM ([`react_nodes!`](@ref)).

The argument `species` accepts one of the following forms:
- `nothing`: all aqueous species of the system are transported (except H2O), as returned by
  [`transported_species`](@ref);
- a vector of species names: the charge numbers and diffusion coefficients are taken from
  the database, and the species without a diffusion coefficient are assigned
  the default diffusion coefficient `DEFAULT_DIFFUSION`;
- a vector of [`Species`](@ref): the diffusion coefficients given by the user replace the
  values of the database. The charge number of each species must be equal to the charge
  number in the database, otherwise, an error is raised.

An error is also raised if a species is not an aqueous species of the PHREEQC system.
"""
function select_species(chemistry::Chemistry, species)
    all_species = aqueous_species(chemistry)
    selected = if species === nothing
        [_with_diffusion(s, DEFAULT_DIFFUSION) for s in all_species if s.name != "H2O"]
    else
        map(species) do s
            name = s isa Species ? s.name : String(s)
            i = findfirst(a -> a.name == name, all_species)
            i === nothing && throw(ArgumentError("\"$name\" is not an aqueous species of the PHREEQC system"))
            s isa Species || return _with_diffusion(all_species[i], DEFAULT_DIFFUSION)
            s.z == all_species[i].z || throw(
                ArgumentError("The charge number of $name ($(s.z)) differs from the database ($(all_species[i].z))"),
            )
            return s
        end
    end
    columns = [findfirst(a -> a.name == s.name, all_species) for s in selected]
    return collect(Species, selected), columns
end

# PHREEQC definition numbers at the nodes, as a named tuple with one vector of numbers per
# entity (-1 where the entity is absent), from the vector of the definitions of each node
function node_conditions(definitions::AbstractVector{<:NamedTuple})
    for d in definitions, key in keys(d)
        key in INITIAL_KEYS ||
            throw(ArgumentError("Unknown initial condition `$key`; the keys are $(join(INITIAL_KEYS, ", "))"))
    end
    conditions = map(key -> Int[get(d, key, -1) for d in definitions], INITIAL_KEYS)
    return NamedTuple{INITIAL_KEYS}(conditions)
end

"""
    react_nodes!(coupling, state, Δt)

Compute the reactions over `Δt` in every node, with the concentrations of the transported
species in `state` (unknowns × nodes), and replace them by the concentrations after the
reactions. Negative concentrations are set to zero before they are passed to PhreeqcRM.
The concentrations are not replaced at the boundary nodes in contact with a reservoir, so
that these nodes maintain the composition of the reservoir. The nodes of an electrode compartment
take the concentrations computed at its first node, so that its composition remains uniform.
"""
function react_nodes!(coupling::Coupling, state::AbstractMatrix, Δt::Real)
    (; chemistry, columns, nodes, compartments) = coupling
    n = length(columns)
    c = species_concentrations(chemistry)
    c[:, columns] .= max.(transpose(state[1:n, :]), 0.0)
    set_species_concentrations!(chemistry, c)
    react!(chemistry, Δt)
    c = species_concentrations(chemistry)
    state[1:n, nodes] .= transpose(c[nodes, columns])
    for shared in compartments
        state[1:n, shared] .= state[1:n, first(shared)]
    end
    return state
end

# Selected output of all cells; empty without a SELECTED_OUTPUT block in the input
function _selected_output(chemistry::Chemistry)
    LibPhreeqcRM.RM_GetSelectedOutputCount(chemistry.id) == 0 && return Dict{String,Vector{Float64}}()
    return selected_output(chemistry)
end
