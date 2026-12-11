# Coupling of transport and geochemical reactions by the sequential non-iterative (SNIA) approach:
# over each coupling step, the transport equations are integrated first, and the reactions
# are then computed in every node with the transported concentrations.

"""
`Coupling` is a structure that contains the information needed for the coupling of transport 
and geochemical reactions, i.e., a chemistry object, the columns of the transported
species in PhreeqcRM, the list of nodes where reactions are computed, and the 
PhreeqcRM selected output.
"""
struct Coupling
    chemistry::Chemistry
    columns::Vector{Int}
    nodes::Vector{Int}
    selected::Vector{Dict{String,Vector{Float64}}}
end

"""
    transported_species(chemistry, species) -> (Vector{Species}, columns)

Return the transported species and the indices of their columns in the matrix of species
concentrations returned by [`species_concentrations`](@ref). The argument `species` takes
one of the following forms:
- `nothing`: all aqueous species of the system except H2O are transported;
- a vector of species names: the charge numbers and diffusion coefficients are taken from
  the database;
- a vector of [`Species`](@ref): the diffusion coefficients given by the user replace the
  values of the database. The charge number of each species must be equal to the charge
  number in the database; otherwise, an error is raised.

An error is also raised if a species is not an aqueous species of the PHREEQC system.
"""
function transported_species(chemistry::Chemistry, species)
    all_species = aqueous_species(chemistry)
    selected = if species === nothing
        filter(s -> s.name != "H2O", all_species)
    else
        map(species) do s
            name = s isa Species ? s.name : String(s)
            i = findfirst(a -> a.name == name, all_species)
            i === nothing && throw(ArgumentError("\"$name\" is not an aqueous species of the PHREEQC system"))
            s isa Species || return all_species[i]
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
that these nodes retain the composition of the reservoir.
"""
function react_nodes!(coupling::Coupling, state::AbstractMatrix, Δt::Real)
    (; chemistry, columns, nodes) = coupling
    n = length(columns)
    c = species_concentrations(chemistry)
    c[:, columns] .= max.(transpose(state[1:n, :]), 0.0)
    set_species_concentrations!(chemistry, c)
    react!(chemistry, Δt)
    c = species_concentrations(chemistry)
    state[1:n, nodes] .= transpose(c[nodes, columns])
    return state
end

# Selected output of all cells; empty without a SELECTED_OUTPUT block in the input
function _selected_output(chemistry::Chemistry)
    LibPhreeqcRM.RM_GetSelectedOutputCount(chemistry.id) == 0 && return Dict{String,Vector{Float64}}()
    return selected_output(chemistry)
end
