# One-dimensional model

abstract type AbstractModel end

@doc raw"""
    Model1D(grid; species, initial, medium=PorousMedium(), boundaries=(;),
            potential=Electroneutrality(), temperature=298.15, reference=nothing,
            reactions=nothing)

Create an instance of a one-dimensional model, e.g., a laboratory column or cell. 
The model is defined on the computational grid `grid`, which is generated from [`Geometry1D`](@ref) 
using [`mesh`](@ref) function. The column can be divided into multiple domains, each with 
distinct porous-medium properties, for example, to represent alternating layers of sand and clay.

# Arguments
- `species`: vector of [`Species`](@ref).
- `initial`: initial pore-water concentrations (mol m⁻³) (see the section Initial
  conditions).
- `medium`: properties of the porous medium, given either as a [`PorousMedium`](@ref),
  which applies to all domains, or as a named tuple with one [`PorousMedium`](@ref) per
  domain name. The default is porosity = 1 and tortuosity = 1.
- `boundaries`: boundary conditions, given as a named tuple with one entry per boundary
  name, `left` and `right`, for example `(left=Reservoir(…), right=Outflow())` (see the
  section Boundary conditions).
- `potential`: formulation of the potential equation: [`Electroneutrality`](@ref)
  (default), [`Poisson`](@ref) or [`Laplace`](@ref).
- `temperature`: temperature (K).
- `reference`: coordinate ``x`` (m) of the reference potential  (V = 0).
- `reactions`: `nothing` (default), a vector of built-in
  reactions, e.g., `[WaterDissociation()]`, or the coupling with PhreeqcRM,
  [`PhreeqcRM`](@ref) (see the section Reactions).

# Initial conditions
The initial pore-water concentrations (mol m⁻³) are uniform within each domain. They are
given with the keyword `initial` in one of two forms:
- a dictionary that maps the species names to their concentrations, which applies to all
  domains, for example `Dict("Na+" => 1.0, "Cl-" => 1.0)`;
- a named tuple with one such dictionary per domain name, for example
  `(sand=Dict("Na+" => 1.0, "Cl-" => 1.0), clay=Dict("Na+" => 10.0, "Cl-" => 10.0))`.

If domains overlap, the composition of the domain defined last takes priority, also at the
nodes on their interfaces (see [`add_domain!`](@ref)). The initial composition of each domain 
is required to be electroneutral. When the model is coupled with PhreeqcRM,
`initial` is associated with the corresponding SOLUTION of the PHREEQC input by its number, for
example `(solution=1,)` for SOLUTION 1 (see the section Reactions).

# Boundary conditions
The condition at each boundary can be set to one of the following types:
- [`Reservoir`](@ref): reservoir of constant composition;
- [`Compartment`](@ref): well-mixed electrode compartment in which water electrolysis occurs;
- [`Electrode`](@ref): a solid electrode in direct contact with the porous medium;
- [`Inflow`](@ref): inlet of water of prescribed composition;
- [`Outflow`](@ref): outlet through which the solutes leave the column by advection;
- [`NoFlux`](@ref): impermeable and electrically insulating boundary.

A boundary for which no condition is specified in `boundaries` is treated as a
[`NoFlux`](@ref) boundary. The compositions prescribed at the boundaries are required to be
electroneutral.

# Electric potential
The electric conditions at the boundaries can be defined among three modes of operation:
- voltage control: the potential is specified at both boundaries;
- current control: the current density is specified at one boundary and the potential at
  the other (only with the [`Electroneutrality`](@ref) formulation);
- no applied current: the specified current density is zero, or both boundaries are
  electrically insulating ([`Inflow`](@ref), [`Outflow`](@ref) and [`NoFlux`](@ref)). The
  current density is then zero throughout the column, and the [`Laplace`](@ref)
  formulation yields a uniform potential.

If the potential is not specified at any boundary, it is set to zero at a single node, the
reference node:
- by default, the node of the first [`Outflow`](@ref) boundary or, without an outflow
  boundary, the node of the left boundary;
- with the keyword `reference`, the node nearest to the given coordinate.

# Water flow
The water flux ``q`` (m s⁻¹, volume of water per unit cross-sectional area of the medium
and per unit time) is the sum of the Darcy flux (pressure-driven flow),
``q_D = -K_h \partial h/\partial x``, and of the electroosmotic flow,
``q_{eo} = -k_{eo} \partial\phi/\partial x``, where ``h`` (m) is the piezometric head. The
conservation of the water volume requires the water flux to be uniform along the column.
In a uniform medium, the integration of this expression over the column, of length
``L`` (m), therefore yields

```math
q = \frac{K_h}{L} \left( h_\mathrm{left} - h_\mathrm{right} \right)
  + \frac{k_{eo}}{L} \left( \phi_\mathrm{left} - \phi_\mathrm{right} \right),
```

where ``h_\mathrm{left}`` and ``h_\mathrm{right}`` are the heads at the boundaries, and
``\phi_\mathrm{left}`` and ``\phi_\mathrm{right}`` the potentials. The first term, the Darcy
flux, is constant; the second, the electroosmotic flow, is the mean of
``-k_{eo} \partial\phi/\partial x`` over the column (Masi et al., 2017). In a column
that consists of layers ``j`` of length ``\ell_j`` (m) with different properties, the
integration over each layer gives

```math
q = \frac{h_\mathrm{left} - h_\mathrm{right}
  + \sum_j \left( k_{eo,j} / K_{h,j} \right) \Delta\phi_j}{\sum_j \ell_j / K_{h,j}},
```

where ``\Delta\phi_j`` is the potential difference across layer ``j``. This expression,
which requires a positive hydraulic conductivity in all layers, reduces to the previous one
for a uniform medium.

Alternatively, the water flux in the column is determined by the flux specified at a
boundary with one of the following conditions:
- [`Inflow`](@ref) with `water_flux`: the head must be given at the other boundary;
- [`Electrode`](@ref) or [`NoFlux`](@ref): the water flux is zero.

If the water flux is zero, the pressure gradient induced by electroosmosis balances the
electroosmotic flow. A non-zero `water_flux` combined with electroosmosis is not implemented yet.

The steady water flow is computed by [`solve_flow!`](@ref) before the transport; if it has not
been solved, it is computed at the start of [`run!`](@ref). The Darcy flux and the corresponding
head do not depend on time; they are returned by [`darcy_flow`](@ref) and [`darcy_head`](@ref)
without a time argument. The head that includes the pressure induced by electroosmosis is
returned by [`head`](@ref).

# Mechanical dispersion
Mechanical dispersion is computed using a dispersion model (keyword
`dispersion` of [`PorousMedium`](@ref); see [Mechanical dispersion](@ref dispersion)). In
one dimension, only the longitudinal coefficient ``D_D^L`` is used.

# Reactions
Reactions are configured with the keyword `reactions`, which takes one of
the following values:
- `nothing` (default): the species do not react, and the model simulates transport only;
- a vector of built-in reactions, at present [`WaterDissociation`](@ref);
- [`PhreeqcRM`](@ref): the geochemical reactions are computed by PhreeqcRM.

When the model is coupled with PhreeqcRM, the other arguments are interpreted as follows:
- `initial` contains the numbers of the PHREEQC definitions, for example
  `(solution=1, kinetics=1)`. The definitions are given either for all domains, with one
  number for all nodes or one per node, or as a named tuple with one entry per domain name,
  for example `(sand=(solution=1,), clay=(solution=1, exchange=1))`. The amounts of
  reactants are per litre of pore water.
- The compositions at the boundaries are given by PHREEQC definitions, for example
  `Reservoir(; solution=2, potential=0.0)` or `Inflow(; solution=2, water_flux=1.0e-6)`.
  Since the concentrations are not prescribed at the node of an [`Electrode`](@ref), an
  [`Inflow`](@ref), an [`Outflow`](@ref) or a [`NoFlux`](@ref) boundary, this node is treated as
  a node of the column, and its initial composition is given by the definitions of its domain.
- `species` is optional: by default, all aqueous species except H2O are transported, with
  the diffusion coefficients of the database and 10⁻⁹ m² s⁻¹ for the species without a
  coefficient. These species are returned by [`transported_species`](@ref), which allows
  them to be inspected and modified. A vector of names or of [`Species`](@ref) selects the
  transported species (and their diffusion coefficients); the other aqueous species remain
  in the PhreeqcRM cells and are not transported.

# Result evaluation
The model is run with [`run!`](@ref). The results are then evaluated at the times in
[`output_times`](@ref) with [`concentration`](@ref), [`electric_potential`](@ref),
[`voltage`](@ref), [`current_density`](@ref), [`water_flow`](@ref) and
[`electroosmotic_flow`](@ref). Alternatively, the steady state is computed directly with
[`steady_state!`](@ref), and it is evaluated with the same functions without a time
argument.

# Example
The set-up consists of a column of 10 cm and two reservoirs at its ends. The column contains
a layer of clay between ``x`` = 4 cm and 6 cm and is initially filled with a NaCl solution of
1 mol m⁻³; the reservoirs contain NaCl solutions of 10 and 1 mol m⁻³ and are held at 1 V and
0 V. The model is run for one day, with output after 1 h and 1 d, and the concentration of Na⁺, the potential
and the current density are then evaluated after 1 d:
```julia
species = [Species("Na+", 1, 1.33e-9), Species("Cl-", -1, 2.03e-9)]
nacl(c) = Dict("Na+" => c, "Cl-" => c)
geometry = Geometry1D()
add_domain!(geometry, :sand, Interval1D(0.0, 0.1))
add_domain!(geometry, :clay, Interval1D(0.04, 0.06))
grid = mesh(geometry; h_min=1.0e-4, h_max=1.0e-3)
model = Model1D(grid; species, initial=nacl(1.0),
    medium=(sand=PorousMedium(; porosity=0.35, tortuosity=0.6),
            clay=PorousMedium(; porosity=0.50, tortuosity=0.2)),
    boundaries=(left=Reservoir(nacl(10.0); potential=1.0),
                right=Reservoir(nacl(1.0); potential=0.0)))
run!(model, [3600.0, 86400.0])                  # output after 1 h and 1 d
c = concentration(model, "Na+", 86400.0)        # mol m⁻³ at the nodes
φ = electric_potential(model, 86400.0)          # V at the nodes
i = current_density(model, 86400.0)             # current density (A m⁻²)
```
"""
mutable struct Model1D <: AbstractModel
    grid::Grid{Geometry1D}
    x::Vector{Float64}
    species::Vector{Species}
    media::Vector{PorousMedium}
    temperature::Float64
    potential::PotentialModel
    boundaries::Vector{BoundaryCondition}
    reactions::Union{Nothing,Vector{BuiltInReaction},PhreeqcRM}
    problem::TransportProblem
    chemistry::Union{Coupling,Nothing}
    state::Matrix{Float64}
    time::Float64
    times::Vector{Float64}
    results::Vector{Matrix{Float64}}
    head::Union{Vector{Float64},Nothing}    # piezometric head at the nodes (m); nothing until the flow is solved
    steady::Union{Matrix{Float64},Nothing}  # steady state (unknowns × nodes); nothing until it is computed
end

function Model1D(
    grid::Grid{Geometry1D};
    species=nothing,
    initial::Union{AbstractDict,NamedTuple},
    medium::Union{PorousMedium,NamedTuple}=PorousMedium(),
    boundaries::NamedTuple=(;),
    potential::PotentialModel=Electroneutrality(),
    temperature::Real=298.15,
    reference::Union{Real,Nothing}=nothing,
    reactions=nothing,
)
    0 < temperature < Inf || throw(ArgumentError("The temperature must be finite and positive, got $temperature K"))
    reactions = _reactions(reactions)
    x = coordinates(grid)
    nnodes = length(x)
    regions = Vector{Int}(grid.grid[CellRegions])
    media = _domain_values(medium, grid, "medium")
    all(m -> m isa PorousMedium, media) ||
        throw(ArgumentError("`medium` must be a PorousMedium or a named tuple of PorousMedium, one per domain"))
    conditions = _boundary_conditions(boundaries, grid)
    _check_electric_conditions(potential, conditions)
    ref = _reference_node(conditions, reference, x)
    _check_water_flow(media, regions, conditions)

    coupling, species, c, conditions = _composition(reactions, species, initial, conditions, grid)
    inflow = [concentration_vector(species, supplied_concentrations(b)) for b in conditions]
    scales = _scales(c, inflow, temperature)

    area = grid.geometry.area
    any(b -> b isa Compartment, conditions) &&
        area === nothing &&
        throw(
            ArgumentError("Electrode compartments require the cross-sectional area of the column, `Geometry1D(; area)`")
        )
    depth, flushing, production, electrode_current = _compartments(species, conditions, fill(area, 2))
    problem = TransportProblem(
        grid.grid,
        species,
        media,
        potential,
        conditions,
        _boundary_values(species, conditions, inflow),
        scales;
        temperature,
        depth,
        flushing,
        production,
        electrode_current,
        reference=ref,
        ionic_product=_ionic_product(reactions, species, c),
    )

    # Initial state. The potential is computed from the potential equation, starting from an
    # estimate based on the mean initial conductivity (see `_initial_potential`).
    c_mean = vec(sum(c; dims=2)) ./ nnodes
    φ0 = _initial_potential(x, conditions, problem.data, c_mean, temperature)
    state = solve_potential(problem, vcat(c, transpose(φ0)))

    model = Model1D(
        grid,
        x,
        [copy(s) for s in species],   # later changes of the user's species do not affect the model
        media,
        Float64(temperature),
        potential,
        conditions,
        reactions,
        problem,
        coupling,
        state,
        0.0,
        [0.0],
        [copy(state)],
        nothing,
        nothing,
    )
    # Without hydraulic conductivity and electroosmotic permeability, water cannot flow, and
    # the flow is set without a flow step
    _water_can_flow(media) || solve_flow!(model)
    return model
end

_water_can_flow(media) = any(m -> m.hydraulic_conductivity > 0 || !iszero(m.electroosmotic_permeability), media)

# Characteristic scales of the unknowns: the largest concentration of each species at the
# nodes (`c`, species × nodes) and in the inflows (with a floor for species absent from all
# compositions), and R T / F for the potential
function _scales(c, inflow, temperature)
    cmax = vec(maximum(reduce(hcat, inflow; init=c); dims=2))
    floor_c = 1.0e-9 * max(maximum(cmax), 1.0)
    return vcat(max.(cmax, floor_c), GAS_CONSTANT * temperature / FARADAY)
end

# Create the matrix of the boundary values, with one column per boundary.
# Each column contains the concentrations of the species, followed by the potential or the applied
# current density. The concentrations are those of the reservoir or, at the other boundaries, those
# of the entering water (`inflow`).
function _boundary_values(species, conditions, inflow)
    bvalues = zeros(length(species) + 1, length(conditions))
    for (j, b) in enumerate(conditions)
        bvalues[1:(end - 1), j] = b isa Reservoir ? concentration_vector(species, b.concentrations) : inflow[j]
        bvalues[end, j] = fixed_potential(b) ? b.potential : applied_current_density(b)
    end
    return bvalues
end

# Value of a property in each domain of the grid, in the order of domain_names(grid): one
# value for all domains, or a named tuple with one value per domain name
_domain_values(value, grid::Grid, keyword) = fill(value, length(grid.domains))

function _domain_values(values::NamedTuple, grid::Grid, keyword)
    names = grid.domains
    unknown = [k for k in keys(values) if k ∉ names]
    isempty(unknown) || throw(
        ArgumentError(
            "`$keyword` contains $(join(repr.(unknown), ", ")), which is not a domain of the grid; " *
            "the domains are $(join(repr.(names), ", "))",
        ),
    )
    absent = [name for name in names if !haskey(values, name)]
    isempty(absent) || throw(ArgumentError("`$keyword` contains no value for the domain $(join(repr.(absent), ", "))"))
    return [values[name] for name in names]
end

# Initial composition of each domain in a model without geochemical reactions
function _initial_compositions(initial, grid::Grid)
    compositions = _domain_values(initial, grid, "initial")
    all(c -> c isa AbstractDict, compositions) || throw(
        ArgumentError(
            "Without geochemical reactions, `initial` must be a dictionary of concentrations, or a named tuple " *
            "of dictionaries with one entry per domain",
        ),
    )
    return compositions
end

# Boundary condition of each boundary of the grid, in the order of boundary_names(grid); a
# boundary that is not listed in `boundaries` is impermeable
function _boundary_conditions(boundaries::NamedTuple, grid::Grid)
    names = grid.boundaries
    unknown = [k for k in keys(boundaries) if k ∉ names]
    isempty(unknown) || throw(
        ArgumentError(
            "`boundaries` contains $(join(repr.(unknown), ", ")), which is not a boundary of the grid; " *
            "the boundaries are $(join(repr.(names), ", "))",
        ),
    )
    for (name, b) in pairs(boundaries)
        b isa BoundaryCondition ||
            throw(ArgumentError("The condition of the boundary $(repr(name)) is not a boundary condition: $(repr(b))"))
    end
    return BoundaryCondition[get(boundaries, name, NoFlux()) for name in names]
end

# Check that the compositions of the nodes, of the inflows and of the supplied solutions are electroneutral
function _check_electroneutrality(species, c, conditions, boundary_nodes, grid)
    domains = _node_domains(grid)
    for k in axes(c, 2)
        imbalance = charge_imbalance(species, c[:, k])
        imbalance <= 1.0e-8 && continue
        j = findfirst(
            j -> conditions[j] isa Union{Reservoir,Compartment} && k in boundary_nodes[j], eachindex(conditions)
        )
        label = if j !== nothing
            "composition of the boundary $(repr(grid.boundaries[j]))"
        else
            "initial composition of the domain $(repr(grid.domains[domains[k]]))"
        end
        throw(ArgumentError("The $label is not electroneutral (relative charge imbalance $imbalance)"))
    end
    for (name, b) in zip(grid.boundaries, conditions)
        b isa Union{Inflow,Compartment} || continue
        imbalance = charge_imbalance(species, concentration_vector(species, supplied_concentrations(b)))
        imbalance <= 1.0e-8 || throw(
            ArgumentError(
                "The composition of the $(b isa Inflow ? "inflow" : "supply") at the boundary $(repr(name)) " *
                "is not electroneutral (relative charge imbalance $imbalance)",
            ),
        )
    end
    return nothing
end

# Compute the initial composition of a model. The nodes of reservoirs and compartments have the
# composition of the boundary, and the other nodes have the composition of their domain.
# Returns:
# - `coupling`: the coupling with PhreeqcRM, or `nothing` in a model without PhreeqcRM
# - `species`: the transported species
# - `c`: the concentrations at the nodes (species × node)
# - `conditions`: the boundary conditions, with the concentrations of the PHREEQC solutions
function _composition(reactions, species, initial, conditions, grid::Grid)
    boundary_nodes = [_boundary_nodes(grid.grid, j) for j in eachindex(conditions)]
    if reactions isa PhreeqcRM
        coupling, species, c, conditions = _chemistry(species, initial, conditions, boundary_nodes, grid, reactions)
    else
        species isa AbstractVector{Species} || throw(ArgumentError("`species` must be a vector of Species"))
        any(_phreeqc_boundary, conditions) &&
            throw(ArgumentError("Boundaries given by PHREEQC definitions require `reactions=PhreeqcRM(…)`"))
        compositions = [
            concentration_vector(species, composition) for composition in _initial_compositions(initial, grid)
        ]
        c = reduce(hcat, compositions[_node_domains(grid)])
        for (b, nodes) in zip(conditions, boundary_nodes)
            b isa Union{Reservoir,Compartment} && (c[:, nodes] .= concentration_vector(species, b.concentrations))
        end
        coupling = nothing
    end
    allunique(s.name for s in species) || throw(ArgumentError("Species names must be unique"))
    _check_electroneutrality(species, c, conditions, boundary_nodes, grid)
    return coupling, species, c, conditions
end

# Initialise PhreeqcRM with one cell per node, and compute the initial composition (see `_composition`)
function _chemistry(species, initial, conditions, boundary_nodes, grid, reactions::PhreeqcRM)
    initial isa NamedTuple ||
        throw(ArgumentError("In a model coupled with PhreeqcRM, `initial` contains the numbers of PHREEQC definitions"))
    domains = _node_domains(grid)
    nnodes = length(domains)
    per_domain = !isempty(initial) && all(v -> v isa NamedTuple, values(initial))
    definitions = NamedTuple[]
    if per_domain
        d = _domain_values(initial, grid, "initial")
        append!(definitions, [d[domains[k]] for k in 1:nnodes])
    else
        append!(definitions, [_node_definitions(initial, k, nnodes) for k in 1:nnodes])
    end
    for (b, nodes) in zip(conditions, boundary_nodes)
        boundary = phreeqc_definitions(b)
        boundary === nothing || foreach(k -> definitions[k] = boundary, nodes)
    end
    (; database, input, threads) = reactions
    chemistry = Chemistry(nnodes; database, input, initial=node_conditions(definitions), threads)
    transported, columns = select_species(chemistry, species)
    c = Matrix(transpose(species_concentrations(chemistry)[:, columns]))
    solutions = _boundary_concentrations(reactions, conditions, transported)
    resolved = map(eachindex(conditions)) do j
        return _resolved(conditions[j], transported, c[:, first(boundary_nodes[j])], get(solutions, j, nothing))
    end
    # The reactions change the concentrations at all nodes except those of the reservoirs
    nodes_of(T) = [nodes for (b, nodes) in zip(conditions, boundary_nodes) if b isa T]
    reacting = setdiff(1:nnodes, nodes_of(Reservoir)...)
    coupling = Coupling(chemistry, columns, reacting, nodes_of(Compartment), [_selected_output(chemistry)])
    return coupling, transported, c, resolved
end

# Compute the concentrations of the transported species in the PHREEQC solutions of the boundaries: the
# solution of a `Reservoir`, the inflowing water (`Inflow`) and the solution supplied to a `Compartment`.
# Returns a dictionary with the index of the boundary as key.
# A separate PhreeqcRM instance is used, with one cell per solution.
function _boundary_concentrations(reactions::PhreeqcRM, conditions, species)
    solutions = boundary_solution.(conditions)
    defined = findall(!isnothing, solutions)
    isempty(defined) && return Dict{Int,Vector{Float64}}()
    (; database, input) = reactions
    chemistry = Chemistry(length(defined); database, input, initial=(solution=Int.(solutions[defined]),))
    try
        c = species_concentrations(chemistry)
        columns = [findfirst(==(s.name), chemistry.species) for s in species]
        return Dict(j => c[i, columns] for (i, j) in enumerate(defined))
    finally
        close(chemistry)
    end
end

# PHREEQC definitions of node k from a named tuple whose values are numbers for all nodes or
# vectors with one number per node
function _node_definitions(initial::NamedTuple, k, nnodes)
    return map(initial) do value
        value isa Integer && return Int(value)
        value isa AbstractVector{<:Integer} && length(value) == nnodes || throw(
            ArgumentError(
                "Each PHREEQC definition in `initial` must be a number or a vector of $nnodes numbers (one per node)",
            ),
        )
        return Int(value[k])
    end
end

_phreeqc_boundary(b::Union{Reservoir,Inflow}) = b.solution !== nothing
_phreeqc_boundary(b::Compartment) = b.initial !== nothing
_phreeqc_boundary(::Union{Electrode,Outflow,NoFlux}) = false

# Replace the PHREEQC solution numbers of a boundary condition by the computed concentrations:
# - `c_node`: concentrations at the nodes of the boundary, used for a compartment
# - `c`: concentrations in the solution of the boundary (`nothing` for deionised water)
_dictionary(species, c) = Dict{String,Float64}(s.name => ci for (s, ci) in zip(species, c))
_dictionary(species, ::Nothing) = Dict{String,Float64}()

function _resolved(b::Reservoir, species, c_node, c)
    return Reservoir(_dictionary(species, c), b.solution, b.potential, b.current_density, b.head)
end

function _resolved(b::Compartment, species, c_node, c)
    composition, supply = _dictionary(species, c_node), _dictionary(species, c)
    (; initial, volume, flow, supply_solution, potential, current_density, head) = b
    return Compartment(composition, initial, volume, flow, supply, supply_solution, potential, current_density, head)
end

function _resolved(b::Inflow, species, c_node, c)
    return Inflow(_dictionary(species, c), b.solution, b.water_flux, b.head)
end

_resolved(b::Union{Electrode,Outflow,NoFlux}, species, c_node, c) = b

# Check that the boundary conditions and the media determine the water flow in the column
# (see `_water_flow`). The direction of the flow at inflow and outflow boundaries is checked
# when the flow is solved.
function _check_water_flow(media, regions, conditions)
    K = [media[r].hydraulic_conductivity for r in regions]
    k_eo = [media[r].electroosmotic_permeability for r in regions]
    water = water_condition.(conditions)
    prescribed = [last(w) for w in water if first(w) === :flux]
    if !isempty(prescribed)
        any(!iszero, prescribed) &&
            any(!iszero, k_eo) &&
            throw(
                ArgumentError(
                    "An Inflow with a non-zero `water_flux` combined with electroosmosis is not implemented yet"
                ),
            )
        length(prescribed) == 2 &&
            any(!iszero, prescribed) &&
            throw(ArgumentError("The specified boundary fluxes do not ensure the conservation of the water volume"))
        any(!iszero, prescribed) &&
            !all(>(0), K) &&
            throw(ArgumentError("`hydraulic_conductivity` > 0 should be set in all domains"))
    elseif !all(>(0), K)
        Δh = last(water[1]) - last(water[2])
        if allequal(K) && allequal(k_eo)
            Δh == 0 || throw(ArgumentError("`hydraulic_conductivity` > 0 should be set in all domains"))
        else
            Δh == 0 && all(iszero, k_eo) || throw(
                ArgumentError(
                    "Flow computation in domains with different properties requires " *
                    "`hydraulic_conductivity` > 0 in all domains",
                ),
            )
        end
    end
    return nothing
end

# Water flow in the column, for conditions checked by `_check_water_flow`: the constant Darcy
# flux q_D (m s⁻¹) in the +x direction, the weights wₑ of the cells in the electroosmotic flow,
# q_eo = Σₑ wₑ (φₑ − φₑ₊₁), where φₑ and φₑ₊₁ are the potentials at the ends of cell e, and
# the head at the nodes. In each cell, q = −K_h ∂h/∂x − k_eo ∂φ/∂x with a uniform q; the
# integration over the column gives
#     q = [h_left − h_right + Σₑ (k_eo,ₑ / K_h,ₑ)(φₑ − φₑ₊₁)] / Σₑ (ℓₑ / K_h,ₑ)
# if K_h > 0 in all cells, where ℓₑ is the length of cell e, and q = k_eo (φ_left − φ_right) / L
# in a uniform medium with K_h = 0 and no hydraulic head gradient. If the water flux is zero at a
# boundary, q = 0: the pressure gradient induced by electroosmosis balances the electroosmotic
# flow, and the weights are zero. The head is that of the
# Darcy flux, with the hydraulic head gradient −q_D / K_h,ₑ in cell e; it is uniform without
# Darcy flux, and zero if no boundary prescribes it.
function _water_flow(media, regions, x, conditions)
    ℓ = diff(x)
    K = [media[r].hydraulic_conductivity for r in regions]
    k_eo = [media[r].electroosmotic_permeability for r in regions]
    water = water_condition.(conditions)
    prescribed = findall(w -> first(w) === :flux, water)
    weights = zeros(length(ℓ))
    if isempty(prescribed)
        Δh = last(water[1]) - last(water[2])
        if all(>(0), K)
            R = sum(ℓ ./ K)
            q_D = Δh / R
            weights .= (k_eo ./ K) ./ R
        else
            # Uniform medium, or domains without electroosmosis, without hydraulic head gradient
            q_D = 0.0
            weights .= k_eo ./ sum(ℓ)
        end
    elseif length(prescribed) == 1
        q_in = last(water[prescribed[1]])
        q_D = prescribed[1] == 1 ? q_in : -q_in
    else
        q_D = 0.0
    end
    for (j, b) in enumerate(conditions)
        inward = j == 1 ? q_D : -q_D
        b isa Outflow &&
            inward > 0 &&
            throw(ArgumentError("The Darcy flux is directed into the column through the outflow boundary"))
        b isa Inflow &&
            inward < 0 &&
            throw(ArgumentError("The Darcy flux is directed out of the column through the inflow boundary"))
    end
    j = findfirst(w -> first(w) === :head, water)
    h_ref = j === nothing ? 0.0 : last(water[j])
    if q_D == 0
        heads = fill(h_ref, length(x))
    else
        drop = vcat(0.0, cumsum(q_D .* ℓ ./ K))     # h(x₁) − h(xₖ)
        heads = j == 1 ? h_ref .- drop : h_ref .+ drop[end] .- drop
    end
    return q_D, weights, heads
end

# Compute the parameters of the electrode compartments, per unit area of their boundaries.
# `areas` contains the area of each boundary (m²).
# Returns, for each boundary:
# - `depth`: volume of the compartment
# - `flushing`: supply rate of the solution
# - `production`: production of H+ or OH- by electrolysis, if the current is known
# - `electrode_current`: true if the production is computed from the current during the simulation
#
# The current is known where it is applied. If there are only two electrodes, it is also known at the
# second one, because the same current flows through both. The current density is positive at the
# anode, where the current flows into the porous medium.
function _compartments(species, conditions, areas)
    nb = length(conditions)
    depth, flushing, production = zeros(nb), zeros(nb), zeros(length(species), nb)
    electrode_current = falses(nb)
    any(b -> b isa Compartment, conditions) || return depth, flushing, production, electrode_current
    function index(product)
        j = findfirst(s -> s.name == product, species)
        j === nothing && throw(ArgumentError("Water electrolysis in a compartment requires the species $product"))
        return j
    end
    # Current density at each boundary, `nothing` where it is computed
    current = Union{Float64,Nothing}[fixed_potential(b) ? nothing : applied_current_density(b) for b in conditions]
    electrodes = findall(i -> i === nothing || !iszero(i), current)
    applied = findfirst(!isnothing, current[electrodes])
    if length(electrodes) == 1
        fill!(current, 0.0)
    elseif length(electrodes) == 2 && applied !== nothing
        j, k = electrodes[applied], electrodes[3 - applied]
        current[k] === nothing && (current[k] = -current[j] * areas[j] / areas[k])
    end
    for (k, b) in enumerate(conditions)
        b isa Compartment || continue
        depth[k], flushing[k] = b.volume / areas[k], b.flow / areas[k]
        i = current[k]
        if i === nothing
            index("H+"), index("OH-")
            electrode_current[k] = true
        elseif !iszero(i)
            production[index(i > 0 ? "H+" : "OH-"), k] = abs(i) / FARADAY
        end
    end
    return depth, flushing, production, electrode_current
end

# A non-zero current density requires the Electroneutrality formulation and a fixed
# potential at another boundary; a current density of zero is also allowed with the Laplace
# formulation. The boundaries without current (Inflow, Outflow, NoFlux) are allowed with all
# formulations.
function _check_electric_conditions(potential::PotentialModel, conditions)
    for b in conditions
        b isa Union{Reservoir,Compartment,Electrode} && !fixed_potential(b) || continue
        if iszero(b.current_density)
            potential isa Poisson && throw(
                ArgumentError(
                    "A current density of zero requires the Electroneutrality or the Laplace formulation, not Poisson",
                ),
            )
        else
            potential isa Electroneutrality || throw(
                ArgumentError(
                    "An applied current density requires the Electroneutrality formulation, not " *
                    "$(nameof(typeof(potential)))",
                ),
            )
            any(fixed_potential, conditions) ||
                throw(ArgumentError("An applied current density requires a fixed potential at another boundary"))
        end
    end
    return nothing
end

# Node at which φ = 0 is imposed if no boundary fixes the potential (0 otherwise): the node
# nearest to `reference`, or by default the node of the first outflow boundary or, if there
# is none, the node of the first boundary
function _reference_node(conditions, reference, x)
    if any(fixed_potential, conditions)
        reference === nothing ||
            throw(ArgumentError("The keyword `reference` applies only if the potential is not fixed at any boundary"))
        return 0
    end
    bnodes = [1, length(x)]
    reference === nothing && return bnodes[something(findfirst(b -> b isa Outflow, conditions), 1)]
    x[1] <= reference <= x[end] || throw(
        ArgumentError("The reference point x = $reference lies outside the column, from x = $(x[1]) to $(x[end])")
    )
    return argmin(abs.(x .- reference))
end

# Initial estimate of the potential, which is then corrected by the solution of the potential
# equation. Between the boundaries, the potential varies in proportion to the electrical
# resistance of the cells, computed with the mean initial composition.
function _initial_potential(x, conditions, d::NPPData, c_mean, temperature)
    left, right = conditions
    σ = [conductivity(c_mean, d.z, d.Deff[:, r]; T=temperature) for r in d.cell_region]
    resistance = vcat(0.0, cumsum(diff(x) ./ σ))        # from the left end of the column
    if fixed_potential(left) && fixed_potential(right)
        fraction = all(>(0), σ) ? resistance ./ resistance[end] : (x .- x[1]) ./ (x[end] - x[1])
        return left.potential .+ (right.potential - left.potential) .* fraction
    elseif fixed_potential(left) || fixed_potential(right)
        fixed, applied = fixed_potential(left) ? (left, right) : (right, left)
        i = applied_current_density(applied)
        iszero(i) && return fill(fixed.potential, length(x))
        all(>(0), σ) || throw(ArgumentError("An applied current density requires a conducting initial solution"))
        # A current density applied at the left boundary flows in the +x direction, and one
        # applied at the right boundary in the −x direction
        return if fixed === right
            right.potential .+ i .* (resistance[end] .- resistance)
        else
            left.potential .+ i .* resistance
        end
    end
    # No boundary fixes the potential, and no current is applied
    return zeros(length(x))
end

@doc raw"""
    debye_ratio(model) -> Float64

Return the ratio of the largest Debye length ``\lambda_D`` of the initial and boundary
compositions to the smallest grid spacing ``h_\mathrm{min}``. Significant deviations from
electroneutrality are restricted to layers whose thickness is of the order of
``\lambda_D``. A ratio much smaller than 1 therefore indicates that these layers are thin
compared with the grid spacing, and the solution of the Poisson equation is electroneutral
outside thin boundary layers. In this case, the [`Electroneutrality`](@ref) formulation
gives the same potential with a better-conditioned system of equations.
"""
function debye_ratio(model::Model1D)
    z = [s.z for s in model.species]
    n = length(model.species)
    c = model.results[1][1:n, :]
    regions = model.problem.data.cell_region
    λ = 0.0
    for (e, r) in enumerate(regions), k in (e, e + 1)
        any(>(0), abs.(z) .* c[:, k]) || continue
        εr = model.media[r].relative_permittivity
        λ = max(λ, debye_length(c[:, k], z; εr, T=model.temperature))
    end
    return λ / minimum(diff(model.x))
end

# Number of unknowns of the transport equations, for the messages of the simulations
function _unknowns(model::AbstractModel)
    nunknowns, nnodes = size(model.state)
    return "$(nunknowns * nnodes) unknowns ($nnodes nodes, $(nunknowns - 1) species, electric potential)"
end

# Print the reactions in the summary of a model
function _show_reactions(io::IO, m::AbstractModel)
    if m.chemistry !== nothing
        (; species, components) = m.chemistry.chemistry
        print(io, "\n  Reactions: PhreeqcRM, ", count(!=("H2O"), species), " species")
        print(io, " (", length(components), " components)")
    end
    water = _water_dissociation(m.reactions)
    water === nothing || print(io, "\n  Reactions: water dissociation, pKw = ", _format(water.pKw))
    return nothing
end

function Base.show(io::IO, ::MIME"text/plain", m::Model1D)
    x = m.x
    print(
        io,
        "Model1D: ",
        length(x),
        " nodes, x = ",
        x[1],
        " to ",
        x[end],
        " m, h_min = ",
        round(minimum(diff(x)); sigdigits=3),
        " m",
    )
    print(io, "\n  Species: ", join((s.name for s in m.species), ", "))
    print(io, "\n  Unknowns: ", length(m.state), " (", size(m.state, 1), " per node)")
    print(io, "\n  Temperature: ", m.temperature, " K")
    print(io, "\n  Domains:")
    width = maximum(length ∘ repr, m.grid.domains)
    for (name, medium) in zip(m.grid.domains, m.media)
        print(io, "\n    ", rpad(repr(name), width), "  ", _summary(medium))
    end
    print(io, "\n  Boundaries:")
    for (name, b) in zip(m.grid.boundaries, m.boundaries)
        print(io, "\n    ", rpad(repr(name), 6), "  ", _summary(b))
    end
    d = m.problem.data
    if m.head === nothing
        print(io, "\n  Darcy flow: not solved (run solve_flow!)")
    else
        d.q_darcy[] == 0 || print(io, "\n  Darcy flow: q_D = ", _format(d.q_darcy[]), " m/s")
        any(!iszero, d.eo_weights) && print(
            io,
            "\n  Electroosmosis: q_eo = ",
            _format(electroosmotic_flux(d, m.state)),
            " m/s at t = ",
            m.time,
            " s",
        )
    end
    _show_reactions(io, m)
    d.reference == 0 || print(io, "\n  reference potential: φ = 0 at x = ", x[d.reference], " m")
    print(
        io, "\n  Potential: ", nameof(typeof(m.potential)), "; λ_D,max / h_min = ", round(debye_ratio(m); sigdigits=3)
    )
    m.steady === nothing || print(io, "\n  Steady state: computed (results without a time argument)")
    return nothing
end

@doc raw"""
    solve_flow!(model) -> model

Solve the steady water flow in the model, and store the piezometric head and the Darcy
flux, which are returned by [`darcy_head`](@ref) and [`darcy_flow`](@ref). The flow depends only on
the boundary conditions and on the properties of the porous medium; it can therefore be
computed and inspected before the transport. If the flow has not been solved,
[`run!`](@ref) solves it before the transport. If no hydraulic conductivity or
electroosmotic permeability is specified for any domain (both are zero by default
in [`PorousMedium`](@ref)), the water flux is zero, and the flow need not be solved.

In one dimension, the conservation of the water volume requires a uniform water flux, which
is computed as described in the section Water flow of [`Model1D`](@ref). The Darcy flux is
constant in time, whereas the electroosmotic flow changes with the potential and is
updated during the transport. An error is raised if the Darcy flux is directed into the
column through an [`Outflow`](@ref) boundary, or out of the column through an
[`Inflow`](@ref) boundary.

Because the water flux contributes to species transport through advection and mechanical dispersion, 
it also affects the electric potential. Therefore, if water flow is solved before the first transport 
simulation, the initial electric potential is recomputed using the resulting water flux.

When water flow is included in the model, a message reporting the 
flow-solver runtime is displayed upon completion (see [`set_logging`](@ref)).

"""
function solve_flow!(model::Model1D)
    # The flow is solved by `_solve_flow!`; `with_messages` handles the simulation messages and log file
    return with_messages(() -> _solve_flow!(model))
end

function _solve_flow!(model::Model1D)
    start = time()
    d = model.problem.data
    q_D, weights, heads = _water_flow(model.media, d.cell_region, model.x, model.boundaries)
    d.q_darcy[] = q_D
    d.eo_weights .= weights
    model.head = heads
    if model.time == 0 && _water_flows(model)
        model.state = solve_potential(model.problem, model.state)
        model.results[1] = copy(model.state)
    end
    _water_flows(model) && @info @sprintf("Darcy flow solved in %.2f s", time() - start)
    return model
end

# Check if the solved model has nonzero Darcy or electro-osmotic flow.
_water_flows(model::Model1D) = model.problem.data.q_darcy[] != 0 || any(!iszero, model.problem.data.eo_weights)

# Solve the flow before transport in `run!` or `steady_state!`, if it has not already been
# solved.
function _solve_flow_first!(model::Model1D)
    model.head === nothing && _solve_flow!(model)
    return nothing
end

# Error if the flow of the model has not been solved
function _check_flow(model::Model1D)
    model.head === nothing &&
        throw(ArgumentError("The water flow has not been solved: use solve_flow!(model) or run!(model, times) first"))
    return nothing
end

"""
    run!(model, times; coupling_step=nothing, solver=:Rodas5P, linear_solver=:direct,
         reltol=1e-4, abstol=1e-6) -> model

Run the model from its current time to the largest of `times` (s), storing the
solution at each point of `times` vector. Repeated calls continue from the last state. If
the water flow has not been solved, it is solved first by [`solve_flow!`](@ref).

The time step is adapted automatically. `reltol` is the relative error tolerance of the
time integration of the concentrations, and `abstol` the absolute tolerance relative to the
largest concentration of each species.

The main steps of the simulation, the simulated percentage and the elapsed time are shown on
the terminal. The messages are selected, and optionally written to a log file, with
[`set_logging`](@ref).

`solver` selects the time integration method (both from OrdinaryDiffEq.jl, with error
control):
- `:Rodas5P` (default): Rosenbrock method of order 5. Accurate and fast for sharp fronts
  that move by electromigration; one Jacobian factorisation per step.
- `:FBDF`: backward differentiation formulas of variable order (1 to 5). Fewer Jacobian
  evaluations per step; suited to long simulations with slowly varying solutions.

The two methods differ in the accuracy of the mass balance of the species. Rodas5P solves a
fixed number of linear systems at each step, without Newton iteration, so that the mass
balance of each species is satisfied to within round-off error. FBDF solves a nonlinear
system at each step by Newton iteration, which terminates when the estimated error is below a
specified tolerance; the mass balances are therefore satisfied only to within this
tolerance, with relative errors typically of the order of `reltol` (see
[Time integration](@ref time-integration)).

`linear_solver` selects the method for the linear systems of the time integration:
- `:direct` (default): LU factorisation (UMFPACK).
- `:iterative`: GMRES method with a preconditioner. It is faster than the factorisation and requires
  less memory in 2D models with fine grids. It is not available with the [`Poisson`](@ref) formulation.

Solvers can be mixed for different parts of the simulation by calling `run!` multiple
times with different `solver` arguments, e.g., see the example below.

In a model coupled with PhreeqcRM, the `coupling_step` (s) is required. Each
interval between output times is divided into equal coupling steps, over which transport
and reactions are computed in sequence (see
[Coupling with geochemical reactions](@ref coupling)). Since the splitting error increases
with the coupling step, its value is verified by comparison with a simulation using a
shorter step. The built-in reactions, e.g., [`WaterDissociation`](@ref), are part of the
transport equations and require no coupling step.

# Example
```julia
run!(model, [3600.0, 86400.0])                  # Rodas5P, output after 1 h and 1 d
run!(model, [7 * 86400.0]; solver=:FBDF)        # continue for 7 d with FBDF
run!(model, [14 * 86400.0]; linear_solver=:iterative)   # Rodas5P with GMRES
```
"""
function run!(
    model::AbstractModel,
    times;
    coupling_step::Union{Real,Nothing}=nothing,
    solver::Symbol=:Rodas5P,
    linear_solver::Symbol=:direct,
    reltol::Real=1.0e-4,
    abstol::Real=1.0e-6,
)
    return with_messages(model) do
        t = sort(unique(collect(Float64, times)))
        t[1] > model.time || throw(ArgumentError("Output times must be later than the current time $(model.time) s"))
        if model.chemistry === nothing
            coupling_step === nothing ||
                throw(ArgumentError("`coupling_step` applies only to models coupled with PhreeqcRM"))
        else
            coupling_step === nothing &&
                throw(ArgumentError("A model coupled with PhreeqcRM requires a `coupling_step`"))
            coupling_step > 0 || throw(ArgumentError("The coupling step must be positive"))
        end
        _solve_flow_first!(model)
        @info "Transport simulation: $(_unknowns(model)), solver: $solver, linear solver: $linear_solver"
        if model.chemistry === nothing
            start = time()
            states, _ = solve_transport(
                model.problem,
                model.state,
                vcat(model.time, t);
                solver,
                linear_solver,
                reltol,
                abstol,
                progress=LOG.progress,
            )
            for (k, tk) in enumerate(t)
                push!(model.times, tk)
                push!(model.results, copy(states[k + 1]))
            end
            @info @sprintf("Transport completed: t = %.4g s, %.1f s elapsed", t[end], time() - start)
        else
            _run_coupled!(model, t, coupling_step; solver, linear_solver, reltol, abstol)
        end
        model.state = copy(model.results[end])
        model.time = model.times[end]
        return model
    end
end

function _run_coupled!(model::AbstractModel, times, coupling_step; solver, linear_solver, reltol, abstol)
    report = Progress(model.time, times[end])
    state = copy(model.state)
    t0 = model.time
    # Run times (s) of the transport and of the reactions
    runtime_transport = runtime_reactions = 0.0
    coupling_steps = 0
    # First time step of each coupling step (see `solve_transport`). FBDF starts with order 1 and
    # requires a small first step, which is chosen by OrdinaryDiffEq.jl.
    first_step = nothing
    ode = ode_function(model.problem, state, t0)      # used in all coupling steps
    for tk in times
        nsteps = ceil(Int, (tk - t0) / coupling_step * (1 - 1.0e-12))
        steps = range(t0, tk; length=nsteps + 1)
        coupling_steps += nsteps
        for i in 1:nsteps
            transport = @elapsed begin
                states, mean_step = solve_transport(
                    model.problem,
                    state,
                    steps[i:(i + 1)];
                    solver,
                    linear_solver,
                    reltol,
                    abstol,
                    first_step,
                    final_potential=false,
                    ode,
                )
                state = last(states)
                solver === :Rodas5P && (first_step = mean_step)
            end
            reactions = @elapsed react_nodes!(model.chemistry, state, steps[i + 1] - steps[i])
            update_ionic_product!(model.problem.data, state)
            runtime_transport += transport
            runtime_reactions += reactions
            @debug @sprintf(
                "Coupling step completed: t = %.6g s, transport %.2f s, reactions %.2f s",
                steps[i + 1],
                transport,
                reactions
            )
            LOG.progress && show_progress!(report, steps[i + 1])
        end
        # The potential is computed for the concentrations after the reactions
        push!(model.times, tk)
        push!(model.results, solve_potential(model.problem, state, tk; ode))
        push!(model.chemistry.selected, _selected_output(model.chemistry.chemistry))
        t0 = tk
    end
    @info @sprintf(
        "Transport completed: t = %.4g s, %d coupling steps, %.1f s elapsed (transport %.1f s, reactions %.1f s)",
        times[end],
        coupling_steps,
        time() - report.start,
        runtime_transport,
        runtime_reactions
    )
    return nothing
end

@doc raw"""
    steady_state!(model) -> model

Compute the steady state of the model by Newton's method and store it in the model. The
result functions return the steady state when called without a time argument, for example
`concentration(model, "Na+")` or `current_density(model)`; the output times and the
transient results are not affected. If the water flow has not been solved, it is first
solved by [`solve_flow!`](@ref).

At steady state, the storage terms vanish. Since the reactions conserve charge, the
potential equation of the [`Electroneutrality`](@ref) formulation is then the sum of the
mass balances weighted by the charge numbers, and the system is singular. This equation is
therefore replaced by local electroneutrality, ``\sum_i z_i c_i = 0``, at all nodes except
those of [`Reservoir`](@ref) boundaries, where the concentrations are prescribed. If no
boundary prescribes the potential, the reference node keeps the reference potential. The
[`Poisson`](@ref) and [`Laplace`](@ref) formulations are used unchanged.

Newton's method starts from the current state of the model, i.e., the initial state or the
state at the last output time of [`run!`](@ref). It is combined with a continuation in which
the diffusion coefficients of the species are changed in steps from their mean value to
their own values (see [Steady state](@ref steady-state)). The progress of the continuation and
the number of Newton iterations are shown on the terminal (see [`set_logging`](@ref)).

The steady state is computed only under the following conditions:
- The model is not coupled with PhreeqcRM and contains no [`Compartment`](@ref) or
  [`Electrode`](@ref); built-in reactions ([`WaterDissociation`](@ref)) are supported.
- At least one boundary is a [`Reservoir`](@ref), or water flows through the column.
  Otherwise, the steady concentrations depend on the amounts of the species and are not
  unique.
- Without water flow, the effective diffusion coefficients of all species are positive.

# Example
```julia
steady_state!(model)
c = concentration(model, "Na+")         # mol m⁻³ at the nodes
i = current_density(model)              # current density (A m⁻²)
```
"""
function steady_state!(model::Model1D)
    return with_messages(model) do
        model.chemistry === nothing ||
            throw(ArgumentError("The steady state of a model coupled with PhreeqcRM is not computed; use run!"))
        any(b -> b isa Union{Compartment,Electrode}, model.boundaries) && throw(
            ArgumentError("The steady state of a model with a Compartment or an Electrode is not computed; use run!"),
        )
        _solve_flow_first!(model)
        d = model.problem.data
        q = water_flux(d, model.state)
        q != 0 ||
            any(b -> b isa Reservoir, model.boundaries) ||
            throw(
                ArgumentError(
                    "The steady state of a closed column (no reservoir and no water flow) is not unique; use run!"
                ),
            )
        q == 0 &&
            any(iszero, d.Deff) &&
            throw(
                ArgumentError(
                    "Without water flow, the steady state requires a positive effective diffusion coefficient of all " *
                    "species in all domains",
                ),
            )
        @info "Steady-state simulation started: $(_unknowns(model))"
        model.steady = solve_steady(model.problem, model.state, _electroneutral_nodes(model); progress=LOG.progress)
        return model
    end
end

# Nodes at which local electroneutrality replaces the potential equation at steady state
# (Electroneutrality formulation): all nodes except those of reservoirs, where the
# concentrations are prescribed, and the reference node
function _electroneutral_nodes(model::Model1D)
    nodes = fill(model.potential isa Electroneutrality, length(model.x))
    for (b, k) in zip(model.boundaries, (1, length(model.x)))
        b isa Reservoir && (nodes[k] = false)
    end
    reference = model.problem.data.reference
    reference > 0 && (nodes[reference] = false)
    return nodes
end

"Node coordinates (m) of the model."
coordinates(model::Model1D) = model.x

"Times (s) at which results are stored, starting with the initial state at t = 0."
output_times(model::AbstractModel) = model.times

function _time_index(model::AbstractModel, t::Real)
    k = findfirst(s -> isapprox(s, t; rtol=1.0e-12, atol=1.0e-9), model.times)
    k === nothing && throw(ArgumentError("No results at t = $t s; the output times are $(model.times)"))
    return k
end

# State (unknowns × nodes) at the output time t, or the steady state if t is nothing
_state(model::AbstractModel, t::Real) = model.results[_time_index(model, t)]

function _state(model::AbstractModel, ::Nothing)
    model.steady === nothing &&
        throw(ArgumentError("The steady state has not been computed: use steady_state!(model) first"))
    return model.steady
end

"""
    concentration(model, name, t; at=nothing) -> Vector{Float64}
    concentration(model, name; at=nothing) -> Vector{Float64}

Pore-water concentration (mol m⁻³) of species `name` at the nodes, at output time `t` (s)
or, without `t`, at steady state ([`steady_state!`](@ref)). With `at`, the concentration
is interpolated linearly at the given points: coordinates ``x`` (m) in one dimension, for
example `at=[0.02, 0.05]`, and points ``(x, y)`` (m) in two dimensions, for example
`at=[(1.0, 0.055), (1.0, 0.06)]`.
"""
function concentration(model::AbstractModel, name::AbstractString, t::Union{Real,Nothing}=nothing; at=nothing)
    i = findfirst(s -> s.name == name, model.species)
    i === nothing && throw(ArgumentError("Unknown species \"$name\""))
    return _at(model, _state(model, t)[i, :], at)
end

# Values at the nodes, or interpolated linearly at the points `at`
_at(model::AbstractModel, values, ::Nothing) = values

function _at(model::Model1D, values, at::AbstractVector{<:Real})
    x = model.x
    return map(at) do p
        x[1] <= p <= x[end] ||
            throw(ArgumentError("The point x = $p lies outside the column, from x = $(x[1]) to $(x[end])"))
        k = clamp(searchsortedlast(x, p), 1, length(x) - 1)
        w = (p - x[k]) / (x[k + 1] - x[k])
        return (1 - w) * values[k] + w * values[k + 1]
    end
end

"""
    amount(model, name, t) -> Float64
    amount(model, name) -> Float64

Amount of species `name` (mol per m² of cross-sectional area) dissolved in the pore water of
the column and in the electrode compartments, at output time `t` (s) or, without `t`, at
steady state ([`steady_state!`](@ref)).
"""
function amount(model::Model1D, name::AbstractString, t::Union{Real,Nothing}=nothing)
    c = concentration(model, name, t)
    x = model.x
    d = model.problem.data
    # Pore water of each cell, with the porosity of its domain (trapezoidal rule, which is
    # the sum over the parts of the Voronoi cells)
    column = sum(d.porosity[d.cell_region[e]] * (x[e + 1] - x[e]) * (c[e] + c[e + 1]) / 2 for e in 1:(length(x) - 1))
    compartments = sum(
        d.boundary[j] == COMPARTMENT_BOUNDARY ? d.depth[j] * c[k] : 0.0 for (j, k) in enumerate((1, length(x)))
    )
    return column + compartments
end

"""
    electric_potential(model, t; at=nothing) -> Vector{Float64}
    electric_potential(model; at=nothing) -> Vector{Float64}

Electric potential (V) at the nodes, at output time `t` (s) or, without `t`, at steady state
([`steady_state!`](@ref)). With `at`, the potential is interpolated linearly at the given
points, as in [`concentration`](@ref).
"""
function electric_potential(model::AbstractModel, t::Union{Real,Nothing}=nothing; at=nothing)
    return _at(model, _state(model, t)[end, :], at)
end

"""
    selected_output(model, t) -> Dict{String, Vector{Float64}}

Columns of the PHREEQC selected output at the nodes, indexed by their headings (e.g.
`"pH"`), at output time `t` (s). Only for models coupled with PhreeqcRM.
"""
function selected_output(model::AbstractModel, t::Real)
    model.chemistry === nothing && throw(ArgumentError("The model is not coupled with PhreeqcRM"))
    return model.chemistry.selected[_time_index(model, t)]
end

@doc raw"""
    voltage(model, t) -> Float64
    voltage(model) -> Float64

Return the voltage difference ``\phi_\mathrm{left} - \phi_\mathrm{right}`` (V) between the
left and the right boundary of the column at output time `t` (s) or, without `t`, at steady
state ([`steady_state!`](@ref)).
"""
function voltage(model::Model1D, t::Union{Real,Nothing}=nothing)
    φ = electric_potential(model, t)
    return φ[1] - φ[end]
end

@doc raw"""
    current_density(model, t) -> Vector{Float64}
    current_density(model) -> Vector{Float64}

Electric current density ``i = F \sum_i z_i J_i`` (A m⁻², per unit cross-sectional area of
the medium) in the ``+x`` direction, at output time `t` (s) or, without `t`, at steady state
([`steady_state!`](@ref)). The values refer to the midpoints between neighbouring nodes,
`(x[1:end-1] .+ x[2:end]) ./ 2`, and are computed from the discrete fluxes of the transport
equations.

With the [`Electroneutrality`](@ref) formulation, the current density is uniform. With the
[`Poisson`](@ref) formulation, the displacement current is not included; it is negligible
where the Debye length is not resolved by the grid.
"""
function current_density(model::Model1D, t::Union{Real,Nothing}=nothing)
    _check_flow(model)
    u = _state(model, t)
    d = model.problem.data
    iφ = d.nspecies + 1
    q = water_flux(d, u)
    i = zeros(length(model.x) - 1)
    for k in eachindex(i)
        h = model.x[k + 1] - model.x[k]
        r = d.cell_region[k]
        Δψ = d.f_RT * (u[iφ, k + 1] - u[iφ, k])
        for s in 1:(d.nspecies)
            i[k] += d.z[s] * species_edge_flux(d, s, r, u[s, k], u[s, k + 1], Δψ, q * h, d.dispersivity[r] * abs(q)) / h
        end
    end
    return FARADAY .* i
end

@doc raw"""
    species_flux(model, name, t) -> NamedTuple
    species_flux(model, name) -> NamedTuple

Flux of species `name` (mol m⁻² s⁻¹, per unit cross-sectional area of the porous medium) in the
``+x`` direction at output time `t` (s) or, without `t`, at steady state
([`steady_state!`](@ref)), and the individual flux components. The values refer to the
midpoints between neighbouring nodes, as for [`current_density`](@ref). The named tuple
contains the following vectors:

- `total`: the total flux ``J`` of the transport equations;
- `darcy`: the advective flux by Darcy flow, ``q_D \bar{c}``;
- `electroosmosis`: the electroosmotic flux, ``q_{eo} \bar{c}``;
- `electromigration`: the electromigration flux,
  ``J_\mathrm{em} = -D^* z (F / R T) \, \bar{c} \, \Delta\phi / h``;
- `dispersion`: the flux by mechanical dispersion,
  ``J_D = -D_D^L \, \Delta c / h``;
- `diffusion`: the diffusive flux,
  ``J - q_D \bar{c} - q_{eo} \bar{c} - J_\mathrm{em} - J_D``,

where ``\bar{c}`` is the mean of the concentrations at the two nodes, ``\Delta c`` and
``\Delta\phi`` the differences of the concentration and of the potential between them, ``h``
their distance, ``D^*`` the effective diffusion coefficient in the domain of the cell
between the two nodes, ``z`` the charge number of the species,
``D_D^L = \alpha_L |q|`` the longitudinal mechanical dispersion coefficient (see
[`Dispersivity`](@ref) and [`CompoundSpecific`](@ref)) and ``q = q_D + q_{eo}`` the water
flux. The diffusive
flux is computed as the residual between the total flux and the other components, ensuring
that their sum exactly matches the flux used in the mass balance.

The total flux is computed using the Scharfetter–Gummel scheme, which combines advection,
electromigration, diffusion and mechanical dispersion into a single flux approximation rather
than treating them separately. Consequently, the diffusive flux reported by `species_flux` is
computed as the residual after subtracting the advective, electromigration and mechanical
dispersion contributions from the total flux. It therefore also accounts for the discretisation errors arising from the separate
approximations of these contributions.
"""
function species_flux(model::Model1D, name::AbstractString, t::Union{Real,Nothing}=nothing)
    s = findfirst(sp -> sp.name == name, model.species)
    s === nothing && throw(ArgumentError("Unknown species \"$name\""))
    _check_flow(model)
    u = _state(model, t)
    d = model.problem.data
    iφ = d.nspecies + 1
    q_eo = electroosmotic_flux(d, u)
    q = d.q_darcy[] + q_eo
    n = length(model.x) - 1
    total, darcy, electroosmosis, electromigration, dispersion = (zeros(n) for _ in 1:5)
    for k in 1:n
        h = model.x[k + 1] - model.x[k]
        r = d.cell_region[k]
        c = (u[s, k] + u[s, k + 1]) / 2
        Δφ = u[iφ, k + 1] - u[iφ, k]
        D_D = d.dispersivity[r] * abs(q)
        total[k] = species_edge_flux(d, s, r, u[s, k], u[s, k + 1], d.f_RT * Δφ, q * h, D_D) / h
        darcy[k] = d.q_darcy[] * c
        electroosmosis[k] = q_eo * c
        electromigration[k] = -d.Deff[s, r] * d.z[s] * d.f_RT * c * Δφ / h
        dispersion[k] = -D_D * (u[s, k + 1] - u[s, k]) / h
    end
    diffusion = total .- darcy .- electroosmosis .- electromigration .- dispersion
    return (; total, darcy, electroosmosis, electromigration, dispersion, diffusion)
end

@doc raw"""
    water_flow(model, t) -> Float64
    water_flow(model) -> Float64

Water flux ``q`` (m s⁻¹, volume of water per unit cross-sectional area of the medium
and time) in the ``+x`` direction at output time `t` (s) or, without `t`, at steady state
([`steady_state!`](@ref)): the sum of the Darcy flux ([`darcy_flow`](@ref)) and of the
electroosmotic flow ([`electroosmotic_flow`](@ref)); see the section Water flow of
[`Model1D`](@ref). The mean pore-water velocity in a domain with porosity ``n`` is ``q / n``.
"""
function water_flow(model::Model1D, t::Union{Real,Nothing}=nothing)
    _check_flow(model)
    return water_flux(model.problem.data, _state(model, t))
end

@doc raw"""
    darcy_flow(model) -> Float64

Return the Darcy flux (pressure-driven flow) ``q_D`` (m s⁻¹) in the ``+x`` direction,
computed by [`solve_flow!`](@ref). The Darcy flux is constant in time: it is computed from
the heads at the boundaries, or it is equal to the water flux specified at a boundary (see
the section Water flow of [`Model1D`](@ref)).
"""
function darcy_flow(model::Model1D)
    _check_flow(model)
    return model.problem.data.q_darcy[]
end

@doc raw"""
    darcy_head(model) -> Vector{Float64}

Return the hydraulic head due to Darcy flow (m) at the nodes, computed by [`solve_flow!`](@ref).
The head varies linearly within each domain, and its gradient determines the Darcy flux,
``q_D = -K_h \partial h/\partial x`` ([`darcy_flow`](@ref)). It is constant in time and does not
include the pressure induced by electroosmosis (see [`head`](@ref)).
If no head is specified at any boundary, as in a closed column, the head is set to zero.
"""
function darcy_head(model::Model1D)
    _check_flow(model)
    return copy(model.head)
end

@doc raw"""
    head(model, t) -> Vector{Float64}
    head(model) -> Vector{Float64}

Return the hydraulic head ``h`` (m) at the nodes, at output time `t` (s) or, without `t`, at steady
state ([`steady_state!`](@ref)).

The head is the sum of the head due to Darcy flow ([`darcy_head`](@ref)) and of the pressure
contribution induced by electroosmotic flow. It therefore depends on the electric potential.
Its gradient is given by
``\partial h/\partial x = -(q + k_{eo} \partial\phi/\partial x) / K_h``,
where ``q`` is the water flux ([`water_flow`](@ref)). With electroosmosis, ``K_h > 0`` is required in
all domains.
"""
function head(model::Model1D, t::Union{Real,Nothing}=nothing)
    _check_flow(model)
    u, d = _state(model, t), model.problem.data
    any(m -> !iszero(m.electroosmotic_permeability), model.media) || return copy(model.head)
    all(m -> m.hydraulic_conductivity > 0, model.media) ||
        throw(ArgumentError("The head induced by electroosmosis requires `hydraulic_conductivity` > 0 in all domains"))
    # The head induced by electroosmosis is zero at the ends where the head is specified, or at the
    # first node if the head is not specified
    q_eo = electroosmotic_flux(d, u)
    h = zeros(length(model.x))
    for e in eachindex(d.cell_region)
        m = model.media[d.cell_region[e]]
        Δx, Δφ = model.x[e + 1] - model.x[e], u[end, e + 1] - u[end, e]
        h[e + 1] = h[e] - (q_eo * Δx + m.electroosmotic_permeability * Δφ) / m.hydraulic_conductivity
    end
    first(water_condition(model.boundaries[end])) === :head && (h .-= h[end])
    return model.head .+ h
end

@doc raw"""
    electroosmotic_flow(model, t) -> Float64
    electroosmotic_flow(model) -> Float64

Electroosmotic flow ``q_{eo}`` (m s⁻¹) in the ``+x`` direction at output time `t` (s) or,
without `t`, at steady state ([`steady_state!`](@ref)). In a uniform medium, it is
``k_{eo} (\phi_\mathrm{left} - \phi_\mathrm{right}) / L``; see the section Water flow of
[`Model1D`](@ref) for a column of several layers.
"""
function electroosmotic_flow(model::Model1D, t::Union{Real,Nothing}=nothing)
    _check_flow(model)
    return electroosmotic_flux(model.problem.data, _state(model, t))
end
