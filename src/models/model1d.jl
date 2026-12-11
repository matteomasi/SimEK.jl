# One-dimensional model: columns and laboratory cells.

@doc raw"""
    Model1D(grid; species, initial, medium=PorousMedium(), boundaries=(;),
            potential=Electroneutrality(), temperature=298.15, reference=nothing,
            database=nothing, input=nothing, threads=1)

Create an instance of a one-dimensional model, e.g., a laboratory column or cell. 
The model is defined on the computational grid `grid`, which is generated from [`Geometry1D`](@ref) 
using [`mesh`](@ref) function. The column can be divided into multiple domains, each with 
distinct porous-medium properties, for example, to represent alternating layers of sand and clay.

# Arguments
- `species`: vector of [`Species`](@ref).
- `initial`: initial pore-water concentrations (mol m⁻³), uniform within each domain. They
  are given either as a dictionary that maps species names to concentrations, which applies
  to all domains, or as a named tuple of such dictionaries with one entry per domain name,
  for example `(sand=…, clay=…)`. A node on an interface between two domains takes the
  composition of the domain defined last (see [`add_domain!`](@ref)).
- `medium`: properties of the porous medium, given either as a [`PorousMedium`](@ref),
  which applies to all domains, or as a named tuple with one [`PorousMedium`](@ref) per
  domain name. The default medium is a free solution, with a porosity and a tortuosity
  factor of 1.
- `boundaries`: boundary conditions, given as a named tuple with one entry per boundary
  name, `left` and `right`, for example `(left=Reservoir(…), right=Outflow())`. Each
  condition is a [`Reservoir`](@ref), a [`Compartment`](@ref), an [`Inflow`](@ref), an
  [`Outflow`](@ref) or a [`NoFlux`](@ref) boundary, and a boundary that is not listed is a
  [`NoFlux`](@ref) boundary. Electrode compartments require the cross-sectional area of
  the column, which is given as `Geometry1D(; area)`.
- `potential`: formulation of the potential equation: [`Electroneutrality`](@ref)
  (default), [`Poisson`](@ref) or [`Laplace`](@ref).
- `temperature`: temperature (K).
- `reference`: coordinate ``x`` (m) of the reference node of the potential (see the section
  Electric potential).

# Electric potential
When the operation is performed under voltage control, the electric potential is prescribed 
at both boundaries. With the [`Electroneutrality`](@ref) formulation, current control is also possible 
by prescribing the current density at one boundary while fixing the potential at the other.
In the absence of an applied current, either because the prescribed current density is zero 
or because both boundaries are electrically insulating 
([`Inflow`](@ref), [`Outflow`](@ref) and [`NoFlux`](@ref)), the current density is zero throughout 
the column. Under these conditions, the [`Laplace`](@ref) formulation yields a uniform electric potential.

If the potential is not prescribed at any boundary, a reference potential of zero is therefore 
assigned to a single node, called the reference node. By default, the reference node is the node of the
first [`Outflow`](@ref) boundary or, in the absence of an outflow boundary, the node of the
left boundary. Alternatively, the reference node can be assigned with the keyword `reference`
to the node nearest to the specified coordinate. Since a change of the reference node
shifts the potential by a constant, it does not affect the concentrations.

# Water flow
The water flux ``q`` (m s⁻¹, volume of water per unit cross-sectional area of the medium
and per unit time) is the sum of the Darcy flux (pressure-driven flow),
``q_D = -K_h \partial h/\partial x``, and of the electroosmotic flux,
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
flux, is constant; the second, the electroosmotic flux, is the mean of
``-k_{eo} \partial\phi/\partial x`` over the column (Masi et al., 2017, Eq. 8). In a column
that consists of layers ``j`` of length ``\ell_j`` (m) with different properties, the
integration over each layer gives

```math
q = \frac{h_\mathrm{left} - h_\mathrm{right}
  + \sum_j \left( k_{eo,j} / K_{h,j} \right) \Delta\phi_j}{\sum_j \ell_j / K_{h,j}},
```

where ``\Delta\phi_j`` is the potential difference between the two ends of layer ``j``.
This expression requires a positive hydraulic conductivity in all layers, and it reduces to
the previous one in a uniform medium.

The water flux is instead prescribed at an [`Inflow`](@ref) boundary with a given
`water_flux`, and it is zero at a [`NoFlux`](@ref) boundary. The water flux in the column
is then equal to the prescribed flux. Water that enters through an inflow boundary leaves
the column through the other boundary, at which the head must be given. The combination of
a prescribed water flux with electroosmosis is not implemented.

Water enters the domain through one boundary and leaves through the other. 
The downstream compartment continuously overflows, while the upstream compartment 
is replenished with deionised water, keeping both volumes constant. 
At an [`Outflow`](@ref) boundary, the solutes leave the column with the water.

# Mechanical dispersion
Mechanical dispersion is described by the dispersion model of the medium (keyword
`dispersion` of [`PorousMedium`](@ref); see [Mechanical dispersion](@ref dispersion)). In
one dimension, only the longitudinal coefficient ``D_D^L`` is used.

The initial and boundary compositions are required to be electroneutral. The model is run
with [`run!`](@ref), and the results are obtained with [`concentration`](@ref),
[`electric_potential`](@ref), [`voltage`](@ref), [`current_density`](@ref),
[`water_flow`](@ref), [`darcy_flow`](@ref) and [`electroosmotic_flow`](@ref) at the times
in [`output_times`](@ref).

# Geochemical reactions
The coupling with PhreeqcRM is enabled by passing the two arguments `database`, the path of
the PHREEQC database file, and `input`, the PHREEQC input given as the path of a file or as
text. Both arguments are required; without them, the model simulates transport only. When
the coupling is enabled, the geochemical reactions are computed by PhreeqcRM in every node
(see [`Chemistry`](@ref)), and the other arguments are interpreted as follows:
- `initial` contains the numbers of the PHREEQC definitions, for example
  `(solution=1, kinetics=1)`, as for [`Chemistry`](@ref). The definitions are given either
  for all domains, with one number for all nodes or one per node, or as a named tuple with
  one entry per domain name, for example `(sand=(solution=1,), clay=(solution=1, exchange=1))`.
  The amounts of reactants are per litre of pore water.
- The reservoirs and compartments are given by PHREEQC definitions, for example
  `Reservoir(; solution=2, potential=0.0)`. Because no composition is prescribed at an
  [`Outflow`](@ref) or a [`NoFlux`](@ref) boundary, its node is treated as a node of the
  column, and its initial composition is given by the definitions of its domain.
  [`Inflow`](@ref) boundaries are not implemented in models with geochemical reactions.
- `species` is optional: by default, all aqueous species except H2O are transported, with
  the diffusion coefficients of the database. A vector of names or of [`Species`](@ref)
  selects the transported species (and their diffusion coefficients); the other species
  are immobile.
- `threads` is the number of threads of PhreeqcRM.

# Example
A column of 10 cm with a layer of clay between ``x`` = 4 cm and 6 cm, initially filled with
a NaCl solution of 1 mol m⁻³, between two reservoirs at 1 V and 0 V:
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
```
"""
mutable struct Model1D
    grid::Grid{Geometry1D}
    x::Vector{Float64}
    species::Vector{Species}
    media::Vector{PorousMedium}
    temperature::Float64
    potential::PotentialModel
    boundaries::Vector{BoundaryCondition}
    problem::TransportProblem
    chemistry::Union{Coupling,Nothing}
    state::Matrix{Float64}
    time::Float64
    times::Vector{Float64}
    results::Vector{Matrix{Float64}}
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
    database::Union{AbstractString,Nothing}=nothing,
    input::Union{AbstractString,Nothing}=nothing,
    threads::Integer=1,
)
    0 < temperature < Inf || throw(ArgumentError("The temperature must be finite and positive, got $temperature K"))
    x = coordinates(grid)
    nnodes = length(x)
    bnodes = [1, nnodes]                    # nodes of the boundaries, in the order of boundary_names
    regions = Vector{Int}(grid.grid[CellRegions])
    media = _domain_values(medium, grid, "medium")
    all(m -> m isa PorousMedium, media) ||
        throw(ArgumentError("`medium` must be a PorousMedium or a named tuple of PorousMedium, one per domain"))
    conditions = _boundary_conditions(boundaries, grid)
    _check_electric_conditions(potential, conditions)
    ref = _reference_node(conditions, reference, x)
    q_darcy, eo_weights = _water_flow(media, regions, diff(x), conditions)
    domains = _node_domains(grid)

    # Concentrations at the nodes (species × nodes); the nodes of reservoirs and compartments
    # have the compositions of the boundaries
    if database === nothing && input === nothing
        species isa AbstractVector{Species} || throw(ArgumentError("`species` must be a vector of Species"))
        any(_phreeqc_boundary, conditions) &&
            throw(ArgumentError("Boundaries given by PHREEQC definitions require a PHREEQC `database` and `input`"))
        compositions = _initial_compositions(initial, grid)
        c = reduce(hcat, [concentration_vector(species, compositions[domains[k]]) for k in 1:nnodes])
        for (b, k) in zip(conditions, bnodes)
            b isa Union{Reservoir,Compartment} && (c[:, k] = concentration_vector(species, b.concentrations))
        end
        coupling = nothing
    else
        coupling, species, c = _chemistry(species, initial, conditions, domains, grid, database, input, threads)
        conditions = [_resolved(b, species, c[:, k]) for (b, k) in zip(conditions, bnodes)]
    end
    names = [s.name for s in species]
    allunique(names) || throw(ArgumentError("Species names must be unique"))
    inflow = [
        b isa Inflow ? concentration_vector(species, b.concentrations) : zeros(length(species)) for b in conditions
    ]
    _check_electroneutrality(species, c, inflow, conditions, domains, grid)

    # Characteristic scales: largest concentration of each species (with a floor for species
    # absent from all compositions) and R T / F for the potential
    cmax = vec(maximum(reduce(hcat, inflow; init=c); dims=2))
    floor_c = 1.0e-9 * max(maximum(cmax), 1.0)
    scales = vcat(max.(cmax, floor_c), GAS_CONSTANT * temperature / FARADAY)

    # Boundary values: concentrations of the reservoirs, compartments and inflows, and the
    # potential or the applied current density
    bvalues = zeros(length(species) + 1, length(conditions))
    for (j, b) in enumerate(conditions)
        b isa Union{Reservoir,Compartment} && (bvalues[1:(end - 1), j] = c[:, bnodes[j]])
        b isa Inflow && (bvalues[1:(end - 1), j] = inflow[j])
        bvalues[end, j] = fixed_potential(b) ? b.potential : applied_current_density(b)
    end
    depth, flushing, production, electrode_current = _compartments(species, conditions, grid.geometry.area)
    problem = TransportProblem(
        grid.grid,
        species,
        media,
        potential,
        conditions,
        bvalues,
        scales;
        temperature,
        depth,
        flushing,
        production,
        electrode_current,
        darcy_flux=q_darcy,
        eo_weights,
        reference=ref,
    )

    # Initial state. The potential is computed from the potential equation, starting from an
    # estimate based on the mean initial conductivity (see `_initial_potential`).
    c_mean = vec(sum(c; dims=2)) ./ nnodes
    φ0 = _initial_potential(x, conditions, problem.data, c_mean, temperature)
    state = solve_potential(problem, vcat(c, transpose(φ0)))

    return Model1D(
        grid,
        x,
        collect(species),
        media,
        Float64(temperature),
        potential,
        conditions,
        problem,
        coupling,
        state,
        0.0,
        [0.0],
        [copy(state)],
    )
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

function _check_electroneutrality(species, c, inflow, conditions, domains, grid)
    bnodes = [1, size(c, 2)]
    for k in axes(c, 2)
        imbalance = charge_imbalance(species, c[:, k])
        imbalance <= 1.0e-8 && continue
        j = findfirst(==(k), bnodes)
        label = if j !== nothing && conditions[j] isa Union{Reservoir,Compartment}
            "composition of the boundary $(repr(grid.boundaries[j]))"
        else
            "initial composition of the domain $(repr(grid.domains[domains[k]]))"
        end
        throw(ArgumentError("The $label is not electroneutral (relative charge imbalance $imbalance)"))
    end
    for (j, b) in enumerate(conditions)
        b isa Inflow || continue
        imbalance = charge_imbalance(species, inflow[j])
        imbalance <= 1.0e-8 || throw(
            ArgumentError(
                "The composition of the inflow at the boundary $(repr(grid.boundaries[j])) is not electroneutral " *
                "(relative charge imbalance $imbalance)",
            ),
        )
    end
    return nothing
end

# PhreeqcRM cells at the nodes, transported species, and their concentrations at the nodes
function _chemistry(species, initial, conditions, domains, grid, database, input, threads)
    database !== nothing && input !== nothing ||
        throw(ArgumentError("Geochemical reactions require both a PHREEQC `database` and an `input`"))
    initial isa NamedTuple ||
        throw(ArgumentError("With geochemical reactions, `initial` contains the numbers of PHREEQC definitions"))
    nnodes = length(domains)
    per_domain = !isempty(initial) && all(v -> v isa NamedTuple, values(initial))
    definitions = NamedTuple[]
    if per_domain
        d = _domain_values(initial, grid, "initial")
        append!(definitions, [d[domains[k]] for k in 1:nnodes])
    else
        append!(definitions, [_node_definitions(initial, k, nnodes) for k in 1:nnodes])
    end
    bnodes = [1, nnodes]
    for (b, k) in zip(conditions, bnodes)
        boundary = phreeqc_definitions(b)
        boundary === nothing || (definitions[k] = boundary)
    end
    chemistry = Chemistry(nnodes; database, input, initial=node_conditions(definitions), threads)
    transported, columns = transported_species(chemistry, species)
    c = Matrix(transpose(species_concentrations(chemistry)[:, columns]))
    # Nodes whose concentrations change by the reactions: all nodes except those of the
    # reservoirs
    nodes = setdiff(1:nnodes, [k for (b, k) in zip(conditions, bnodes) if b isa Reservoir])
    coupling = Coupling(chemistry, columns, nodes, [_selected_output(chemistry)])
    return coupling, transported, c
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

_phreeqc_boundary(b::Reservoir) = b.solution !== nothing
_phreeqc_boundary(b::Compartment) = b.initial !== nothing
_phreeqc_boundary(::Union{Inflow,Outflow,NoFlux}) = false

# Boundary condition with the initial concentrations computed by PhreeqcRM
function _resolved(b::Reservoir, species, c)
    concentrations = Dict(s.name => ci for (s, ci) in zip(species, c))
    return Reservoir(concentrations, b.solution, b.potential, b.current_density, b.head)
end

function _resolved(b::Compartment, species, c)
    concentrations = Dict(s.name => ci for (s, ci) in zip(species, c))
    return Compartment(concentrations, b.initial, b.volume, b.flow, b.potential, b.current_density, b.head)
end

_resolved(b::Union{Inflow,Outflow,NoFlux}, species, c) = b

# Water flow in the column: the constant Darcy flux q_D (m s⁻¹) in the +x direction, and the
# weights wₑ of the cells in the electroosmotic flux, q_eo = Σₑ wₑ (φₑ − φₑ₊₁), where φₑ and
# φₑ₊₁ are the potentials at the ends of cell e. In each cell, q = −K_h ∂h/∂x − k_eo ∂φ/∂x
# with a uniform q; the integration over the column gives
#     q = [h_left − h_right + Σₑ (k_eo,ₑ / K_h,ₑ)(φₑ − φₑ₊₁)] / Σₑ (hₑ / K_h,ₑ)
# if K_h > 0 in all cells, and q = k_eo (φ_left − φ_right) / L in a uniform medium with
# K_h = 0 and equal heads.
function _water_flow(media, regions, h, conditions)
    K = [media[r].hydraulic_conductivity for r in regions]
    k_eo = [media[r].electroosmotic_permeability for r in regions]
    water = water_condition.(conditions)
    prescribed = findall(w -> first(w) === :flux, water)
    electroosmosis = any(!iszero, k_eo)
    if !isempty(prescribed)
        electroosmosis && throw(
            ArgumentError(
                "A prescribed water flux (an Inflow with `water_flux`, or a NoFlux boundary) combined with " *
                "electroosmosis is not implemented",
            ),
        )
        inflow = [last(water[j]) for j in prescribed]
        if length(prescribed) == 2
            all(iszero, inflow) || throw(
                ArgumentError(
                    "The water fluxes prescribed at both ends of the column are not consistent: the water that " *
                    "enters the column at one end must leave it at the other end, whose head must be given",
                ),
            )
            q_D = 0.0
        else
            q_D = prescribed[1] == 1 ? inflow[1] : -inflow[1]
        end
        q_D == 0 ||
            all(>(0), K) ||
            throw(
                ArgumentError(
                    "A water flux through the column requires a positive `hydraulic_conductivity` in all domains"
                ),
            )
        weights = zeros(length(h))
    else
        Δh = last(water[1]) - last(water[2])
        if all(>(0), K)
            R = sum(h ./ K)
            q_D = Δh / R
            weights = (k_eo ./ K) ./ R
        elseif allequal(K) && allequal(k_eo)
            Δh == 0 ||
                throw(ArgumentError("Different heads at the boundaries require a positive `hydraulic_conductivity`"))
            q_D = 0.0
            weights = k_eo ./ sum(h)
        else
            Δh == 0 && !electroosmosis || throw(
                ArgumentError(
                    "Water flow through domains with different properties requires a positive " *
                    "`hydraulic_conductivity` in all domains",
                ),
            )
            q_D = 0.0
            weights = zeros(length(h))
        end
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
    return q_D, weights
end

# Compartment volume and flushing rate per cross-sectional area, and production by water
# electrolysis (species × boundary). Under current control, the current density i applied at
# one boundary is positive where it flows into the column (anode); the current is the same at
# the other boundary (cathode). Under voltage control, the production follows from the
# computed current (`electrode_current`), and both H+ and OH- are required. Without applied
# current, there is no electrolysis.
function _compartments(species, conditions, area)
    nb = length(conditions)
    depth, flushing, production = zeros(nb), zeros(nb), zeros(length(species), nb)
    electrode_current = falses(nb)
    any(b -> b isa Compartment, conditions) || return depth, flushing, production, electrode_current
    area === nothing && throw(
        ArgumentError("Electrode compartments require the cross-sectional area of the column, `Geometry1D(; area)`")
    )
    function index(product)
        j = findfirst(s -> s.name == product, species)
        j === nothing && throw(ArgumentError("Water electrolysis in a compartment requires the species $product"))
        return j
    end
    voltage_control = all(fixed_potential, conditions)
    applied = findfirst(b -> !fixed_potential(b) && !iszero(applied_current_density(b)), conditions)
    for (k, b) in enumerate(conditions)
        b isa Compartment || continue
        depth[k], flushing[k] = b.volume / area, b.flow / area
        if voltage_control
            index("H+"), index("OH-")
            electrode_current[k] = true
        elseif applied !== nothing
            i = applied_current_density(conditions[applied])
            anode = i >= 0 ? applied : 3 - applied
            production[index(k == anode ? "H+" : "OH-"), k] = abs(i) / FARADAY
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
        b isa Union{Reservoir,Compartment} && !fixed_potential(b) || continue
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

function Base.show(io::IO, ::MIME"text/plain", m::Model1D)
    x = m.x
    print(
        io,
        "Model1D: ",
        length(x),
        ", x = ",
        x[1],
        " to ",
        x[end],
        " m, h_min = ",
        round(minimum(diff(x)); sigdigits=3),
        " m",
    )
    print(io, "\n  Species: ", join((s.name for s in m.species), ", "))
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
    d.q_darcy == 0 || print(io, "\n  Darcy flow: q_D = ", d.q_darcy, " m/s")
    any(!iszero, d.eo_weights) &&
        print(io, "\n  Electroosmosis: q_eo = ", electroosmotic_flux(d, m.state), " m/s at t = ", m.time, " s")
    m.chemistry === nothing ||
        print(io, "\n  Reactions: PhreeqcRM, ", length(m.chemistry.chemistry.components), " components")
    d.reference == 0 || print(io, "\n  reference potential: φ = 0 at x = ", x[d.reference], " m")
    print(
        io, "\n  Potential: ", nameof(typeof(m.potential)), "; λ_D,max / h_min = ", round(debye_ratio(m); sigdigits=3)
    )
    return nothing
end

"""
    run!(model, times; coupling_step=nothing, solver=:Rodas5P, reltol=1e-4, abstol=1e-6,
         progress=true) -> model

Run the model from its current time to the largest of `times` (s), storing the
solution at each point of `times` vector. Repeated calls continue from the last state.

The time step is adapted automatically. `reltol` is the relative error tolerance of the
time integration of the concentrations, and `abstol` the absolute tolerance relative to the
largest concentration of each species.

`progress=true` shows the simulated percentage and the elapsed time during the run. The
display is updated every 0.5 s by default; the interval is changed with, e.g.,
`SimEK.PROGRESS_INTERVAL[] = 5.0`.

`solver` selects the time integration method (both from OrdinaryDiffEq.jl, with error
control):
- `:Rodas5P` (default): Rosenbrock method of order 5. Accurate and fast for sharp fronts
  that move by electromigration; one Jacobian factorisation per step.
- `:FBDF`: backward differentiation formulas of variable order (1 to 5). Fewer Jacobian
  evaluations per step; suited to long simulations with slowly varying solutions.

The two methods differ in the accuracy of the mass balance of the species. Rodas5P solves a
fixed number of linear systems at each step, without Newton iteration, so that the mass
balance of each species is satisfied to within round-off error. FBDF solves a nonlinear
system at each step by Newton iteration, which terminates when the residual falls below a
prescribed tolerance; the mass balances are therefore satisfied only to within this
tolerance, with relative errors typically of the order of `reltol` (see
[Time integration](@ref time-integration)).

Solvers can be mixed for different parts of the simulation by calling `run!` multiple
times with different `solver` arguments, e.g., see the example below.

In a model with geochemical reactions, the `coupling_step` (s) is required. Each
interval between output times is divided into equal coupling steps, over which transport
and reactions are computed in sequence (see
[Coupling with geochemical reactions](@ref coupling)). Since the splitting error increases
with the coupling step, its value is verified by comparison with a simulation using a
shorter step.

# Example
```julia
run!(model, [3600.0, 86400.0])                  # Rodas5P, output after 1 h and 1 d
run!(model, [7 * 86400.0]; solver=:FBDF)        # continue for 7 d with FBDF
```
"""
function run!(
    model::Model1D,
    times;
    coupling_step::Union{Real,Nothing}=nothing,
    solver::Symbol=:Rodas5P,
    reltol::Real=1.0e-4,
    abstol::Real=1.0e-6,
    progress::Bool=true,
)
    t = sort(unique(collect(Float64, times)))
    t[1] > model.time || throw(ArgumentError("Output times must be later than the current time $(model.time) s"))
    if model.chemistry === nothing
        coupling_step === nothing || throw(ArgumentError("`coupling_step` requires geochemical reactions"))
        states = solve_transport(model.problem, model.state, vcat(model.time, t); solver, reltol, abstol, progress)
        for (k, tk) in enumerate(t)
            push!(model.times, tk)
            push!(model.results, copy(states[k + 1]))
        end
    else
        coupling_step === nothing && throw(ArgumentError("Geochemical reactions require a `coupling_step`"))
        coupling_step > 0 || throw(ArgumentError("The coupling step must be positive"))
        _run_coupled!(model, t, coupling_step; solver, reltol, abstol, progress)
    end
    model.state = copy(model.results[end])
    model.time = model.times[end]
    return model
end

function _run_coupled!(model::Model1D, times, coupling_step; solver, reltol, abstol, progress)
    report = Progress(model.time, times[end])
    state = copy(model.state)
    t0 = model.time
    for tk in times
        nsteps = ceil(Int, (tk - t0) / coupling_step * (1 - 1.0e-12))
        steps = range(t0, tk; length=nsteps + 1)
        for i in 1:nsteps
            state = solve_transport(model.problem, state, steps[i:(i + 1)]; solver, reltol, abstol)[end]
            react_nodes!(model.chemistry, state, steps[i + 1] - steps[i])
            progress && show_progress!(report, steps[i + 1])
        end
        # The potential is computed for the concentrations after the reactions
        push!(model.times, tk)
        push!(model.results, solve_potential(model.problem, state, tk))
        push!(model.chemistry.selected, _selected_output(model.chemistry.chemistry))
        t0 = tk
    end
    progress && show_progress!(report, times[end]; final=true)
    return nothing
end

"Node coordinates (m) of the model."
coordinates(model::Model1D) = model.x

"Times (s) at which results are stored, starting with the initial state at t = 0."
output_times(model::Model1D) = model.times

function _time_index(model::Model1D, t::Real)
    k = findfirst(s -> isapprox(s, t; rtol=1.0e-12, atol=1.0e-9), model.times)
    k === nothing && throw(ArgumentError("No results at t = $t s; the output times are $(model.times)"))
    return k
end

"""
    concentration(model, name, t) -> Vector{Float64}

Pore-water concentration (mol m⁻³) of species `name` at the nodes, at output time `t` (s).
"""
function concentration(model::Model1D, name::AbstractString, t::Real)
    i = findfirst(s -> s.name == name, model.species)
    i === nothing && throw(ArgumentError("Unknown species \"$name\""))
    return model.results[_time_index(model, t)][i, :]
end

"""
    amount(model, name, t) -> Float64

Amount of species `name` (mol per m² of cross-sectional area) dissolved in the pore water of
the column and in the electrode compartments, at output time `t` (s).
"""
function amount(model::Model1D, name::AbstractString, t::Real)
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
    electric_potential(model, t) -> Vector{Float64}

Electric potential (V) at the nodes, at output time `t` (s).
"""
electric_potential(model::Model1D, t::Real) = model.results[_time_index(model, t)][end, :]

"""
    selected_output(model, t) -> Dict{String, Vector{Float64}}

Columns of the PHREEQC selected output at the nodes, indexed by their headings (e.g.
`"pH"`), at output time `t` (s). Only for models with geochemical reactions.
"""
function selected_output(model::Model1D, t::Real)
    model.chemistry === nothing && throw(ArgumentError("The model has no geochemical reactions"))
    return model.chemistry.selected[_time_index(model, t)]
end

@doc raw"""
    voltage(model, t) -> Float64

Return the voltage difference ``\phi_\mathrm{left} - \phi_\mathrm{right}`` (V) between the
left and the right boundary of the column at output time `t` (s).
"""
function voltage(model::Model1D, t::Real)
    φ = electric_potential(model, t)
    return φ[1] - φ[end]
end

@doc raw"""
    current_density(model, t) -> Vector{Float64}

Electric current density ``i = F \sum_i z_i J_i`` (A m⁻², per unit cross-sectional area of
the medium) in the ``+x`` direction, at output time `t` (s). The values refer to the midpoints
between neighbouring nodes, `(x[1:end-1] .+ x[2:end]) ./ 2`, and are computed from the
discrete fluxes of the transport equations.

With the [`Electroneutrality`](@ref) formulation, the current density is uniform. With the
[`Poisson`](@ref) formulation, the displacement current is not included; it is negligible
where the Debye length is not resolved by the grid.
"""
function current_density(model::Model1D, t::Real)
    u = model.results[_time_index(model, t)]
    d = model.problem.data
    iφ = d.nspecies + 1
    q = water_flux(d, u)
    i = zeros(length(model.x) - 1)
    for k in eachindex(i)
        h = model.x[k + 1] - model.x[k]
        r = d.cell_region[k]
        Δψ = d.f_RT * (u[iφ, k + 1] - u[iφ, k])
        for s in 1:(d.nspecies)
            i[k] += d.z[s] * species_edge_flux(d, s, r, u[s, k], u[s, k + 1], Δψ, q * h, q) / h
        end
    end
    return FARADAY .* i
end

@doc raw"""
    species_flux(model, name, t) -> NamedTuple

Flux of species `name` (mol m⁻² s⁻¹, per unit cross-sectional area of the porous medium) in the
``+x`` direction at output time `t` (s), and the individual flux components. The values refer to the
midpoints between neighbouring nodes, as for [`current_density`](@ref). The named tuple
contains the following vectors:

- `total`: the total flux ``J`` of the transport equations;
- `darcy`: the advective flux by Darcy flow, ``q_D \bar{c}``;
- `electroosmosis`: the advective flux by electroosmosis, ``q_{eo} \bar{c}``;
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
function species_flux(model::Model1D, name::AbstractString, t::Real)
    s = findfirst(sp -> sp.name == name, model.species)
    s === nothing && throw(ArgumentError("Unknown species \"$name\""))
    u = model.results[_time_index(model, t)]
    d = model.problem.data
    iφ = d.nspecies + 1
    q_eo = electroosmotic_flux(d, u)
    q = d.q_darcy + q_eo
    n = length(model.x) - 1
    total, darcy, electroosmosis, electromigration, dispersion = (zeros(n) for _ in 1:5)
    for k in 1:n
        h = model.x[k + 1] - model.x[k]
        r = d.cell_region[k]
        c = (u[s, k] + u[s, k + 1]) / 2
        Δφ = u[iφ, k + 1] - u[iφ, k]
        total[k] = species_edge_flux(d, s, r, u[s, k], u[s, k + 1], d.f_RT * Δφ, q * h, q) / h
        darcy[k] = d.q_darcy * c
        electroosmosis[k] = q_eo * c
        electromigration[k] = -d.Deff[s, r] * d.z[s] * d.f_RT * c * Δφ / h
        dispersion[k] = -d.dispersivity[r] * abs(q) * (u[s, k + 1] - u[s, k]) / h
    end
    diffusion = total .- darcy .- electroosmosis .- electromigration .- dispersion
    return (; total, darcy, electroosmosis, electromigration, dispersion, diffusion)
end

@doc raw"""
    water_flow(model, t) -> Float64

Water flux ``q`` (m s⁻¹, volume of water per unit cross-sectional area of the medium
and time) in the ``+x`` direction at output time `t` (s): the sum of the Darcy flux
([`darcy_flow`](@ref)) and of the electroosmotic flux ([`electroosmotic_flow`](@ref)); see
the section Water flow of [`Model1D`](@ref). The mean pore-water velocity in a domain with 
porosity ``n`` is ``q / n``.
"""
water_flow(model::Model1D, t::Real) = water_flux(model.problem.data, model.results[_time_index(model, t)])

@doc raw"""
    darcy_flow(model, t) -> Float64

Darcy flux (pressure-driven flow) ``q_D`` (m s⁻¹) in the ``+x`` direction at output time
`t` (s). The Darcy flux is constant in time: it is computed from the heads at the
boundaries, or it is equal to the water flux prescribed at a boundary (see the section
Water flow of [`Model1D`](@ref)).
"""
function darcy_flow(model::Model1D, t::Real)
    _time_index(model, t)
    return model.problem.data.q_darcy
end

@doc raw"""
    electroosmotic_flow(model, t) -> Float64

Electroosmotic flux ``q_{eo}`` (m s⁻¹) in the ``+x`` direction at output time `t` (s). In a
uniform medium, it is ``k_{eo} (\phi_\mathrm{left} - \phi_\mathrm{right}) / L``; see the
section Water flow of [`Model1D`](@ref) for a column of several layers.
"""
function electroosmotic_flow(model::Model1D, t::Real)
    return electroosmotic_flux(model.problem.data, model.results[_time_index(model, t)])
end
