# [Reactions](@id reactions-guide)

Reactions are specified by the keyword `reactions` of [`Model1D`](@ref) and [`Model2D`](@ref), 
which accepts one of the following values:

- `nothing` (default): the species do not react, and the model simulates transport only;
- a vector of built-in reactions. Currently, only the built-in dissociation of water
  ([`WaterDissociation`](@ref)) is available, which is solved together with the transport equations;
- [`PhreeqcRM`](@ref): geochemical reactions are computed by PhreeqcRM and
  are coupled with transport as described in
  [Coupling with geochemical reactions](@ref coupling).

The two types of reactions cannot be combined.

## Water dissociation

In a model without PhreeqcRM, the H⁺ and OH⁻ ions produced by electrolysis are transported
as independent species, and their recombination where the acid and alkaline fronts meet is
not described. [`WaterDissociation`](@ref) includes the reaction
``\mathrm{H_2O \rightleftharpoons H^+ + OH^-}``, assuming local equilibrium 
(see [Water dissociation](@ref water-dissociation)). `H+` and `OH-` must be among the transported species, for example: 

```julia
species = [Species("Na+", 1, 1.33e-9), Species("Cl-", -1, 2.03e-9),
           Species("H+", 1, 9.31e-9), Species("OH-", -1, 5.27e-9)]
model = Model1D(grid; species, initial, boundaries, reactions=[WaterDissociation()])
```

The default value of `pKw` is for 25 °C, and is not corrected for the temperature. 
For other temperatures, it must therefore be configured explicitly, e.g., `WaterDissociation(; pKw=14.17)` at
20 °C.

The specified concentrations of H⁺ and OH⁻ are adjusted to equilibrium without changing their difference. 
If neither is specified, their concentrations are equal, and the pH is 7 for the default `pKw`.

## Geochemical reactions with PhreeqcRM

Coupling of the transport model with PhreeqcRM is achieved by passing `reactions=PhreeqcRM(; database, input)` 
to [`Model1D`](@ref) or [`Model2D`](@ref), where `database` is the path of the PHREEQC database file and `input` is
the PHREEQC input. The path to the PhreeqcRM library must be set first (see [Installation](installation.md)).

### PHREEQC input

The PHREEQC input contains the definitions of the solutions and reactants (`SOLUTION`,
`EQUILIBRIUM_PHASES`, `KINETICS`, `EXCHANGE`, `SURFACE`, `GAS_PHASE`,
`SOLID_SOLUTIONS`), together with any additional `PHASES`, `SOLUTION_SPECIES`, `RATES` and
`SELECTED_OUTPUT` blocks. It is given as text or as the path of a file. The keywords are
described in the [PHREEQC manual](https://www.usgs.gov/software/phreeqc-version-3).

The definitions are assigned by the number of the block in the PHREEQC input:

- `initial` is a named tuple containing the numbers of the PHREEQC definitions 
  assigned to the porous medium, for example `(solution=1, equilibrium_phases=1)`. 
  Each value can be a single number, applied to all nodes, or a vector with one number per node. 
  For models with multiple domains, definitions can instead be specified separately for each domain, 
  using a named tuple with one entry per domain name, for example 
  `(sand=(solution=1,), clay=(solution=1, exchange=1))`. A node at an interface between two domains
   takes the definitions assigned to the domain defined last;
- a reservoir is specified by a solution number, as in `Reservoir(; solution=2, potential=0.0)`;
- a compartment is configured with a named tuple of PHREEQC definitions, 
  following the same structure as `initial`, as in 
  `Compartment(; initial=(solution=3, equilibrium_phases=3), volume, current_density)`.
  The solution supplied to the compartment is specified by its number, as in
  `Compartment(; initial=(solution=3,), volume, flow, supply=(solution=4,), current_density)`;
- an inflow is specified by a solution number, as in `Inflow(; solution=2, water_flux=1.0e-6)`. 
  PhreeqcRM computes the concentrations of the transported species in this solution when the model 
  is created; these concentrations remain constant throughout the simulation.

When using [`Outflow`](@ref) and [`NoFlux`](@ref) boundary conditions, there is no need to 
specify the concentrations.

Each PhreeqcRM cell contains 1 L of pore water. The amounts of minerals and other reactants
are therefore given **per litre of pore water**, not per kilogram of water.

### Transported species

By default, all aqueous species in the PHREEQC system, except H₂O, are transported. 
Their charge numbers and diffusion coefficients at 25 °C are taken from the `-dw` 
parameter in the PHREEQC database. Diffusion coefficients can also be specified in 
the input using `-dw` in a `SOLUTION_SPECIES` block. Species without a `-dw` value are 
assigned a default diffusion coefficient of 10⁻⁹ m² s⁻¹, which PHREEQC also uses for these 
species in multicomponent diffusion.

The transported species are returned as a vector of `Species` by `transported_species`. 
This vector can be inspected and modified before being passed to the model through 
the `species` keyword, as illustrated in the PHREEQC examples in this documentation. 
The following example sets the diffusion coefficient of CaOH⁺ to 7 × 10⁻¹⁰ m² s⁻¹:

```julia
reactions = PhreeqcRM(; database="path/to/phreeqc.dat", input)
species = transported_species(reactions)
i = findfirst(s -> s.name == "CaOH+", species)
species[i].D = 7.0e-10
model = Model1D(grid; species, initial=(solution=1,), boundaries, reactions)
```

`species` can also be a vector of names, which selects a subset of the species with the
diffusion coefficients described above.

### Example

Calcite in a column flushed by acid produced at the anode; the catholyte is kept at pH 3 by
the addition of nitric acid through a fictitious phase `Fix_H+`:

```julia
input = """
PHASES
Fix_H+
    H+ = H+
    log_k 0
SOLUTION 1          # pore water
    pH 7 charge
    Na 10
    Cl 10
EQUILIBRIUM_PHASES 1
    Calcite 0 0.1
SOLUTION 2          # electrolyte of the compartments
    pH 7 charge
    Na 1
    N(5) 1
EQUILIBRIUM_PHASES 2
    Fix_H+ -3 HNO3 10
SELECTED_OUTPUT 1
    -reset false
    -pH true
END
"""

geometry = Geometry1D(; area=1.0e-3)
add_domain!(geometry, Interval1D(0.0, 0.02))
grid = mesh(geometry; h=1.0e-3)

model = Model1D(
    grid;
    initial=(solution=1, equilibrium_phases=1),
    medium=PorousMedium(; porosity=0.4, tortuosity=0.5),
    boundaries=(
        left=Compartment(; initial=(solution=2,), volume=1.0e-4, current_density=10.0),
        right=Compartment(; initial=(solution=2, equilibrium_phases=2), volume=1.0e-4, potential=0.0),
    ),
    potential=Electroneutrality(),
    reactions=PhreeqcRM(; database="path/to/phreeqc.dat", input),
)
run!(model, [300.0]; coupling_step=60.0)
pH = selected_output(model, 300.0)["pH"]
```

### Coupling step

When using PhreeqcRM coupling, [`run!`](@ref) requires the `coupling_step` parameter (s). 
Each interval between consecutive output times is subdivided into equal steps of duration 
at most `coupling_step`. The operator-splitting error decreases approximately linearly 
with the coupling step. A suitable value can be determined by repeating the simulation with 
a shorter step and comparing the results, paying particular attention to reaction fronts.

The keyword `threads` of [`PhreeqcRM`](@ref) sets the number of threads of PhreeqcRM.

### Results

In addition to the concentrations of the transported species, the columns of the PHREEQC
`SELECTED_OUTPUT` block (for example pH, saturation indices or the amounts of minerals) are
stored at every output time and returned by [`selected_output`](@ref). Total amounts in the
pore water and the compartments are returned by [`amount`](@ref).

The PhreeqcRM instance can also be used directly through [`Chemistry`](@ref), for example to
test an input before it is used in a transport model.
