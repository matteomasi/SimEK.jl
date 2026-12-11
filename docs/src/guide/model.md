# Model set-up

A model is set up in three steps:

1. The model **geometry** is defined by specifying its domains and boundaries. Each domain is a
   part of the modelled region with distinct porous-medium properties.
2. A computational **grid** is generated from this geometry.
3. The model is created on the grid by defining the transported **species**, their **initial
   concentrations**, the **porous-medium properties**, the **boundary conditions** and the formulation
   used to calculate the **electric potential**.

Domains and boundaries are assigned names during the first step. These names are then used in the 
third step to associate each domain with its porous-medium properties and initial composition, 
and each boundary with its boundary condition.

Currently, only the one-dimensional model [`Model1D`](@ref) is available in SimEK. All
quantities are expressed in SI units, with concentrations given in mol/m³ of pore water.


## Geometry

A one-dimensional model is defined along the `x` axis using `Geometry1D`. 
Domains are added with `add_domain!`, and their extents are specified using `Interval1D`.
The first domain defines the full extent of the column, whose boundaries are automatically 
named `left` and `right`, corresponding to the smaller and larger `x` coordinates, respectively. 
Subsequent domains define layers within the column. Where domains overlap, the last domain defined 
takes precedence. This allows a layer to replace the underlying material within a specified interval.

In the following example, a clay layer replaces the sand in a 10 cm column over the 
interval from `x = 4` cm to `x = 6` cm:

```julia
geometry = Geometry1D()
add_domain!(geometry, :sand, Interval1D(0.0, 0.1))
add_domain!(geometry, :clay, Interval1D(0.04, 0.06))
```

If no name is provided, domains are automatically named `:domain_1`, `:domain_2`, and so on, in the order 
in which they are defined. For a column containing a single porous medium, this default is sufficient:

```julia
add_domain!(geometry, Interval1D(0.0, 0.1))
```
Multiple intervals can be assigned the same name, in which case they are treated as a single domain. 
This is useful, for example, when representing two separate layers made of the same clay.

The column cross-sectional area (m², keyword `area` in [`Geometry1D`](@ref)) is required only when electrode 
compartments are included (see [Boundary conditions](@ref boundary-conditions-guide)).


## Grid

The computational grid is generated from the geometry using [`mesh`](@ref). All domain boundaries
are included as grid nodes, ensuring that each cell belongs entirely to one domain and that 
interfaces between domains are represented exactly. The remaining node positions can be specified 
in one of the following ways:


```julia
grid = mesh(geometry; h=5.0e-4)                                 # uniform, cells of at most 0.5 mm
grid = mesh(geometry; h_min=1.0e-5, h_max=1.0e-3, growth=1.1)   # refined toward the ends of the domains
grid = mesh(geometry; nodes=range(0, 0.1; length=201))          # coordinates of the nodes
```

On a uniform grid (`h`), each interval between consecutive ends of domains is divided into
cells of equal size. On a refined grid (`h_min`, `h_max` and `growth`), the cell size is
``h_\mathrm{min}`` at the boundaries of the column and at the interfaces between domains,
and it increases by the factor `growth` from one cell to the next toward the centre of each
interval, up to ``h_\mathrm{max}``. Sharp concentration and potential gradients typically
develop near the boundaries, particularly at reservoirs and electrode compartments, and near
the interfaces between media with different properties. A grid refined in these regions
therefore provides a higher numerical resolution than a uniform grid at a lower
computational cost.

The geometry and the grid can be checked before the model is created. `display(geometry)`
and `display(grid)` list the domains and the boundaries, and, when the package Plots.jl is
loaded, `plot(geometry)` and `plot(grid)` can be used to visualize them (see
[Geometry and grid](../reference/geometry.md)).

### Names shared with other packages

Some functions exported by SimEK have the same name as functions exported by other
packages; for example, Makie.jl exports a plotting function `mesh`. When both packages are
loaded with `using`, the name `mesh` is ambiguous, and its use without qualification raises
an error. The function of SimEK is then called with its module name, `SimEK.mesh`, or it is
imported explicitly before it is first used:

```julia
using SimEK
using GLMakie
using SimEK: mesh                # from here on, mesh is the function of SimEK
grid = mesh(geometry; h=5.0e-4)
```

The function of the other package remains available with the name of its module.


## Species and composition

The transported species are specified as a vector of [`Species`](@ref), each defined by its
name, charge number and aqueous diffusion coefficient (m² s⁻¹). 

The initial composition is uniform within each domain and can be specified in either of two ways: 
as a single dictionary of species concentrations, applied to all domains, or as a named tuple 
containing a separate dictionary for each domain, identified by its name.

At interfaces between domains, the shared node takes the initial composition of the domain 
defined last. All initial compositions must satisfy **electroneutrality**.


```julia
species = [Species("Na+", 1, 1.33e-9), Species("Cl-", -1, 2.03e-9)]
initial = Dict("Na+" => 10.0, "Cl-" => 10.0)                      # mol/m³, all domains
initial = (sand=Dict("Na+" => 10.0, "Cl-" => 10.0),
           clay=Dict("Na+" => 50.0, "Cl-" => 50.0))               # mol/m³, one per domain
```

For models with geochemical reactions, the species definitions and initial compositions are
instead obtained from the PHREEQC database and input, respectively (see
[Geochemical reactions](@ref reactions-guide)).


## Porous medium

The porous medium properties are defined inside [`PorousMedium`](@ref), which contains the `porosity`,
`tortuosity`, `relative_permittivity`, `electroosmotic_permeability`,
`hydraulic_conductivity` and `dispersion`. It is passed to the model with the keyword
`medium`, either as a single [`PorousMedium`](@ref), which applies to all domains, or as a
named tuple with one [`PorousMedium`](@ref) per domain name. Without the keyword `medium`,
the column is filled with free solution, with a porosity and a tortuosity factor of 1. The
effective diffusion coefficient of each species is given by ``D_i^* = n \tau D_i``. The
`temperature` (K) of the model determines the factor ``F/(R T)`` of the electromigration
term.

```julia
medium = (sand=PorousMedium(; porosity=0.35, tortuosity=0.6, hydraulic_conductivity=1.0e-4),
          clay=PorousMedium(; porosity=0.50, tortuosity=0.2, hydraulic_conductivity=1.0e-9))
```

### Water flow

The water flux ``q`` (m s⁻¹) is the sum of the Darcy flux (pressure-driven flow) and of the
electroosmotic flux (see [Multicomponent transport](@ref transport)). In one dimension,
``q`` is uniform along the column. In a uniform medium, it is given by

```math
q = \frac{K_h}{L} \left( h_\mathrm{left} - h_\mathrm{right} \right)
  + \frac{k_{eo}}{L} \left( \phi_\mathrm{left} - \phi_\mathrm{right} \right),
```

where ``L`` (m) is the length of the column, ``K_h`` (m s⁻¹) the `hydraulic_conductivity`,
``h_\mathrm{left}`` and ``h_\mathrm{right}`` (m) the piezometric heads at the boundaries,
given by the keyword `head` of the boundary conditions (0 by default), ``k_{eo}``
(m² V⁻¹ s⁻¹) the `electroosmotic_permeability`, and ``\phi_\mathrm{left}`` and
``\phi_\mathrm{right}`` (V) the potentials at the boundaries. The Darcy flux is constant;
the electroosmotic flux is directed from the anode to the cathode for ``k_{eo} > 0`` and
follows the voltage (see [Electroosmosis](@ref electroosmosis)). In a column of several
layers, the heads and the potential differences across the layers are combined with the
hydraulic resistance of each layer (see [Water flux in one dimension](@ref water-flux-1d));
the resulting expression requires hydraulic conductivity > 0 in all layers.

A Darcy flux ``q_D`` through a uniform medium can be obtained in two ways. In the first, a
hydraulic head gradient is imposed across the column by the heads prescribed at the
boundaries, such that ``(h_\mathrm{left} - h_\mathrm{right}) / L = q_D / K_h``. In the
following boundary conditions, a hydraulic head gradient of 1 is imposed across a column of
length 0.1 m (head of 0.1 m at the left boundary and 0 at the right boundary), which gives,
with ``K_h = 10^{-6}`` m s⁻¹, a Darcy flux of ``10^{-6}`` m s⁻¹ in the ``+x`` direction:

```julia
electrolyte = Dict("Na+" => 10.0, "Cl-" => 10.0)
boundaries = (left=Reservoir(electrolyte; potential=1.0, head=0.1),
              right=Reservoir(electrolyte; potential=0.0))         # head 0
```

In the second approach, the water flux is prescribed at an [`Inflow`](@ref) boundary, 
as in a column supplied by a pump, while water leaves the column through an `Outflow` boundary:

```julia
boundaries = (left=Inflow(electrolyte; water_flux=1.0e-6), right=Outflow())
```

The use of [`Inflow`](@ref) boundary in combination with electroosmosis is not implemented yet.

The steady-state water flow can be computed in a separate step, before the transport, by
[`solve_flow!`](@ref). The results can be inspected even before the transport is computed, 
with [`head`](@ref) and [`darcy_flow`](@ref):

```julia
solve_flow!(model)
h = head(model)              # head at the nodes (m)
q_D = darcy_flow(model)      # Darcy flux (m s⁻¹)
```

Before starting the transport simulation, if the water flow has not yet been solved, `run!` solves it. 
If neither hydraulic conductivity nor electroosmotic permeability is specified for any domain 
(both default to zero in [`PorousMedium`](@ref)), the water flux is zero and no flow calculation is needed.

The water flux and the electroosmotic flux (which depends on the electric potential) can be retrieved 
at the output times using `water_flow` and `electroosmotic_flow`, respectively.

### Mechanical dispersion

Mechanical dispersion is specified through the `dispersion` keyword of [`PorousMedium`](@ref), 
which accepts either a [`Dispersivity`](@ref) model, parameterised by the longitudinal dispersivity 
``\alpha_L`` (m), or a compound-specific  [`CompoundSpecific`](@ref) model. 
By default, `dispersion = nothing`, and only molecular diffusion is considered.

In one dimension, only the longitudinal mechanical dispersion coefficient is used. 
For the [`Dispersivity`](@ref) model, it is calculated as ``\alpha_L |q|``. This contribution 
is added to the effective diffusion coefficient in the concentration-gradient term only; 
it does not affect ionic mobilities or electrical conductivity (see [Mechanical dispersion]\(@ref dispersion)).
The mechanical dispersion flux can be retrieved using [`species_flux`](@ref), as the `dispersion` component.

When a downstream [`Reservoir`](@ref) is used as the outlet boundary condition, the species concentrations 
are fixed at the outlet. If these differ from the concentrations in the outflowing pore water, a boundary layer 
develops near the reservoir, with a characteristic thickness of the order of ``(D_i^* + \alpha_L |q|)/|q|``. 
Using an [`Outflow`](@ref) boundary avoids this boundary layer.

The same distinction applies at the inlet. An upstream [`Reservoir`](@ref) fixes the concentrations at the inlet, 
allowing solutes to enter the column through diffusion and mechanical dispersion as well as advection. 
At an [`Inflow`](@ref) boundary, instead, solutes enter only with the flow.

The following example shows how to define a porous medium with electroosmotic and Darcy flow, 
as well as mechanical dispersion. Properties not explicitly specified retain their default values.

```julia
soil = PorousMedium(;
    porosity=0.4,
    tortuosity=0.5,
    electroosmotic_permeability=5.0e-9,              # m² V⁻¹ s⁻¹
    hydraulic_conductivity=1.0e-8,                   # m s⁻¹
    dispersion=Dispersivity(; longitudinal=1.0e-3),  # m
)
```


## [Boundary conditions](@id boundary-conditions-guide)

Boundary conditions are assigned to the named geometry boundaries using the `boundaries` keyword, 
which accepts a named tuple with one entry for each boundary. 
In one dimension, the boundary names are `left` and `right`. 
Any boundary not explicitly specified is treated as impermeable (`NoFlux`). 

Five types of boundary conditions are available:

| Boundary condition | Concentrations | Flow | Electric current |
|:-------------------|:---------------|:-----|:-----------------|
| [`Reservoir`](@ref) | fixed composition | `head` | `potential` or `current_density` |
| [`Compartment`](@ref) | well-mixed volume with electrolysis | `head` | `potential` or `current_density` |
| [`Inflow`](@ref) | composition of the inflowing water | `water_flux` or `head` | none |
| [`Outflow`](@ref) | advective outflow | `head` | none |
| [`NoFlux`](@ref) | no flux | no flux | none |

A [`Reservoir`](@ref) imposes a fixed solution composition, as a reservoir of infinite
volume. 

A [`Compartment`](@ref) represents a finite volume of solution adjacent to an
electrode, whose composition changes with the fluxes exchanged with the column and with
water electrolysis. Electrode compartments require the cross-sectional area of the column,
`Geometry1D(; area)`, which is used to convert the volumes and flushing rates of the
compartments into quantities per unit cross-sectional area. The H⁺ and OH⁻ ions produced by
electrolysis must be included among the transported species. Under voltage control, both
ions must be included, because the anode is identified from the direction of the computed
current.

At an [`Inflow`](@ref) boundary, water enters the column with a constant composition, and the
total flux of each species is prescribed according to the Danckwerts boundary condition. 

At an [`Outflow`](@ref) boundary, no solute concentrations are prescribed; solutes leave the column 
by advection only, as in a column experiment where the effluent is collected. The Darcy flux must be 
directed into the column at an inflow boundary and out of the column at an outflow boundary. 
No electric current crosses [`Inflow`](@ref), [`Outflow`](@ref) or impermeable boundaries. 
[`Inflow`](@ref) boundaries are not currently supported in models with geochemical reactions.


### Operating modes

The electrical boundary condition of a reservoir or a compartment is specified either as a
fixed electric potential (`potential`, V) or as an applied current density
(`current_density`, A m⁻²). The following combinations are possible; the two boundaries can
be exchanged:

| Operating mode | Left boundary | Right boundary | Electric potential formulation |
|:---------------|:--------------|:---------------|:-------------------------------|
| Voltage control | `potential` | `potential` | any |
| Current control | `current_density` | `potential` | [`Electroneutrality`](@ref) |
| No applied current | `potential` | `current_density = 0` | [`Electroneutrality`](@ref), [`Laplace`](@ref) |
| No applied current | `potential` | [`Inflow`](@ref), [`Outflow`](@ref) or [`NoFlux`](@ref) | any |
| No applied current | [`Inflow`](@ref), [`Outflow`](@ref) or [`NoFlux`](@ref) | [`Inflow`](@ref), [`Outflow`](@ref) or [`NoFlux`](@ref) | any |

The voltage-controlled and current-controlled modes correspond to the two common ways of
operating electrokinetic experimental and field systems; the third mode describes systems
without applied current. The current density is defined as positive when current enters the
column (anode) and negative when it leaves the column (cathode).

In a system without applied current, the current density is zero throughout the column, and
the ions interact only through the diffusion potential (Coulombic interactions). The
following boundary conditions illustrate this configuration, in which an electrolyte
diffuses from the left reservoir into the column:

```julia
boundaries = (left=Reservoir(Dict("Mg+2" => 10.0, "Cl-" => 20.0); current_density=0.0),
              right=Reservoir(Dict("Mg+2" => 0.1, "Cl-" => 0.2); potential=0.0))
```

If the potential is not fixed at any boundary, for example in a column between an inflow
and an outflow boundary, it is automatically set to zero at a reference node. By default, 
the node of the first outflow boundary or, if there is none, the node of the left boundary. 
The keyword `reference` of [`Model1D`](@ref) can instead be used to specify the node nearest 
to a given coordinate (see [Reference potential](@ref reference-potential)).

An example of a 1D model with electrode compartments under current control is shown below:

```julia
geometry = Geometry1D(; area=1.0e-3)
add_domain!(geometry, Interval1D(0.0, 0.1))
grid = mesh(geometry; h_min=1.0e-5, h_max=1.0e-3)

electrolyte = Dict("Na+" => 10.0, "Cl-" => 10.0)
model = Model1D(
    grid;
    species=[Species("Na+", 1, 1.33e-9), Species("Cl-", -1, 2.03e-9),
             Species("H+", 1, 9.31e-9), Species("OH-", -1, 5.27e-9)],
    initial=electrolyte,
    medium=PorousMedium(; porosity=0.4, tortuosity=0.5),
    boundaries=(left=Compartment(electrolyte; volume=1.0e-4, current_density=10.0),
                right=Compartment(electrolyte; volume=1.0e-4, potential=0.0)),
    potential=Electroneutrality(),
)
```

## Electric potential formulation

The electric potential can be computed using one of three formulations, depending on the 
physical assumptions and operating conditions:

- [`Electroneutrality`](@ref) (default) determines the electric potential from 
  charge conservation under the assumption of local electroneutrality.
- [`Poisson`](@ref) determines the electric potential by solving Poisson's equation, 
  resulting in a fully coupled Nernst–Planck–Poisson model. This formulation accounts for charge 
  separation, particularly in boundary layers with characteristic thicknesses of the order of the Debye length. 
  When the Debye length is much smaller than the minimum grid spacing (i.e. [`debye_ratio`](@ref) ≪ 1), 
  these layers cannot be resolved by the grid, and the Poisson formulation approaches the 
  [`Electroneutrality`](@ref) solution. In this regime, the electroneutrality formulation is preferable 
  because it yields a better-conditioned system of equations.
- [`Laplace`](@ref) determines the potential assuming a spatially uniform electrical conductivity,
  so that the potential is independent of the species concentrations. See the 
  [model description](@ref electric-potential) for its application and limitations.
