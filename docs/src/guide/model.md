# Model set-up

Currently, only the one-dimensional model [`Model1D`](@ref) is available in SimEK. 


An instance of [`Model1D`](@ref) can be configured through keyword arguments specifying the domain 
geometry and spatial discretisation, the transported species and their initial composition, the boundary conditions, 
the electric potential formulation, and the properties of the porous medium. All quantities are expressed in SI units, 
with concentrations given in mol/m³ of pore water.


## Grid

The `grid` can be specified in two ways: as a vector of node coordinates ranging from 0 to `length`, 
or as a named tuple defining a grid refined towards both ends, generated using ([`grid_refined`](@ref)):

```julia
grid = collect(range(0, 0.1; length=201))          # uniform, 0.5 mm
grid = (h_min=1.0e-5, h_max=1.0e-3, growth=1.1)    # refined toward the boundaries
```
Sharp concentration and potential gradients typically develop near the domain boundaries, 
particularly at reservoir and electrode-compartment interfaces. Grid refinement in these regions 
therefore provides greater numerical resolution and computational efficiency than a uniform grid.


## Species and composition

The transported species are specified as a vector of [`Species`](@ref), each defined by its name, 
charge number and diffusion coefficient in free water (m² s⁻¹). The initial composition is assumed 
to be spatially uniform and is provided as a dictionary of species concentrations; species not included 
in the dictionary are assumed to be absent. All compositions must satisfy **electroneutrality**.


```julia
species = [Species("Na+", 1, 1.33e-9), Species("Cl-", -1, 2.03e-9)]
initial = Dict("Na+" => 10.0, "Cl-" => 10.0)       # mol/m³
```

For models with geochemical reactions, the species definitions and initial compositions are instead 
obtained from the PHREEQC database and input, respectively (see [Geochemical reactions](@ref reactions-guide)).

## Porous medium

The porous medium is characterised by `porosity`, `tortuosity`, `relative_permittivity` and 
`electroosmotic_permeability` (see [`PorousMedium`](@ref)). The effective diffusion coefficient of each species 
is given by ``D_i^* = n \tau D_i``. The `temperature` (K) determines the ``F/(R T)`` factor 
in the electromigration term.

When `electroosmotic_permeability` ``k_{eo}`` (m² V⁻¹ s⁻¹) is non-zero, electroosmotic flow is described 
by the uniform pore-water flux ``q = k_{eo} [\phi(0) - \phi(L)] / L``, which is directed from the anode to the 
cathode for ``k_{eo} > 0`` (see [Electroosmosis](@ref electroosmosis)). The resulting flux can be retrieved
using [`electroosmotic_flow`](@ref).

The following example defines a porous medium with electroosmotic flow. Properties that are
not specified take their default values.

```julia
soil = PorousMedium(;
    porosity=0.4,
    tortuosity=0.5,
    electroosmotic_permeability=5.0e-9, # m² V⁻¹ s⁻¹
)
```

[`Model1D`](@ref) does not take a [`PorousMedium`](@ref) as an argument. The same properties
are passed to it directly as keyword arguments, and the model creates the medium from them.

## Boundary conditions

Each end of the column is a [`Reservoir`](@ref) of fixed composition or an electrode
[`Compartment`](@ref). The electric condition is a fixed potential (`potential`, V) or an
applied current density (`current_density`, A m⁻²):

| Control | Left boundary | Right boundary | Formulation of the potential |
|:--------|:--------------|:---------------|:-----------------------------|
| Voltage | `potential` | `potential` | any |
| Current | `current_density` | `potential` | [`Electroneutrality`](@ref) |
| Current | `potential` | `current_density` | [`Electroneutrality`](@ref) |

The current density is positive where the current enters the column (anode) and negative
where it leaves it (cathode).

Electrode compartments require the cross-sectional `area` of the column, which converts the
compartment volume and the flushing rate to quantities per unit area. They can be used under
current or voltage control. The H⁺ and OH⁻ produced by electrolysis must be among the
transported species (both of them under voltage control, where the anode follows from the
direction of the computed current).

```julia
model = Model1D(;
    length=0.1,
    grid=(h_min=1.0e-5, h_max=1.0e-3),
    species=[Species("Na+", 1, 1.33e-9), Species("Cl-", -1, 2.03e-9),
             Species("H+", 1, 9.31e-9), Species("OH-", -1, 5.27e-9)],
    initial=Dict("Na+" => 10.0, "Cl-" => 10.0),
    left=Compartment(Dict("Na+" => 10.0, "Cl-" => 10.0); volume=1.0e-4, current_density=10.0),
    right=Compartment(Dict("Na+" => 10.0, "Cl-" => 10.0); volume=1.0e-4, potential=0.0),
    potential=Electroneutrality(),
    porosity=0.4,
    tortuosity=0.5,
    area=1.0e-3,
)
```

## Formulation of the potential

[`Electroneutrality`](@ref) (default) determines the potential from the conservation of
charge in an electroneutral solution; it is also required under current control.
[`Poisson`](@ref) resolves the charge separation in boundary layers whose thickness is of
the order of the Debye length. When the Debye length is much smaller than the smallest grid
spacing ([`debye_ratio`](@ref) much smaller than 1), the layers are not resolved, and the
two formulations give the same potential; the electroneutral formulation then yields a
better-conditioned system of equations. [`Laplace`](@ref) computes the potential of a
medium of uniform conductivity, which does not depend on the concentrations.
