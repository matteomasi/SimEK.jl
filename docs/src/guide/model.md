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

The porous medium is characterised by `porosity`, `tortuosity`, `relative_permittivity`,
`electroosmotic_permeability`, `hydraulic_conductivity` and `dispersivity` (see [`PorousMedium`](@ref)). The effective diffusion coefficient of each species 
is given by ``D_i^* = n \tau D_i``. The `temperature` (K) determines the ``F/(R T)`` factor 
in the electromigration term.

### Water flow

The water flux ``q`` (m s⁻¹) is the sum of the Darcy flux
(pressure-driven flow) and of the electroosmotic flux (see
[Multicomponent transport](@ref transport)). In one dimension, ``q`` is uniform along the
column:

```math
q = \frac{K_h}{L} \left[ h(0) - h(L) \right] + \frac{k_{eo}}{L} \left[ \phi(0) - \phi(L) \right],
```

where ``K_h`` (m s⁻¹) is the `hydraulic_conductivity`, ``h(0)`` and ``h(L)`` (m) are the
piezometric heads of the boundaries, given by the keyword `head` of [`Reservoir`](@ref) and
[`Compartment`](@ref) (0 by default), and ``k_{eo}`` (m² V⁻¹ s⁻¹) is the
`electroosmotic_permeability`. The Darcy flux is constant; the electroosmotic flux is
directed from the anode to the cathode for ``k_{eo} > 0`` and follows the voltage (see
[Electroosmosis](@ref electroosmosis)). The fluxes are retrieved with
[`water_flow`](@ref), [`darcy_flow`](@ref) and [`electroosmotic_flow`](@ref).

A prescribed Darcy flux ``q_D`` is obtained with any head difference
``h(0) - h(L) = q_D L / K_h``. In the following boundary conditions, the head difference
of 0.1 m over a column of length 0.1 m gives, with ``K_h = 10^{-6}`` m s⁻¹, a Darcy flux
of ``10^{-6}`` m s⁻¹ in the ``+x`` direction:

```julia
left = Reservoir(Dict("Na+" => 10.0, "Cl-" => 10.0); potential=1.0, head=0.1)
right = Reservoir(Dict("Na+" => 10.0, "Cl-" => 10.0); potential=0.0)   # head = 0
```

### Mechanical dispersion

Mechanical dispersion can be modelled by setting a positive longitudinal dispersivity, ``\alpha_L`` 
(m, `dispersivity`). With the default value of 0, species diffusion is due to molecular 
diffusion alone. The mechanical dispersion coefficient, ``\alpha_L |q|``, is added to the 
effective diffusion coefficient in the concentration-gradient term only; it does not affect 
ionic mobilities or electrical conductivity (see [Mechanical dispersion](@ref dispersion)). 
The mechanical dispersion flux is returned by [`species_flux`](@ref) as the `dispersion` component.

If a downstream reservoir ([`Reservoir`](@ref)) is used as the outflow boundary condition, 
concentrations are fixed. If they differ from those in the outflowing pore water, 
a boundary layer forms next to the reservoir, with a characteristic thickness 
of the order of ``(D_i^* + \alpha_L |q|)/|q|``. 
Using an [`Outflow`](@ref) boundary avoids this boundary layer.

The following example defines a porous medium with electroosmotic and Darcy flow, 
as well as mechanical dispersion. Unspecified properties retain their default values.

```julia
soil = PorousMedium(;
    porosity=0.4,
    tortuosity=0.5,
    electroosmotic_permeability=5.0e-9, # m² V⁻¹ s⁻¹
    hydraulic_conductivity=1.0e-8,      # m s⁻¹
    dispersivity=1.0e-3,                # m
)
```

### Current limitation and future development
In the current version of SimEK, [`Model1D`](@ref) does not take a [`PorousMedium`](@ref) as an argument. The same properties
are passed to it directly as keyword arguments, and the model creates the medium from them.
In future versions, `Model1D` will accept a [`PorousMedium`](@ref) object directly, simplifying the specification of porous medium properties.

## Boundary conditions

At each end of the column, the boundary can be represented either by a [`Reservoir`](@ref), which imposes a fixed solution composition (i.e., a reservoir of infinite volume), or by an electrode [`Compartment`](@ref), which represents a finite volume of solution adjacent to the electrode. 
The electrical boundary condition is specified independently, either as a fixed electric potential (`potential`, V) or as an imposed current density (`current_density`, A m⁻²):

| Operating mode | Left boundary | Right boundary | Formulation of the potential |
|:--------|:--------------|:---------------|:-----------------------------|
| Voltage-controlled | `potential` | `potential` | any |
| Current-controlled | `current_density` | `potential` | [`Electroneutrality`](@ref) |
| Current-controlled | `potential` | `current_density` | [`Electroneutrality`](@ref) |
| No applied current | `potential` | `current_density = 0` | [`Electroneutrality`](@ref), [`Laplace`](@ref) |
| No applied current | `potential` | [`Outflow`](@ref) | any |

SimEK supports three operating modes. The voltage-controlled and current-controlled modes correspond to the two common ways of operating electrokinetic experimental and field systems; the third mode describes systems without applied current. The current density is defined as positive when current enters the column (anode) and negative when it leaves the column (cathode).

To simulate Coulombic interactions between ions in the absence of an externally applied electric field, no current is imposed, and the current density is zero throughout the column. The electric potential is fixed at one boundary, which serves as the reference potential. 
The following boundary conditions illustrate this configuration, in which an electrolyte diffuses from the left reservoir into the column without an externally applied current:

```julia
left = Reservoir(Dict("Mg+2" => 10.0, "Cl-" => 20.0); current_density=0.0)
right = Reservoir(Dict("Mg+2" => 0.1, "Cl-" => 0.2); potential=0.0)
```

Electrode compartments require the column cross-sectional `area`, which is used to convert compartment volumes and flushing rates into quantities per unit cross-sectional area. They can be used under either voltage or current control. The H⁺ and OH⁻ ions produced by electrolysis must be included among the transported species. Under voltage control, both ions must be included because the anode is identified from the direction of the computed current.

The free outflow from a column can be represented by an `Outflow` boundary condition. 
Solute concentrations are not prescribed at this boundary; instead, solutes leave the column 
exclusively by advection, as in a column experiment where the effluent is collected. 
Since the outflow boundary does not allow electric current to pass, the electric potential must 
be prescribed at the opposite end of the column, resulting in zero current density throughout 
the column. The outflow boundary can be placed at either end of the domain, provided that the 
Darcy flux is directed toward it:

```julia
left = Reservoir(Dict("Mg+2" => 10.0, "Cl-" => 20.0); potential=0.0, head=4.0e-3)
right = Outflow()    # head 0
```

An example of setting up a 1D model with electrode compartments under current control is shown below:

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

The electric potential can be computed using one of three formulations, depending on the physical assumptions and operating conditions:

- [`Electroneutrality`](@ref) (default) determines the electric potential from charge conservation under the assumption of local electroneutrality.
- [`Poisson`](@ref) determines the electric potential by solving Poisson's equation, resulting in a fully coupled Nernst–Planck–Poisson model. This formulation accounts for charge separation, particularly in boundary layers with characteristic thicknesses of the order of the Debye length. When the Debye length is much smaller than the minimum grid spacing (i.e. [`debye_ratio`](@ref) ≪ 1), these layers cannot be resolved by the grid, and the Poisson formulation approaches the [`Electroneutrality`](@ref) solution. In this regime, the electroneutrality formulation is preferable because it yields a better-conditioned system of equations.
- [`Laplace`](@ref) determines the potential assuming a spatially uniform electrical conductivity, so that the potential is independent of the species concentrations. See the [model description](@ref electric-potential) for its application and limitations.
