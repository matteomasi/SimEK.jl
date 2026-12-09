# SimEK.jl

## What is SimEK?

SimEK is a Julia package for the simulation of multicomponent electrokinetic transport and
biogeochemical reactions in porous media. It is designed primarily for the simulation
and design of (bio)electrokinetic remediation of contaminated soils and sediments.

![Conceptual scheme of electrokinetic remediation of a low-permeability contaminated zone](assets/EKR_scheme.png)

The transport of chemical species through the porous medium under the effect of chemical and
electric potential gradients is described by the **Nernst–Planck equation** (see [Transport](@ref transport)),
which accounts for diffusion, electromigration and advection. The advective contribution includes both 
electroosmotic flow and pressure-driven flow. In saturated porous media, the latter is determined by 
solving the continuity equation in conjunction with **Darcy's law**.

The Nernst–Planck equation describes ionic fluxes, while the electric potential is determined 
by an additional electrical closure condition. Coupling the Nernst–Planck equations with **Poisson's 
equation**, which relates the electric potential to the local charge density, 
yields the Poisson–Nernst–Planck (PNP) formulation.

In SimEK, the electrical potential is determined using either Poisson's equation, or a simplified 
formulation that assumes local electroneutrality and determines the potential from current continuity 
(see [Electric potential](@ref electric-potential)).

The governing equations are discretised in space with the Voronoi finite volume method
([VoronoiFVM.jl](https://github.com/WIAS-PDELib/VoronoiFVM.jl)) using Scharfetter–Gummel
fluxes, and they are integrated in time with adaptive implicit methods. The equations and
the numerical methods are described on the [Model description](model.md) page.

Geochemical reactions, including homogeneous and heterogeneous equilibrium and kinetic reactions, 
are computed using [PhreeqcRM](https://github.com/phreeqc-dev/phreeqcrm) as the geochemical engine. 
Transport and reactions are coupled through a sequential non-iterative operator-splitting approach 
(see [Geochemical reactions](@ref reactions-guide)).

SimEK provides three model configurations according to the spatial dimension of the problem: 
[`Model1D`](@ref) for columns and laboratory setups, and `Model2D` and `Model3D` for pilot- and 
field-scale applications.


## Getting started

To get started, see the [Installation](guide/installation.md) page and the [examples](examples.md).


## Basic usage

The following example simulates the electromigration of a trace cation (T⁺) in a porous
column of 10 cm length, saturated with a 0.1 M NaCl solution. A voltage of 1 V is applied
between the two ends of the column, and the trace cation (10⁻⁵ M) enters the column from the
anodic reservoir. The electric potential is determined by charge conservation under the
electroneutrality condition (default formulation), and the concentration profiles are stored
at 10⁴ and 10⁵ s.

```julia
using SimEK

species = [Species("Na+", 1, 1.33e-9), Species("Cl-", -1, 2.03e-9), Species("T+", 1, 1.0e-9)]
background = Dict("Na+" => 100.0, "Cl-" => 100.0) # mol/m³

model = Model1D(;
    length=0.1, # m
    grid=(h_min=1.0e-5, h_max=1.0e-4, growth=1.1),
    species,
    initial=background,
    left=Reservoir(Dict("Na+" => 100.0, "Cl-" => 100.01, "T+" => 0.01); potential=1.0),
    right=Reservoir(background; potential=0.0),
    porosity=0.4,
    tortuosity=0.5,
)
run!(model, [1.0e4, 1.0e5]) # s

x = coordinates(model)
c = concentration(model, "T+", 1.0e5)
φ = electric_potential(model, 1.0e5)
```

## Status

The following table summarises the main features of SimEK and their implementation status in the current version:

| Feature | Status |
|:--------|:-------|
| `Model1D`: Nernst–Planck transport with reservoirs at both ends | implemented |
| Potential: electroneutrality (default), Poisson, Laplace equation (uniform conductivity) | implemented |
| Voltage control, current control, and no applied current (Coulombic interactions) | implemented |
| Geochemical reactions (PhreeqcRM), sequential non-iterative coupling | implemented |
| Electrode compartments under current or voltage control | implemented |
| Electroosmosis (uniform electroosmotic permeability) | implemented |
| Darcy flow driven by the heads of the boundaries (uniform hydraulic conductivity) | implemented |
| Longitudinal mechanical dispersion (uniform dispersivity) | implemented |
| Outflow boundary (advective outflow, no current) | implemented |
| `Model2D`, `Model3D` | not implemented |

The package is at a pre-alpha stage; its interface may change.

