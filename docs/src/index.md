# SimEK.jl

## What is SimEK?

SimEK is a Julia package for the simulation of **multicomponent electrokinetic transport** and
biogeochemical reactions in saturated porous media. It is designed primarily for the
analysis and design of **electrokinetic (bio)remediation (EKR)** of contaminated soils,
sediments and groundwater. It is also applicable to systems without an applied electric
field, in which the potential gradient arises from the different diffusive velocities of the
ions (Coulombic interactions).

SimEK provides user-friendly interfaces for setting up models for one-, two- and three-dimensional systems: 
- [`Model1D`](@ref) for columns and other one-dimensional laboratory set-ups; 
- [`Model2D`](@ref) for two-dimensional laboratory set-ups and field applications, including vertical cross-sections and horizontal plan views; 
- `Model3D` for three-dimensional field applications (not yet implemented).


## The modelling problem

![Conceptual scheme of electrokinetic remediation of a low-permeability contaminated zone](assets/EKR_scheme.png)


In EKR, an electric potential difference is imposed between electrodes, establishing 
an electric field within the porous medium. The electric field drives the electromigration 
of charged aqueous species and electroosmotic water flow. Dissolved species are transported
through the pore water by diffusion, electromigration and advection, which can also 
pressure-driven flow (Darcy's flow). 

During transport, dissolved species undergo geochemical reactions in the pore water and 
at interfaces with the solid matrix. These include aqueous complexation, 
mineral precipitation and dissolution, adsorption, and ion exchange. 
Such reactions govern aqueous speciation and the partitioning of species between the 
pore water and solid phases, thereby influencing their mobility.

Electrochemical reactions also occur at the electrodes, typically including water electrolysis, 
which produces H⁺ at the anode and OH⁻ at the cathode. Unless the electrode electrolytes are 
conditioned by acid or base addition to control pH, these ions can migrate into the porous medium, 
forming acidic and alkaline fronts that alter its pH and geochemical conditions.

In SimEK, these processes are described and coupled as follows:

- **solute transport**, described by the Nernst–Planck equation, which accounts for
  diffusion, electromigration, advection and mechanical dispersion (see
  [Multicomponent transport](@ref transport));
- **electric potential**, determined from Poisson's equation or, from charge conservation (see
  [Electric potential](@ref electric-potential));
- **water flow**, resulting from pressure-driven flow described by Darcy's law and electroosmosis (see
  [Water flux in one dimension](@ref water-flux-1d) and
  [Water flow in two dimensions](@ref water-flow-2d));
- **geochemical reactions**, including equilibrium reactions and kinetically controlled processes, 
  computed through [PhreeqcRM](https://github.com/phreeqc-dev/phreeqcrm) (see
  [Coupling with geochemical reactions](@ref coupling)). When PhreeqcRM is not used, 
  water dissociation can still be included as a built-in equilibrium reaction ([`WaterDissociation`](@ref)).

The interactions among these processes result in a **nonlinear and strongly coupled system of 
partial differential equations (PDEs)**.

## Numerical solution

The governing PDEs are discretised in space using the Voronoi finite volume method 
([VoronoiFVM.jl](https://github.com/WIAS-PDELib/VoronoiFVM.jl)). Nernst–Planck fluxes are approximated 
using the Scharfetter–Gummel scheme, which provides a robust discretisation when electromigration or 
advection dominates diffusion (see [Discretisation](@ref discretisation)).

Spatial discretisation transforms the governing PDEs into a semi-discrete differential–algebraic 
system, consisting of ordinary differential equations for the species concentrations coupled to 
algebraic equations for the electric potential. This stiff system is integrated in time using 
adaptive implicit methods from [OrdinaryDiffEq.jl](https://github.com/SciML/OrdinaryDiffEq.jl)
(see [Time integration](@ref time-integration)). 

A steady-state solver is also implemented to compute the steady-state concentrations and electric 
potential directly by solving the nonlinear algebraic system with Newton's method
(see [Steady state](@ref steady-state)). The steady-state solver is not available for models with 
PhreeqcRM coupling, or using electrode compartments or solid electrodes.

Geochemical reactions are coupled with transport through a sequential non-iterative operator-splitting 
approach (SNIA). PhreeqcRM is accessed through its C API, for which SimEK includes its own Julia interface; 
the shared library is loaded at run time (see [PhreeqcRM library](guide/installation.md#PhreeqcRM-library)). 

## Setting up a model

The set-up of a model involves the following steps (see [Model set-up](guide/model.md)):

1. the geometry is defined as a set of domains (e.g. layers or zones), and the grid is
   generated with [`mesh`](@ref);
2. the transported species are defined with [`Species`](@ref), or obtained from a PHREEQC
   input with [`transported_species`](@ref) (see [Reactions](@ref reactions-guide));
3. the properties of each domain are assigned with [`PorousMedium`](@ref);
4. the boundary conditions and the operating mode (applied voltage or current) are
   specified;
5. the model is run with [`run!`](@ref) or [`steady_state!`](@ref), and the results can be
   retrieved, plotted or exported (see [Simulation and results](guide/simulation.md)).

## Getting started

To get started, see the [Installation](guide/installation.md) page and the [examples](examples.md).


## Basic usage

The following example simulates the electromigration of a trace cation (T⁺) in a 10 cm long
column containing a soil saturated with a 0.1 M NaCl solution. The anode and cathode
compartments are represented as large reservoirs ([`Reservoir`](@ref)) with constant composition. 
The anodic reservoir, at ``x = 0``, contains the trace cation (10⁻⁵ M) in addition to the NaCl
solution, whereas the cathodic reservoir, at ``x = 10`` cm, contains the NaCl solution only. 
A voltage of 1 V is applied between the anode and the cathode; the electric potential is computed 
with the [`Electroneutrality`](@ref) formulation. 
The concentration profiles are stored at ``t = 10^4`` s and ``t = 10^5`` s.

The model is set up in three steps: the geometry of the column is defined, the
computational grid is generated from it, and the model is created on the grid (see
[Model set-up](guide/model.md)).

```julia
using SimEK

# Define the species (charge and diffusion coefficient in m²/s)
species = [Species("Na+", 1, 1.33e-9), Species("Cl-", -1, 2.03e-9), Species("T+", 1, 1.0e-9)]

# Define the initial composition of the background solution (mol/m³)
background = Dict("Na+" => 100.0, "Cl-" => 100.0) # mol/m³

# Define the geometry of the column (m) and generate a grid refined toward both ends
geometry = Geometry1D()
add_domain!(geometry, Interval1D(0.0, 0.1))
grid = mesh(geometry; h_min=1.0e-5, h_max=1.0e-4, growth=1.1)

# Define the model
model = Model1D(
    grid;
    species,
    initial=background,
    medium=PorousMedium(; porosity=0.4, tortuosity=0.5),
    boundaries=(
        left=Reservoir(Dict("Na+" => 100.0, "Cl-" => 100.01, "T+" => 0.01); potential=1.0),
        right=Reservoir(background; potential=0.0),
    ),
)
run!(model, [1.0e4, 1.0e5]) # s

# Extract the results
x = coordinates(model)
c = concentration(model, "T+", 1.0e5)
φ = electric_potential(model, 1.0e5)
```

## Status

The following table summarises the main features of SimEK and their implementation status in the current version:

| Feature | Status |
|:--------|:-------|
| `Model1D`: Nernst–Planck transport in a column of one or more domains (layers) | implemented |
| `Model2D`: Nernst–Planck transport in a rectangular region with rectangular domains, on tensor-product or triangular grids | implemented |
| Internal boundaries in `Model2D` (circular or rectangular electrodes and wells) | implemented |
| Potential: electroneutrality (default), Poisson, Laplace equation (uniform conductivity) | implemented |
| Voltage control, current control, and no applied current (Coulombic interactions) | implemented |
| Electroosmosis | implemented |
| Darcy flow | implemented |
| Mechanical dispersion (dispersivity or compound-specific model) | implemented |
| PhreeqcRM coupling | implemented |
| Built-in water dissociation reaction | implemented |
| Boundary conditions (concentration): Dirichlet, and electrode compartments with electrolysis and supply of a solution | implemented |
| Solid electrodes in contact with the porous medium | implemented |
| Inflow, outflow and impermeable boundaries (no current, no flow) | implemented |
| Inflow boundaries in models with geochemical reactions | implemented |
| Steady-state simulations | implemented |
| Results extraction at specified points, VTK output and plotting | implemented |
| Inflow with a non-zero water flux combined with electroosmosis in `Model1D` | not implemented |
| `Model3D` | not implemented |

The package is at an alpha stage. The implemented features are tested, but the interface may change between minor versions.

