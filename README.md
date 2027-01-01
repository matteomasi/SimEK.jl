<p align="left">
  <img src="docs/src/assets/logo.svg" width="80" alt="SimEK logo">
</p>

# SimEK.jl

[![GitHub](https://img.shields.io/badge/github-SimEK.jl-blue?logo=github)](https://github.com/matteomasi/SimEK.jl)
[![License](https://img.shields.io/github/license/matteomasi/SimEK.jl)](https://github.com/matteomasi/SimEK.jl/blob/main/LICENSE)
[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24713334.svg)](https://doi.org/10.5281/zenodo.24713334)
[![Docs](https://img.shields.io/badge/docs-stable-blue.svg)](https://matteomasi.github.io/SimEK.jl/stable/)
[![Docs, development version](https://img.shields.io/badge/docs-dev-blue.svg)](https://matteomasi.github.io/SimEK.jl/dev/)
[![Documentation](https://github.com/matteomasi/SimEK.jl/actions/workflows/docs.yml/badge.svg)](https://github.com/matteomasi/SimEK.jl/actions/workflows/docs.yml)
[![Linting](https://github.com/matteomasi/SimEK.jl/actions/workflows/lint.yml/badge.svg)](https://github.com/matteomasi/SimEK.jl/actions/workflows/lint.yml)
[![Tests](https://github.com/matteomasi/SimEK.jl/actions/workflows/tests.yml/badge.svg)](https://github.com/matteomasi/SimEK.jl/actions/workflows/tests.yml)
[![Coverage](https://img.shields.io/endpoint?url=https://raw.githubusercontent.com/matteomasi/SimEK.jl/gh-pages/badges/coverage.json)](https://github.com/matteomasi/SimEK.jl/actions/workflows/tests.yml)

SimEK is an open-source Julia package for modelling multicomponent electrokinetic transport and biogeochemical reactions in porous media. It is designed primarily to support the design and assessment of **electrokinetic (bio)remediation (EKR)** of contaminated soils and sediments, but it can also be used to simulate ionic transport in natural groundwater systems, including the Coulombic interactions between dissolved ions.

SimEK solves the coupled equations governing water **flow**, species **transport**, **electric potential** distribution and **geochemical reactions**, and provides a user-friendly interface for defining model geometries, soil properties, initial conditions and boundary conditions.


## Electrokinetic remediation

In electrokinetic remediation, a low-intensity electric current is applied between electrodes installed in a contaminated porous medium. The resulting electric field promotes the mobilization and transport of contaminants within the porous medium (Reddy and Cameselle, 2009). EKR has been successfully used to treat soils, sediments and groundwater contaminated with a wide range of inorganic and organic compounds, including heavy metals, radionuclides and hydrocarbons (Han et al., 2021; Wen et al., 2021).

<p align="left">
  <img src="docs/src/assets/EKR_scheme.png" width="500" alt="Conceptual scheme of electrokinetic remediation of a low-permeability contaminated zone">
</p>

In EKR, the electric field induces the **electromigration** of dissolved ions and the **electroosmotic flow** of pore water. In turn, solute transport and geochemical reactions alter the pore-water composition, thereby affecting the electrical conductivity and the distribution of the electric potential. These feedbacks make the coupled processes strongly interdependent and the overall system nonlinear (Masi, 2017; Masi et al., 2017; Sprocati et al., 2019; Mahyapour and Sadat-Noori, 2026).

## Coupled processes and numerical approach

In SimEK, the coupled problem is formulated as follows:

- **Water flow** is described by Darcy's law, extended to include the electroosmotic flow induced by the electric field.
- **Species transport** is described by the Nernst–Planck equations, including advection, diffusion, electromigration and mechanical dispersion.
- **Electric potential** is calculated from the charge-conservation equation under the assumption of local electroneutrality, or from Poisson's equation, in which the local charge density is explicitly resolved. A simplified formulation based on Laplace's equation is also available for systems with a spatially uniform electrical conductivity.
- **Geochemical reactions** are computed by [PhreeqcRM](https://github.com/phreeqc-dev/phreeqcrm) coupled to the transport model. In simulations without PhreeqcRM, water dissociation can be included as a built-in equilibrium reaction.


The coupling among these processes results in a nonlinear system of partial differential equations (PDEs). SimEK discretises the equations in space using the Voronoi finite volume method implemented in [VoronoiFVM.jl](https://github.com/WIAS-PDELib/VoronoiFVM.jl), with Nernst–Planck fluxes approximated by the Scharfetter–Gummel scheme.

Spatial discretisation yields a differential–algebraic system, which SimEK integrates in time using adaptive implicit methods from [OrdinaryDiffEq.jl](https://github.com/SciML/OrdinaryDiffEq.jl). 

When [PhreeqcRM](https://github.com/phreeqc-dev/phreeqcrm) is enabled, geochemical reactions are coupled to transport through sequential, non-iterative operator splitting (SNIA) at user-defined coupling steps. PhreeqcRM is accessed through its C API, by means of a Julia interface implemented in SimEK; the PhreeqcRM shared library is loaded at run time (see [PhreeqcRM library](#phreeqcrm-library)).


## Models and capabilities

A model is set up by defining its geometry and computational grid, transported species and initial composition, porous-medium properties, boundary conditions and, where needed, geochemical reactions. The same interface is used to run simulations and retrieve or export their results.

SimEK currently provides two model configurations:

- `Model1D`, for simulating laboratory columns and other one-dimensional systems;
- `Model2D`, for simulating two-dimensional laboratory setups and field-scale systems, in vertical cross-section or horizontal plan view.

A three-dimensional model (`Model3D`) is planned but not yet implemented.

SimEK is currently in the alpha stage. The implemented features are tested, but the interface may change between minor versions. A complete list of features, together with the governing equations, the numerical methods and the user guide, is provided in the documentation, available at [https://matteomasi.github.io/SimEK.jl/stable/](https://matteomasi.github.io/SimEK.jl/stable/).

## Getting started

SimEK requires Julia 1.10 or later. As the package is not yet registered in the Julia General registry, it must be installed directly from this repository using the Julia package manager. To install the latest release (v0.2.0):

```julia
julia> ]
pkg> add https://github.com/matteomasi/SimEK.jl#v0.2.0
```

The development version (branch `main`) can be installed with `pkg> add https://github.com/matteomasi/SimEK.jl`.

The PhreeqcRM shared library is required only for simulations that use PhreeqcRM to compute geochemical reactions, and must be installed separately (see [PhreeqcRM library](#phreeqcrm-library)).

## Basic usage

The following example simulates the electromigration of a trace cation (T⁺) in a 10 cm column saturated with 0.1 M NaCl, under an applied voltage of 1 V.

The simulation is set up and run in four steps:
- Define the transported species and the initial solution composition.
- Define the geometry and generate the computational grid.
- Create the model, specifying the porous-medium properties and the boundary conditions.
- Run the simulation and extract the results.

```julia
using SimEK

species = [Species("Na+", 1, 1.33e-9), Species("Cl-", -1, 2.03e-9), Species("T+", 1, 1.0e-9)]
background = Dict("Na+" => 100.0, "Cl-" => 100.0) # mol/m³

geometry = Geometry1D()
add_domain!(geometry, Interval1D(0.0, 0.1)) # column of 10 cm
grid = mesh(geometry; h_min=1.0e-5, h_max=1.0e-4, growth=1.1) # refined toward both ends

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

x = coordinates(model) # Get the coordinates of the grid nodes
c = concentration(model, "T+", 1.0e5) # Get the concentration of T⁺ at 10⁵ s
φ = electric_potential(model, 1.0e5) # Get the electric potential at 10⁵ s
J = current_density(model, 1.0e5) # Get the current density (A/m²) at 10⁵ s
```

## Examples

Examples are available in the [`examples`](examples/) folder, including benchmarks against analytical solutions and PHREEQC. They are described in the [examples section](https://matteomasi.github.io/SimEK.jl/stable/examples/) of the documentation.

## Development

The common development tasks are run with `make` (GNU Make); `make help` lists them:

```console
make install-dev    # instantiate the environments and install the development tools
make test           # run the unit tests (directly in the package environment)
make test-pkg       # run the unit tests with Pkg.test, in an isolated test environment
make examples       # run all examples
make docs           # build the documentation (site in docs/build)
make docs-rerun     # build the documentation, running all examples again
make docs-norun     # build the documentation without running the examples
make docs-serve     # build the documentation and serve it locally with live reload
make lint           # check package quality with Aqua.jl
make format         # format the code with JuliaFormatter (settings in .JuliaFormatter.toml)
```

Without `make`, the environment is instantiated and the tests are run from the Julia package manager:

```julia
julia> ]
pkg> activate .
pkg> instantiate
pkg> test
```

## PhreeqcRM library

The PhreeqcRM shared library (version 3.8.6 or later) is not distributed with SimEK and must be obtained separately. Its path needs to be set only once:

```julia
using SimEK
set_phreeqcrm_library("C:/path/to/PhreeqcRM.dll")   # libphreeqcrm.so on Linux
```

The path is saved and used automatically in later sessions. Further options are described in the [installation guide](https://matteomasi.github.io/SimEK.jl/stable/guide/installation/#PhreeqcRM-library).


## Contributing

Contributions to SimEK are welcome, including questions, bug reports and pull requests with new features, fixes or documentation. Questions and bug reports are submitted through the [issue tracker](https://github.com/matteomasi/SimEK.jl/issues). Changes to the code should be discussed in an issue before a pull request is opened. The procedure and conventions for tests, examples and documentation are described in [CONTRIBUTING.md](CONTRIBUTING.md).

## Citation

If you use SimEK in your work, please cite it. The citation metadata are in [CITATION.cff](CITATION.cff). All released versions are archived on Zenodo under the DOI [10.5281/zenodo.24713334](https://doi.org/10.5281/zenodo.24713334).

## License

Copyright (c) 2027 Matteo Masi

Licensed under the [Apache License, Version 2.0](LICENSE).

## References

- Han, D., Wu, X., Li, R., Tang, X., Xiao, S., Scholz, M., 2021. Critical review of electro-kinetic remediation of contaminated soils and sediments: mechanisms, performances and technologies. *Water Air Soil Pollut.* 232, 335. https://doi.org/10.1007/s11270-021-05182-4

- Mahyapour, R., Sadat-Noori, M., 2026. Electrokinetic reactive transport modeling for contaminant fate and remediation in low-permeability subsurface media: a critical review of current practices and future directions. *Environ. Syst. Res.*, in press. https://doi.org/10.1186/s40068-026-00504-z

- Masi, M., 2017. *Electrokinetic remediation of heavy metal-contaminated marine sediments: experiments and modelling*. PhD dissertation, University of Pisa. ISBN 978-88-90228-92-6. https://doi.org/10.13131/unipi/etd/01122017-120456

- Masi, M., Ceccarini, A., Iannelli, R., 2017. Multispecies reactive transport modelling of electrokinetic remediation of harbour sediments. *J. Hazard. Mater.* 326, 187–196. https://doi.org/10.1016/j.jhazmat.2016.12.032

- Reddy, K.R., Cameselle, C., 2009. *Electrochemical Remediation Technologies for Polluted Soils, Sediments and Groundwater*. John Wiley & Sons, Hoboken, NJ. https://doi.org/10.1002/9780470523650

- Sprocati, R., Masi, M., Muniruzzaman, M., Rolle, M., 2019. Modeling electrokinetic transport and biogeochemical reactions in porous media: A multidimensional Nernst–Planck–Poisson approach with PHREEQC coupling. *Adv. Water Resour.* 127, 134–147. https://doi.org/10.1016/j.advwatres.2019.03.011

- Wen, D., Fu, R., Li, Q., 2021. Removal of inorganic contaminants in soil by electrokinetic remediation technologies: A review. *J. Hazard. Mater.* 401, 123345. https://doi.org/10.1016/j.jhazmat.2020.123345
