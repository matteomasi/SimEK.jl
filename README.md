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

SimEK is an open-source Julia package for modelling multicomponent electrokinetic transport and biogeochemical reactions in porous media, developed to support the analysis, simulation and design of **electrokinetic (bio)remediation (EKR)** of contaminated soils and sediments. 

SimEK solves the coupled equations governing water **flow**, species **transport**, **electric potential** distribution and **geochemical reactions**, and provides a user-friendly interface for defining model geometries, soil properties, initial conditions and boundary conditions.


## Electrokinetic remediation

Electrokinetic remediation uses an applied electric field to promote the migration of dissolved species, including contaminants, through porous media (Reddy and Cameselle, 2009). EKR has been successfully employed to treat soils, sediments and groundwater contaminated by a wide range of pollutants, including heavy metals, organic compounds and radionuclides (Wen et al., 2021).

<p align="left">
  <img src="docs/src/assets/EKR_scheme.png" width="500" alt="Conceptual scheme of electrokinetic remediation of a low-permeability contaminated zone">
</p>

In EKR, the electric field drives both the migration of ions and the electroosmotic flow of water, while the ionic composition of the pore water, which is modified by transport and geochemical reactions, determines the distribution of the electric potential. These processes are therefore interdependent, and the behaviour of the system cannot be predicted by treating species migration as transport under an applied electric field (Masi, 2017; Masi et al., 2017; Sprocati et al., 2019; Mahyapour and Sadat-Noori, 2026). 

## Coupled processes and numerical approach

In SimEK, the coupled problem is formulated as follows:

- **Water flow** is driven by hydraulic gradients (Darcy flow) and by the electric field (electroosmosis). The resulting water flux contributes to the advective transport of dissolved species.
- **Species transport** is described by the Nernst–Planck equations, which account for diffusion, electromigration and advection, as well as mechanical dispersion.
- **Electric potential** is calculated either from Poisson's equation, the charge-conservation equation (local electroneutrality assumption), or, for simplified cases, Laplace's equation. 
- **Geochemical reactions** are simulated through the coupling with [PhreeqcRM](https://github.com/phreeqc-dev/phreeqcrm). Models can run also without the coupling, in this case water dissociation can be included as a built-in equilibrium reaction.


The coupling among these processes results in a nonlinear system of partial differential equations (PDEs). SimEK discretises the equations in space using the Voronoi finite volume method implemented in [VoronoiFVM.jl](https://github.com/WIAS-PDELib/VoronoiFVM.jl), with Nernst–Planck fluxes approximated by the Scharfetter–Gummel scheme.

Spatial discretisation yields a differential–algebraic system, which SimEK integrates in time using adaptive implicit methods from [OrdinaryDiffEq.jl](https://github.com/SciML/OrdinaryDiffEq.jl). 

When [PhreeqcRM](https://github.com/phreeqc-dev/phreeqcrm) is enabled, geochemical reactions are coupled to transport through sequential, non-iterative operator splitting (SNIA) at user-defined coupling steps. PhreeqcRM is accessed through its C API, by means of a Julia interface implemented in SimEK; the PhreeqcRM shared library is loaded at run time (see [PhreeqcRM library](#phreeqcrm-library)).


## Models and capabilities

A model is set up by defining its geometry and computational grid, transported species and initial composition, porous-medium properties, boundary conditions and, where needed, geochemical reactions. The same interface is used to run simulations and retrieve or export their results.

Currently, there are two available model classes, representing one- and two-dimensional systems:

- `Model1D` for columns and other one-dimensional laboratory setups;
- `Model2D` for two-dimensional laboratory setups and field-scale applications, in either cross-section or horizontal plan view.

The package is at an alpha stage. The implemented features are tested, but the interface may change between minor versions. 
The capabilities include:

- multicomponent electrokinetic transport by diffusion, electromigration and advection, described by the Nernst–Planck equations;
- domain-specific porous-medium properties and initial chemical compositions, allowing different layers in a one-dimensional domain (e.g. sand and clay) or geological features in a two-dimensional domain (e.g. lenses) to be represented;
- two-dimensional tensor-product or triangular grids;
- circular or rectangular electrodes and wells inside a two-dimensional domain;
- computation of the electric potential from charge conservation under the local electroneutrality assumption (`Electroneutrality()`), from Poisson's equation (`Poisson()`), or under the assumption of a spatially uniform electrical conductivity (`Laplace()`);
- boundary conditions representing reservoirs with a fixed solution composition (`Reservoir`) or well-mixed electrode compartments in which water electrolysis occurs and to which a solution can be supplied (`Compartment`);
- Solid electrodes in direct contact with the porous medium (`Electrode`), with optional water electrolysis (experimental feature).
- inflow (`Inflow`), outflow (`Outflow`) and no-flux (`NoFlux`) boundary conditions;
- voltage-controlled, current-controlled and no-applied-voltage/current operating modes (the latter accounts for Coulombic interactions only);
- electroosmosis and pressure-driven Darcy flow;
- mechanical dispersion, longitudinal in one dimension and longitudinal/transverse in two dimensions, described either by dispersivities or by a compound-specific model;
- geochemical reactions computed with [PhreeqcRM](https://github.com/phreeqc-dev/phreeqcrm);
- built-in water dissociation as an equilibrium reaction (`WaterDissociation`), in models without PhreeqcRM;
- direct computation of the steady state (`steady_state!`), using Newton's method, for models without PhreeqcRM, electrode compartments or solid electrodes;
- export of two-dimensional results to VTK files (`write_vtk`) and generation of contour plots using Plots.jl.

`Model3D` is not implemented yet.

The documentation is available at [https://matteomasi.github.io/SimEK.jl/stable/](https://matteomasi.github.io/SimEK.jl/stable/).

## Getting started

SimEK requires Julia 1.10 or later. The package is not registered yet; it is installed from this repository with the Julia package manager. The latest release (v0.2.0) is installed with:

```julia
julia> ]
pkg> add https://github.com/matteomasi/SimEK.jl#v0.2.0
```

The development version (branch `main`) is installed with `pkg> add https://github.com/matteomasi/SimEK.jl`.

Models with geochemical reactions also require the PhreeqcRM shared library, which must be installed separately (see [PhreeqcRM library](#phreeqcrm-library)). Models without geochemical reactions, such as the example below, do not require it.

## Basic usage

The following example simulates the electromigration of a trace cation (T⁺) through a 10 cm porous column saturated with a 0.1 M NaCl solution. The cation enters from the reservoir at the anode, and a voltage of 1 V is applied between the two ends of the column.

The model setup and simulation involve four steps:
- Definition of the transported species and initial solution composition.
- Definition of the geometry and generation of the computational grid.
- Specification of the porous-medium properties and boundary conditions.
- Creation and execution of the model.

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

The PhreeqcRM shared library (version 3.8.6 or later) is not distributed with the package. Its path is set once, in the Julia REPL with the project activated:

```julia
using SimEK
set_phreeqcrm_library("C:/path/to/PhreeqcRM.dll")
```

The path is saved as a preference in `LocalPreferences.toml` next to the active `Project.toml`, and is used automatically in later sessions and by the tests. Calling the function in the global environment makes the setting apply to all projects. `set_phreeqcrm_library(path; save=false)` loads a library for the current session only, and `phreeqcrm_library()` returns the path in use.

The library is selected in the following order of precedence: the library loaded in the current session, the environment variable `SIMEK_PHREEQCRM`, and the saved preference.

Without the library, the PhreeqcRM tests are skipped. By default, the tests read the database from `../database/phreeqc.dat` relative to the library; another file can be specified through `SIMEK_PHREEQC_DATABASE`.

## Contributing

Contributions to SimEK are welcome, including questions, bug reports and pull requests with new features, fixes or documentation. Questions and bug reports are submitted through the [issue tracker](https://github.com/matteomasi/SimEK.jl/issues). Changes to the code should be discussed in an issue before a pull request is opened. The procedure and conventions for tests, examples and documentation are described in [CONTRIBUTING.md](CONTRIBUTING.md).

## Citation

If you use SimEK in your work, please cite it. The citation metadata are in [CITATION.cff](CITATION.cff). All released versions are archived on Zenodo under the DOI [10.5281/zenodo.24713334](https://doi.org/10.5281/zenodo.24713334).

## License

Copyright (c) 2026 Matteo Masi

Licensed under the [Apache License, Version 2.0](LICENSE).

## References

- Mahyapour, R., Sadat-Noori, M., 2026. Electrokinetic reactive transport modeling for contaminant fate and remediation in low-permeability subsurface media: a critical review of current practices and future directions. *Environ. Syst. Res.*, in press. https://doi.org/10.1186/s40068-026-00504-z

- Masi, M., 2017. *Electrokinetic remediation of heavy metal-contaminated marine sediments: experiments and modelling*. PhD dissertation, University of Pisa. ISBN 978-88-90228-92-6. https://doi.org/10.13131/unipi/etd/01122017-120456

- Masi, M., Ceccarini, A., Iannelli, R., 2017. Multispecies reactive transport modelling of electrokinetic remediation of harbour sediments. *J. Hazard. Mater.* 326, 187–196. https://doi.org/10.1016/j.jhazmat.2016.12.032

- Reddy, K.R., Cameselle, C., 2009. *Electrochemical Remediation Technologies for Polluted Soils, Sediments and Groundwater*. John Wiley & Sons, Hoboken, NJ. https://doi.org/10.1002/9780470523650

- Sprocati, R., Masi, M., Muniruzzaman, M., Rolle, M., 2019. Modeling electrokinetic transport and biogeochemical reactions in porous media: A multidimensional Nernst–Planck–Poisson approach with PHREEQC coupling. *Adv. Water Resour.* 127, 134–147. https://doi.org/10.1016/j.advwatres.2019.03.011

- Wen, D., Fu, R., Li, Q., 2021. Removal of inorganic contaminants in soil by electrokinetic remediation technologies: A review. *J. Hazard. Mater.* 401, 123345. https://doi.org/10.1016/j.jhazmat.2020.123345
