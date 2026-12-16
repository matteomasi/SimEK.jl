# Changelog

All notable changes to SimEK are documented in this file.

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.1.0/), and the
project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html). Before
version 1.0.0, a minor version may contain breaking changes.

## [Unreleased]

This version changes the interface of `Model1D`: the model is created on a grid generated
from a geometry, and the properties of the medium, the boundary conditions and the reactions
are passed as objects. Scripts written for version 0.1.0 must be updated, for example:

```julia
# Version 0.1.0
model = Model1D(; length=0.1, grid=(h_min=1.0e-5, h_max=1.0e-3, growth=1.1), species, initial,
                left=Reservoir(c; potential=1.0), right=Reservoir(c; potential=0.0),
                porosity=0.4, tortuosity=0.5)

# This version
geometry = Geometry1D()
add_domain!(geometry, Interval1D(0.0, 0.1))
grid = mesh(geometry; h_min=1.0e-5, h_max=1.0e-3, growth=1.1)
model = Model1D(grid; species, initial, medium=PorousMedium(; porosity=0.4, tortuosity=0.5),
                boundaries=(left=Reservoir(c; potential=1.0), right=Reservoir(c; potential=0.0)))
```

### Added

- Geometry object (`Geometry1D`, `Interval1D`, `add_domain!`), composed of one or more
  domains; functions `domain_names` and `boundary_names` return the names of the domains and of the boundaries.
- Grid generation from the geometry (`mesh`, `Grid`): uniform (`h`), refined toward the
  boundaries and the interfaces between domains (`h_min`, `h_max`, `growth`), or from given
  node coordinates (`nodes`).
- Plot recipes for the geometry and the grid (`plot(geometry)`, `plot(grid)` with Plots.jl).
- Columns with several domains (layers) with domain-specific properties.
- Keyword `reference` of `Model1D` for specifying the node with the reference potential.
- Darcy flux (pressure-driven flow), with the hydraulic conductivity of each domain (keyword
  `hydraulic_conductivity` of `PorousMedium`) and the piezometric heads prescribed at the
  boundaries (keyword `head` of the boundary conditions).
- `solve_flow!`, which computes the steady water flow before the transport.
- `head`, `darcy_flow` and `water_flow`, which return the piezometric head, the Darcy flux
  and the total water flux; `electroosmotic_flow` returns the electroosmotic part of the
  water flux.
- `species_flux`, which returns the components of the flux of a species (advection by Darcy
  flow and by electroosmosis, electromigration, dispersion and diffusion).
- Longitudinal dispersion (keyword `dispersion` of `PorousMedium`), described by
  a dispersivity (`Dispersivity`) or by a compound-specific model (`CompoundSpecific`).
- Boundary conditions `Inflow` (water enters with a prescribed composition and water flux
  or head), `Outflow` (solutes leave by advection only) and `NoFlux` (impermeable boundary,
  the default for boundaries not listed in `boundaries`). No electric current crosses these
  boundaries. With PhreeqcRM, the inflowing water corresponds to a PHREEQC
  solution (`Inflow(; solution, water_flux)`).
- Operation without an external electric field (Coulombic interactions). A zero current density is also allowed with the `Laplace`
  formulation, and the column may be bounded by boundaries without current (`Inflow`,
  `Outflow`, `NoFlux`).
- Keyword `reactions` of `Model1D`, for built-in kinetic reactions or the coupling with
  PhreeqcRM (`PhreeqcRM(; database, input, threads)`).
- Dissociation of water as a built-in kinetic reaction (`WaterDissociation`), in models
  without PhreeqcRM.
- `transported_species`, which returns the transported species of a PHREEQC input as a
  vector of `Species`.
- `steady_state!`, which computes steady state simulations without time
  integration, in models without PhreeqcRM or electrode compartments.
- Benchmark `examples/benchmarks/1D/1D_coulombic_interactions.jl`: Coulombic interactions
  in a flow-through column.
- Benchmark `examples/benchmarks/1D/1D_dispersion_phreeqc.jl`: flow-through with dispersion.

### Changed

- `Model1D(grid; species, initial, medium, boundaries, potential, temperature, reference,
  reactions)` replaces `Model1D(; length, grid, species, initial, left, right, …)`. The
  properties of the medium are passed as a `PorousMedium` (keyword `medium`), the boundary
  conditions as a named tuple by boundary name (keyword `boundaries`), the cross-sectional
  area by `Geometry1D(; area)`, and the PHREEQC database, input and number of threads by
  `reactions=PhreeqcRM(; database, input, threads)`.
- In models with electroosmosis or Darcy flow, the results that depend on the water flux
  (for example `current_density` and `electroosmotic_flow`) raise an error until the flow
  has been solved by `solve_flow!` or `run!`.
- `Species` is mutable, so that the diffusion coefficient of a species can be changed after
  it is created (`species.D = …`).
- In models coupled with PhreeqcRM, the species without a diffusion coefficient in the
  database (`-dw`) are assigned 10⁻⁹ m² s⁻¹, the default of PHREEQC for multicomponent
  diffusion; they were immobile before.
- In models coupled with PhreeqcRM, `run!` prints the run times of the transport and of the
  reactions at the end of the run.

### Removed

- The keywords `length`, `left`, `right`, `porosity`, `tortuosity`, `relative_permittivity`,
  `electroosmotic_permeability`, `area`, `database`, `input` and `threads` of `Model1D`, and
  the keyword `grid` (node coordinates or refinement parameters); see Changed.
- `grid_refined`, replaced by `mesh(geometry; h_min, h_max, growth)`.

## [0.1.0] - 2026-12-01

### Added

- `Model1D`: one-dimensional multicomponent transport described by the Nernst–Planck
  equations, discretised with finite volumes and Scharfetter–Gummel fluxes (VoronoiFVM.jl),
  on uniform or refined grids.
- Description of the electric potential by charge conservation in an electroneutral
  solution (`Electroneutrality()`, default), by the Poisson equation (`Poisson()`) or by the
  Laplace equation for a medium of uniform conductivity (`Laplace()`).
- Voltage control (potential fixed at both ends) and current control (potential fixed at
  one end and current density applied at the other, with `Electroneutrality()`).
- Reservoir boundary conditions with fixed concentrations (`Reservoir`).
- Electrode compartments (`Compartment`): well-mixed solutions with water electrolysis,
  under current or voltage control.
- Electroosmosis described by a uniform electroosmotic permeability.
- Interface to the C API of PhreeqcRM, with the path of the shared library set by
  `set_phreeqcrm_library`, by the environment variable `SIMEK_PHREEQCRM` or by a saved
  preference.
- Coupling of transport and geochemical reactions by the sequential non-iterative approach.
- Benchmarks against analytical solutions (Ogata–Banks; Krabbenhøft and Krabbenhøft, 2008)
  and against the Nernst–Planck module of PHREEQC, and an example with electrode
  compartments.
- Documentation built with Documenter.jl, with the examples rendered by Literate.jl.

[Unreleased]: https://github.com/matteomasi/SimEK.jl/compare/v0.1.0...HEAD
[0.1.0]: https://github.com/matteomasi/SimEK.jl/releases/tag/v0.1.0
