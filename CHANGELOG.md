# Changelog

All notable changes to SimEK are documented in this file.

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.1.0/), and the
project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html). Before
version 1.0.0, a minor version may contain breaking changes.

## [Unreleased]

### Added

- Added `set_logging` to configure the log level displayed in the terminal (`:debug`, `:info`, `:warn` or `:error`), 
  control if simulation progress is displayed, and optionally write messages to a log file. 
- Model summary now includes the number of unknowns and, for models coupled with PhreeqcRM, the number of species.
- In `Model2D`: added electroosmotic flow, including the associated pressure-driven flow. The function `electroosmotic_flow` 
  and the component `electroosmosis` of `species_flux` are now available in two dimensions.
- In `Geometry2D`: added internal boundaries, such as electrodes and wells, that can be defined with  `add_boundary!` with a `Rectangle` or the new shape `Circle2D`.
- Triangular grids can be refined toward the internal boundaries, using the keywords `h_min` and `growth` of `mesh`.
- In `Model2D`: electrode compartments (`Compartment`), which can also represent electrode wells inside the model.
- Added coupling with PhreeqcRM in `Model2D`, with the same interface as in `Model1D`. `write_vtk` also exports the PHREEQC 
  selected output.
- Added the keyword `linear_solver=:iterative` in `run!`, which selects the iterative solver (GMRES) for the linear systems of the time 
  integration. It is faster and requires less memory than the direct solver in 2D models with fine grids.
- `Compartment`: the keyword `supply` specifies the composition of the solution supplied at the rate `flow`, for example 
  to control the pH or to deliver reactants. By default, deionised water is supplied, as before.
- Add possibility to set `head=nothing` in `Reservoir` and `Compartment`. When using this, no water flows through the boundary, as at the surface of an electrode 
  in direct contact with the porous medium.
- In `Model1D`: boundaries without water flow (`NoFlux`, or `head=nothing`) can now be used with electroosmosis.
- `head(model, t)` now includes the pressure induced by electroosmosis.
- `darcy_head` returns the hydraulic head due to Darcy flow.
- In `Model1D`: `steady_state!` can now be used with electroosmotic flow under an applied current density, and in columns 
  with layers having different properties.
- Added a 2D example demonstrating the electrokinetic extraction of nickel from a clay lens (`2D_clay_lens_horizontal_electrodes.jl`).
- Added a 2D example of the extraction of nickel from a clay lens with electrode compartments and PhreeqcRM, with and without 
  pH control in the electrode wells (`2D_clay_lens_porous_wells.jl`).

### Changed

- **Breaking change:** Removed the `progress` keyword from `run!` and `steady_state!`. It is replaced by 
  `set_logging`, which applies to all simulations. The equivalent of `progress=false` is 
  `set_logging(; level=:warn, progress=false)`.
- **Breaking change:** `head(model)` now returns the hydraulic head at steady state, including the pressure induced by 
  electroosmosis. The head due to Darcy flow, previously returned by `head(model)`, is returned by `darcy_head(model)`.
- **Breaking change:** `WaterDissociation` now assumes local equilibrium between H⁺ and OH⁻, and its keyword `rate` has been 
  removed. The specified concentrations of H⁺ and OH⁻ are adjusted to equilibrium. Simulations now are faster, 
  particularly in two dimensions.
- **Breaking change:** In `Model2D`, a non-zero `current_density` is now assumed as the average value over the boundary, and the 
  potential of the electrode is assumed to be uniform througout the boundary. Previously, the current density was uniform along the boundary and the potential 
  varied along it. `Model1D` is not affected.
- Models coupled with PhreeqcRM are faster. With the solver `:Rodas5P`, the time step is no longer reduced at the start of 
  each coupling step, and the electric potential is computed once in each coupling step instead of three times.
- A custom Jacobian is computed with the analytical derivatives of the fluxes instead of automatic differentiation, which 
  speeds up `run!` for `Model2D`.
- When using the PhreeqcRM coupling, H⁺ and OH⁻ are now at equilibrium during transport as well. This improves the convergence of PhreeqcRM.
- Simulation messages are now handled through Julia's logging system.
- When SimEK is loaded, VoronoiFVM output is routed through Julia's logging system instead of being printed directly.


## [0.2.0] - 2026-12-21

Breaking changes: this version introduces significant changes to the interface of `Model1D`: 
the model is created on a grid generated from a geometry object (`Geometry1D`). The properties of the medium, 
the boundary conditions, and the reactions are also passed as objects. 
Scripts written for version 0.1.0 must be updated, for example:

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

- `Model2D`: two-dimensional multicomponent transport, with the same formulation of 
  `Model1D` for the electric potential, boundary conditions (except `Compartment`), water
  dissociation reaction and steady-state simulations. Electroosmosis and the coupling with
  PhreeqcRM are not yet implemented in two dimensions.
- 1D geometry objects and methods (`Geometry1D`, `Interval1D`, `add_domain!`), which allow the user to define one or more
  domains; functions `domain_names` and `boundary_names` return the names of the domains and of the boundaries.
- 2D geometry objects and methods (`Geometry2D`, `Rectangle`, `Segment`, `add_boundary!`):
  currently, only rectangular domains can be defined.
- 1D grid generation from the geometry (`mesh`, `Grid`): can generate uniform grids, grids refined toward the
  boundaries and the interfaces between domains, or from given node coordinates (`nodes`).
- 2D grid generation. Currently, tensor-product grids (rectangular-like) and triangular meshes are supported.
  Delaunay triangular meshes are generated with the Triangle package (Triangulate.jl).
  Triangular grids generated by other programs are also supported (but still not sufficiently tested).
- Plot recipes (Plots.jl) for easily visualising the geometry and the grid (`plot(geometry)`, `plot(grid)`),
  and for plotting the results of two-dimensional models (`plot(model, values)`).
- Possibility of defining several domains (layers) with domain-specific properties (both 1D and 2D).
- Keyword `reference` of `Model1D` and `Model2D` for specifying the node with the reference
  potential.
- Darcy flux (pressure-driven flow), determined by the hydraulic conductivity of each domain (keyword
  `hydraulic_conductivity` of `PorousMedium`) and the hydraulic heads specified at the
  boundaries (keyword `head` of the boundary conditions).
- `solve_flow!`, which computes the steady-state water flow before the transport calculations.
- `head`, `darcy_flow` and `water_flow`, which return the piezometric head, the Darcy flux
  and the total water flux, respectively; `electroosmotic_flow` returns the electroosmotic contribution
  to the water flux.
- `species_flux`, which returns the individual contributions to a species flux (Darcy
  flow, electroosmosis, electromigration, dispersion and diffusion).
- Mechanical dispersion (the `dispersion` keyword of `PorousMedium`), specified through dispersivities 
  (`Dispersivity`) or a compound-specific model (`CompoundSpecific`). The model accounts for longitudinal 
  dispersion in one dimension and both longitudinal and transverse dispersion in two dimensions, 
  where the dispersion tensor is projected onto the grid edges.
- Keyword `at` of `concentration` and `electric_potential`, which returns the values at given
  coordinates (one dimension) or points (two dimensions), interpolated linearly.
- Results of two-dimensional models: fluxes (`species_flux`, `current_density`,
  `water_flow`, `darcy_flow`) in each element, the centroids of the elements (triangles)
  (`coordinates(model; elements=true)`), and the moles per unit thickness (`amount`).
- `write_vtk`, which writes the results of a two-dimensional model to VTK files.
- Boundary conditions `Inflow` (water enters with a specified composition and water flux
  or head), `Outflow` (solutes leave by advection only) and `NoFlux` (impermeable boundary,
  the default for boundaries not listed in `boundaries`). With PhreeqcRM, the inflowing water 
  corresponds to a PHREEQC solution (`Inflow(; solution, water_flux)`).
- Simulations without an externally applied electric field (Coulombic interactions). 
- Keyword `reactions` of `Model1D`, for built-in kinetic reactions or the coupling with
  PhreeqcRM (`PhreeqcRM(; database, input, threads)`).
- Dissociation of water as a built-in kinetic reaction (`WaterDissociation`), available in models
  without PhreeqcRM coupling.
- `transported_species`, which returns the transported species defined in a PHREEQC input as a 
   vector of `Species` objects that can be passed directly to the model object.
- `steady_state!`, which computes steady-state transport without time integration, available in 
   models without PhreeqcRM or electrode compartments.
- Benchmark `examples/benchmarks/1D/1D_coulombic_interactions.jl`: Coulombic interactions
  in a flow-through column.
- Benchmark `examples/benchmarks/1D/1D_dispersion_phreeqc.jl`: flow-through with dispersion.
- Benchmark `examples/benchmarks/2D/2D_steady_plume_analytical.jl`: Coulombic interactions in
  a two-dimensional plume, compared with an analytical solution.
- Benchmark `examples/benchmarks/2D/2D_steady_heterogeneous.jl`: flow-through chamber with 
  high-permeability inclusions.

### Changed

- `Model1D(grid; species, initial, medium, boundaries, potential, temperature, reference,
  reactions)` replaces `Model1D(; length, grid, species, initial, left, right, …)`. The
  properties of the medium are passed as a `PorousMedium` (keyword `medium`), the boundary
  conditions as a named tuple by boundary name (keyword `boundaries`), the cross-sectional
  area by `Geometry1D(; area)`, and the PHREEQC database, input and number of threads by
  `reactions=PhreeqcRM(; database, input, threads)`.
- `Species` is mutable, so that the diffusion coefficient of a species can be changed after
  it is created (`species.D = …`).
- In models with PhreeqcRM coupling, the species without a diffusion coefficient in the
  database (`-dw`) are assigned 10⁻⁹ m² s⁻¹, the default of PHREEQC for multicomponent
  diffusion; they were assigned 0 m² s⁻¹ previously.
- `run!` prints the individual run times of the transport and of the reactions (if present) at 
  the end of the simulation.

### Removed

- The keywords `length`, `left`, `right`, `porosity`, `tortuosity`, `relative_permittivity`,
  `electroosmotic_permeability`, `area`, `database`, `input` and `threads` of `Model1D`, and
  the keyword `grid` (node coordinates or refinement parameters); see Changed.
- `grid_refined`, replaced by `mesh(geometry; h_min, h_max, growth)`.

### Fixed

- On Linux, a PHREEQC input given as text raised an error if it was longer than 255 characters.
- SimEK could not be installed with Julia 1.10 and 1.11, because the minimum versions of two
  dependencies (RecipesBase and PrecompileTools) required Julia 1.12.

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

[Unreleased]: https://github.com/matteomasi/SimEK.jl/compare/v0.2.0...HEAD
[0.2.0]: https://github.com/matteomasi/SimEK.jl/releases/tag/v0.2.0
[0.1.0]: https://github.com/matteomasi/SimEK.jl/releases/tag/v0.1.0
