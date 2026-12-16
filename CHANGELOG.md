# Changelog

All notable changes to SimEK are documented in this file.

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.1.0/), and the
project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html). Before
version 1.0.0, a minor version may contain breaking changes.

## [Unreleased]

### Added

- Darcy flux (pressure-driven flow) in `Model1D`, with the piezometric heads applied at the
  boundaries (keyword `head` of `Reservoir` and `Compartment`) and uniform hydraulic
  conductivity (keyword `hydraulic_conductivity` of `Model1D` and `PorousMedium`).
- `water_flow` and `darcy_flow` functions for retrieving the total water flux and its Darcy component, respectively.
- `species_flux` function for retrieving the individual fluxes of each species (Darcy flow, 
  electroosmosis, electromigration, and diffusion).
- Longitudinal mechanical dispersion in `Model1D` (keyword `dispersivity` of `Model1D` and
  `PorousMedium`). 
- Outflow boundary condition (`Outflow`): the concentrations are computed, and the solutes leave
  the domain by advection alone; the electric current across the boundary is zero.
- Operation without applied current (current density of zero, or outflow boundary) to simulate 
  Coulombic interactions in the absence of an externally applied electric field.
- Benchmark `examples/benchmarks/1D/1D_coulombic_interactions.jl`: Coulombic interactions
  in a flow-through column (MgCl₂, zero current), compared with analytical solutions.
- Benchmark `examples/benchmarks/1D/1D_dispersion_phreeqc.jl`: benchmark for mechanical dispersion in a
  flow-through column (MgCl₂, zero current, two dispersivities), compared with PHREEQC.
- Keyword `reactions` in `Model1D` to configure built-in kinetic reactions, or the coupling 
  with PhreeqcRM.
- Dissociation of water as a built-in kinetic reaction (`WaterDissociation`), for models
  without PhreeqcRM.
- Inflow boundaries in models coupled with PhreeqcRM (`Inflow(; solution, water_flux)`).
- `transported_species` function, which simplifies the setup of a model with PhreeqcRM coupling.
- `steady_state!` function, which solves the steady-state version of the equations.

### Changed

- `electroosmotic_flow` returns the electroosmotic part of the water flux; the total is
  returned by `water_flow`. Without a hydraulic head gradient, the two are equal.
- PHREEQC input, database path, and the number of threads are passed to `Model1D` using 
  `reactions=PhreeqcRM(; database, input, threads)`, replacing the deprecated keywords `database`,
  `input` and `threads`.
- `Species` is modified to mutable to allow to change the diffusion coefficient of a species
  after it is created (`species.D = …`).
- In models using PhreeqcRM coupling, the species without a diffusion coefficient in the database (`-dw`)
  are assigned a default diffusion coefficient of 10⁻⁹ m² s⁻¹.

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
