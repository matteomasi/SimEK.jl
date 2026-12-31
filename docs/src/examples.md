# Examples

Complete simulations illustrating the capabilities and application of SimEK are provided in the 
[`examples`](https://github.com/matteomasi/SimEK.jl/tree/main/examples) folder of the repository. 


They are organised into two groups:

- **benchmarks**, which validate SimEK by comparing its numerical results with analytical solutions or those obtained using other codes;
- **examples**, which demonstrate the application of SimEK for typical scenarios.

## Benchmarks

The benchmarks (`examples/benchmarks/1D/` and `examples/benchmarks/2D/`) compare the
results of SimEK with analytical solutions or with PHREEQC.

- [Electromigration and electroosmosis of a trace cation](examples/benchmarks/1D/1D_trace_electromigration.md)
  (`1D_trace_electromigration.jl`): transport of a trace cation by electromigration and
  electroosmosis under a uniform electric field. The concentration profiles are compared
  with the analytical solution of [Ogata and Banks (1961)](@ref examples-references).
- [Coulombic interactions in a flow-through column](examples/benchmarks/1D/1D_coulombic_interactions.md)
  (`1D_coulombic_interactions.jl`): A MgCl₂ solution is injected into a column by imposing a hydraulic head gradient. 
  The resulting concentration profiles and breakthrough curves are compared with analytical 
  solutions to illustrate the effects of Coulombic interactions on solute transport.
- [Binary electrolyte, fixed voltage](examples/benchmarks/1D/1D_binary_fixed_potential.md)
  (`1D_binary_fixed_potential.jl`): steady-state transport of NaCl in a porous column under a
  potential difference of 0.5 V. The concentration and potential profiles are compared with
  the analytical solution.
- [Binary electrolyte, fixed current](examples/benchmarks/1D/1D_binary_fixed_current.md)
  (`1D_binary_fixed_current.jl`): the same system under a fixed current density.
- [Krabbenhøft and Krabbenhøft benchmark](examples/benchmarks/1D/1D_benchmark_krabbenhoft.md)
  (`1D_benchmark_krabbenhoft.jl`): migration of Na⁺, Cl⁻, K⁺ and OH⁻ described by the
  coupled Nernst–Planck–Poisson equations. The transient and steady-state concentration
  profiles are compared with the solution of
  [Krabbenhøft and Krabbenhøft (2008)](@ref examples-references).
- [Surface complexation: PHREEQC benchmark](examples/benchmarks/1D/1D_complexation_phreeqc.md)
  (`1D_complexation_phreeqc.jl`): verification of the coupling with PhreeqcRM. An acid front
  generated at the anode promotes the desorption of nickel from the porous medium. The
  results are compared with PHREEQC simulations using Nernst–Planck transport  
  ([Appelo, 2017](@ref examples-references)).
- [Mechanical dispersion: PHREEQC benchmark](examples/benchmarks/1D/1D_dispersion_phreeqc.md)
  (`1D_dispersion_phreeqc.jl`): this benchmark verifies the implementation of mechanical dispersion 
  by simulating the injection of a MgCl₂ solution into a column, with no applied current, 
  for two values of the longitudinal dispersivity (1 mm and 10 mm).
- [Coulombic interactions in a two-dimensional plume](examples/benchmarks/2D/2D_steady_plume_analytical.md)
  (`2D_steady_plume_analytical.jl`): simulates the steady-state spreading of a NaCl solution 
  injected under constant flow. The transverse concentration and electric-potential profiles
  are compared with analytical solutions and with a single-species simulation that neglects
  Coulombic interactions.
- [Electrolyte plumes: Rolle et al. (2018) benchmark](examples/benchmarks/2D/2D_steady_heterogeneous.md)
  (`2D_steady_heterogeneous.jl`): simulates the steady-state spreading of NaCl and MgCl₂ injected in 
  a porous matrix with two inclusions of higher permeability, in the setup of the flow-through experiments simulated by
  [Rolle et al. (2018)](@ref examples-references).

## Examples

- [1D setup with electrode compartments and controlled voltage](examples/misc/1D_compartments_fixed_voltage.md)
  (`examples/misc/1D_compartments_fixed_voltage.jl`): electrokinetic transport under a constant voltage, with aqueous speciation and water equilibrium computed by PhreeqcRM.
- [Electrokinetic extraction of nickel from a clay lens, with ideal electrodes](examples/misc/2D_clay_lens_horizontal_electrodes.md)
  (`examples/misc/2D_clay_lens_horizontal_electrodes.jl`): two-dimensional example demonstrating the electrokinetic extraction of nickel from a clay lens.
- [Electrokinetic extraction of nickel from a clay lens with pH control](examples/misc/2D_clay_lens_porous_wells.md)
  (`examples/misc/2D_clay_lens_porous_wells.jl`): extends the previous example by including electrode wells, water electrolysis and geochemical reactions simulated with PhreeqcRM. 

## Running the examples

The examples have their own environment, which also contains the plotting package. They are
run from the root of the repository, for example

```console
julia --project=examples examples/benchmarks/1D/1D_trace_electromigration.jl
```

or all together with `make examples`. The examples that use PhreeqcRM require the library
(see [Installation](guide/installation.md#PhreeqcRM-library)).

## [References](@id examples-references)

- Appelo, C.A.J., 2017. Solute transport solved with the Nernst–Planck equation for concrete
  pores with ‘free’ water and a double layer. Cem. Concr. Res. 101, 102–113.
  [https://doi.org/10.1016/j.cemconres.2017.08.030](https://doi.org/10.1016/j.cemconres.2017.08.030)
- Krabbenhøft, K., Krabbenhøft, J., 2008. Application of the Poisson–Nernst–Planck equations
  to the migration test. Cem. Concr. Res. 38, 77–88.
  [https://doi.org/10.1016/j.cemconres.2007.08.006](https://doi.org/10.1016/j.cemconres.2007.08.006)
- Ogata, A., Banks, R.B., 1961. A solution of the differential equation of longitudinal
  dispersion in porous media. U.S. Geological Survey Professional Paper 411-A, A1–A7.
  [https://doi.org/10.3133/pp411A](https://doi.org/10.3133/pp411A)
- Rolle, M., Sprocati, R., Masi, M., Jin, B., Muniruzzaman, M., 2018. Nernst–Planck-based
  description of transport, Coulombic interactions, and geochemical reactions in porous
  media: Modeling approach and benchmark experiments. Water Resour. Res. 54, 3176–3195.
  [https://doi.org/10.1002/2017WR022344](https://doi.org/10.1002/2017WR022344)
