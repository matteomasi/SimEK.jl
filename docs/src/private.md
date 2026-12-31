# Private functions

This section documents internal functions and types that are not part of the public API and are 
therefore not exported. Their descriptions are provided for development and maintenance purposes, 
to facilitate understanding of the internal implementation. These functions and types are subject 
to change without notice and should not be relied upon by external code.

## Transport problem

```@docs
SimEK.TransportProblem
SimEK.residual_geometry
SimEK.NPPData
SimEK.solve_transport
SimEK.solve_potential
SimEK.solve_potential!
SimEK.solve_steady
SimEK.steady_newton!
SimEK.ode_function
SimEK.residual!
SimEK.balances!
SimEK.BalanceJacobian
SimEK.jacobian!
SimEK.balance_derivatives!
SimEK.sg_flux_derivatives
SimEK.update_water_flux!
SimEK.compartment_equations!
SimEK.electrode_fluxes!
SimEK.electrode_factors
SimEK.compartment_matrices
SimEK.SOLVERS
SimEK.IterativeSolver
SimEK.BlockPreconditioner
SimEK.LINEAR_SOLVERS
SimEK.GMRES_TOLERANCE
SimEK.GMRES_MAXITERS
SimEK.PROGRESS_INTERVAL
```

## Geometry

```@docs
SimEK.Geometry
SimEK.Shape
```

## Species and medium

```@docs
SimEK.concentration_vector
SimEK.charge_imbalance
SimEK.effective_diffusion
SimEK.effective_permittivity
SimEK.DispersionModel
SimEK.longitudinal_dispersivity
SimEK.longitudinal_dispersion
SimEK.transverse_dispersion
```

## Boundaries and coupling

```@docs
SimEK.fixed_potential
SimEK.Coupling
SimEK.select_species
SimEK.react_nodes!
```
