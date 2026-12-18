# Formulations of the equation for the electric potential.

"Formulation of the equation for the electric potential."
abstract type PotentialModel end

@doc raw"""
    Poisson()

In this formulation, the electric potential ``\phi`` is computed from the Poisson's equation, 
written per unit bulk volume of the porous medium:

```math
-\nabla \cdot (\varepsilon_\mathrm{eff} \nabla \phi) = n F \sum_i z_i c_i,
\qquad \varepsilon_\mathrm{eff} = n \varepsilon_0 \varepsilon_r,
```

where ``c_i`` are the pore-water concentrations. Where the Debye length is much smaller
than the grid spacing, the solution is electroneutral except in boundary layers, and it
does not depend on ``\varepsilon_r``.
"""
struct Poisson <: PotentialModel end

@doc raw"""
    Electroneutrality()

The electric potential ``\phi`` is determined by the conservation of electric charge in an
electroneutral solution (default formulation):

```math
\nabla \cdot \mathbf{i} = 0, \qquad \mathbf{i} = F \sum_i z_i \mathbf{J}_i,
```

where ``\mathbf{J}_i`` are the Nernst–Planck fluxes (per unit bulk area) and
``\mathbf{i}`` is the current density. The current density includes the electromigration current,
proportional to the conductivity ``\sigma = F^2 / (R T) \sum_i z_i^2 D_i^* c_i``, and the
diffusion current.

The [`Poisson`](@ref) formulation reduces to this formulation when the Debye length tends to
zero. Where the Debye length is much smaller than the macroscopic length scale, both give
the same potential, but the present one yields a better-conditioned system of equations,
independent of the permittivity. The initial and boundary compositions are required to be
electroneutral. Electroneutrality is then maintained over time by the charge balance
equation, ``n \, \partial (\sum_i z_i c_i) / \partial t = -\nabla \cdot \mathbf{i} / F = 0``.
The formulation is required when a non-zero current density is applied. Without applied
current, the electric field is the diffusion potential arising from Coulombic interactions
between ions of different mobilities.
"""
struct Electroneutrality <: PotentialModel end

@doc raw"""
    Laplace()

In this formulation, the diffusion current is neglected and the electric conductivity
``\sigma`` is assumed to be uniform. The current density is then given by Ohm's law,
``\mathbf{i} = -\sigma \nabla \phi``, and the conservation of charge,
``\nabla \cdot (\sigma \nabla \phi) = 0``, reduces to the Laplace equation

```math
\nabla^2 \phi = 0,
```

which is solved subject to the potentials prescribed at the boundaries. The potential is
therefore independent of the concentrations. In one dimension, the electric field is uniform,
``E = (\phi_\mathrm{left} - \phi_\mathrm{right}) / L``, and constant in time (constant
field approximation). If no current is applied, i.e. if the current density applied at one
boundary is zero or one boundary is an [`Outflow`](@ref), the potential is uniform: the ions
do not migrate, and each species is transported independently, without Coulombic
interactions.

Because the potential is decoupled from the concentrations, the transport equations are
linear and the solution converges robustly. However, the conservation of charge is not
enforced: the current density computed from the Nernst–Planck fluxes may vary along the
column, and electroneutrality is violated where species of different mobilities migrate at
different velocities. Moreover, the electric field does not respond to changes in
conductivity, for example at an alkaline front. This formulation is used for comparison with analytical
solutions and with models that assume a constant electric field.
"""
struct Laplace <: PotentialModel end
