# Governing equations and numerical methods

## Overview

SimEK is a numerical model for the simulation of multicomponent reactive transport of 
dissolved species in saturated porous media. The model is primarily intended for the analysis and
design of electrokinetic remediation (EKR) of contaminated soils, sediments and
groundwater, in which an external electric field is applied. It is also applicable to
diffusion-dominated natural systems, in which the electric potential gradient arises from
the different diffusive velocities of the ions (Coulombic interactions).

In EKR, a low-intensity electric field is applied by means of electrodes
installed in the subsurface, in order to mobilise and remove contaminants or to enhance the
delivery of amendments ([Acar and Alshawabkeh, 1993](@ref model-references); 
[Reddy and Cameselle, 2009](@ref model-references); [Sprocati et al., 2021](@ref model-references)). 
Under an applied electric field, solute transport in the pore water occurs mainly by
diffusion, electromigration and electroosmosis. Water electrolysis at the electrodes
generates an acidic front at the anode and an alkaline front at the cathode, which can
strongly affect the geochemistry of the system. Throughout the treatment, a range of
equilibrium and kinetically controlled geochemical reactions take place, including aqueous
complexation, precipitation and dissolution, adsorption and desorption, ion exchange and
oxidation–reduction. Because these processes are interdependent and nonlinear, numerical
models are required to interpret experiments and to design and optimise remediation systems
([Masi, 2017](@ref model-references); [Sprocati et al., 2019](@ref model-references)).

In SimEK, the transport of chemical species under the effect of chemical and
electric potential gradients is described by the **Nernst–Planck equation**,
which accounts for diffusion, electromigration and advection; the advective term includes both 
electroosmotic flow and pressure-driven flow. Pressure-driven flow is determined by 
solving the continuity equation in conjunction with **Darcy's law**. 
Geochemical reactions are computed by **PhreeqcRM** ([Parkhurst and Wissmeier, 2015](@ref model-references)) 
and coupled with transport using the **operator-splitting** approach.

The Nernst–Planck equations also describe multicomponent ionic diffusion in the absence of an
external electric field. In this case, there is no net electric current, and Coulombic
interactions couple the displacement of ions with different diffusive velocities, so that
electroneutrality is maintained in the pore water ([Rolle et al., 2018](@ref model-references)).

This page presents the mathematical formulation of the model and its numerical implementation.

## [Multicomponent transport](@id transport)

The electrochemical potential ``\mu_i`` (J mol⁻¹) of an aqueous species ``i`` is:

```math
\mu_i = \mu_i^0 + R T \ln a_i + z_i F \phi
```

where ``\mu_i^0`` (J mol⁻¹) is the electrochemical potential in standard conditions,
``a_i`` (–) the activity, ``z_i`` (–) the charge number, ``F`` (C mol⁻¹) the Faraday
constant, ``R`` (J mol⁻¹ K⁻¹) the gas constant, ``T`` (K) the temperature and ``\phi`` (V)
the electric potential. Its gradient drives the diffusive flux of the species. In SimEK, the
term arising from the gradient of the activity coefficients is neglected, and the flux
density per unit bulk area of porous medium ``\mathbf{J}_i`` (mol m⁻² s⁻¹) is given by the
Nernst–Planck equation ([Rolle et al., 2018](@ref model-references)):

```math
\mathbf{J}_i = -D_i^* \left( \nabla c_i + \frac{z_i F}{R T} c_i \nabla \phi \right)
+ \mathbf{q} c_i
```

where ``D_i^* = n \tau D_i`` (m² s⁻¹) is the effective diffusion coefficient, ``n`` (–) the
porosity, ``\tau`` (–) the tortuosity factor (``0 < \tau \le 1``) and ``D_i`` (m² s⁻¹) the 
aqueous diffusion coefficient.

The water flux ``\mathbf{q}`` (m s⁻¹) is the sum of the Darcy flux ``\mathbf{q}_D``, and of 
the electroosmotic flow ``\mathbf{q}_{eo}`` ([Sprocati et al., 2019](@ref model-references)):

```math
\mathbf{q} = \mathbf{q}_D + \mathbf{q}_{eo}
```

The Darcy flux is described by Darcy's law:

```math
\mathbf{q}_D = -K_h \nabla h
```

where ``K_h`` (m s⁻¹) is the hydraulic conductivity and ``h`` (m) the piezometric head.
The electroosmotic flow is described in the [Electroosmosis](@ref electroosmosis) section,
and the water flux in the sections [Water flux in one dimension](@ref water-flux-1d) and
[Water flow in two dimensions](@ref water-flow-2d). When a mechanical dispersion model is
assigned to the porous medium (keyword `dispersion` of [`PorousMedium`](@ref)), the flux
``\mathbf{J}_i`` also includes mechanical dispersion, which is described in the section
[Mechanical dispersion](@ref dispersion).

!!! note "Tortuosity factor"
    The tortuosity factor defined here multiplies the diffusion coefficient. In some formulations, the effective diffusion
    coefficient is defined as ``n D_i / \tau'`` with a tortuosity ``\tau' \ge 1``, the
    corresponding factor is ``\tau = 1 / \tau'``.

The pore-water concentrations ``c_i`` (mol m⁻³) of the ``N`` transported aqueous species and
the electric potential ``\phi`` are the primary unknowns. The mass balance of each species,
per unit bulk volume of the porous medium, is

```math
n \frac{\partial c_i}{\partial t} + \nabla \cdot \mathbf{J}_i = n r_i,
\qquad i = 1, \dots, N,
```

where ``r_i`` (mol m⁻³ s⁻¹) is the reactive source/sink term per unit volume of pore water.
The terms of the geochemical reactions computed by PhreeqcRM are not integrated together
with transport; they are evaluated in a separate step (see
[Coupling with geochemical reactions](@ref coupling)). In a model without PhreeqcRM, the
dissociation of water can instead be included in the transport equations
(see [Water dissociation](@ref water-dissociation)).

### [Mechanical dispersion](@id dispersion)

Mechanical dispersion arises from variations in pore-water velocity at the pore scale, 
which cause solutes to spread, preferentially along the direction of flow. 

Two dispersion models are available:

- [`Dispersivity`](@ref) uses the longitudinal and transverse dispersivities ``\alpha_L``
  and ``\alpha_T`` (m). The longitudinal and transverse mechanical dispersion coefficients
  per unit bulk area (m² s⁻¹) are the same for all species:

  ```math
  D_D^L = \alpha_L |\mathbf{q}|, \qquad D_D^T = \alpha_T |\mathbf{q}|.
  ```

- [`CompoundSpecific`](@ref) implements a compound-specific dispersion model (see
  [Rolle et al. (2018)](@ref model-references)), in which the transverse coefficient depends
  on the aqueous diffusion coefficient of each species. The coefficients of species ``i``
  per unit bulk area (m² s⁻¹) are

  ```math
  D_D^L = \frac{|\mathbf{q}| \, d}{2}, \qquad
  D_{D,i}^T = n D_i \left( \frac{Pe_i^2}{Pe_i + 2 + 4 \delta^2} \right)^\beta, \qquad
  Pe_i = \frac{v d}{D_i},
  ```

  where ``d`` (m) is the mean grain diameter, ``v = |\mathbf{q}|/n`` (m s⁻¹) the seepage
  velocity and ``Pe_i`` (–) the grain Péclet number. The parameter ``\delta`` (–) is the
  ratio of the length of a pore channel to its hydraulic radius, and ``\beta`` (–) is an
  empirical exponent that accounts for incomplete mixing in the pore channels. In SimEK, 
  the coefficients are multiplied by the porosity, so that they apply per unit bulk area.

In one dimension, only the longitudinal coefficient ``D_D^L`` is considered. 
In two dimensions, the longitudinal and transverse coefficients define the mechanical 
dispersion tensor for the species ``i`` (m² s⁻¹):

```math
\mathbf{D}_{D,i} = D_{D,i}^T \, \mathbf{I}
+ \left( D_D^L - D_{D,i}^T \right) \frac{\mathbf{q} \, \mathbf{q}^\mathsf{T}}{|\mathbf{q}|^2},
```

where ``\mathbf{I}`` is the identity tensor; in the [`Dispersivity`](@ref) model,
``D_{D,i}^T = D_D^T`` for all species. Mechanical dispersion is added to molecular diffusion
in the concentration-gradient term of the Nernst–Planck equation, but does not affect the
electromigration term:

```math
\mathbf{J}_i = -\left( D_i^* \mathbf{I} + \mathbf{D}_{D,i} \right) \nabla c_i
- D_i^* \frac{z_i F}{R T} c_i \nabla \phi + \mathbf{q} c_i,
```

where ``\mathbf{D}_{D,i}`` reduces to ``D_D^L`` in one dimension.

Mechanical dispersion transports the dissolved ions with the pore water and does not
contribute directly to their electromigration mobility (see the constitutive equations in
[Revil et al., 2011](@ref model-references)).
Electromigration, in contrast, describes the motion of ions relative to the water under an electric field. 
The ionic mobilities are related to the molecular diffusion coefficients through the Nernst–Einstein relation. 
Consequently, the electric conductivity ``\sigma`` (see [Electric potential](@ref electric-potential)) 
is independent of the water flux.

Because mechanical dispersion acts on each dissolved species, differences in their dispersive fluxes 
can give rise to an electric current. This current is balanced by the diffusion potential, which couples 
the dispersive transport of the ions through Coulombic interactions.

!!! note "Cross-coupled dispersion coefficients"
    In the absence of an applied electric current, the Coulombic interactions between
    dispersing ions can also be described without computing the electric potential
    ([Muniruzzaman et al., 2014](@ref model-references)). The potential gradient is
    eliminated by means of the zero-current condition, and the flux of species ``i`` is
    expressed as a function of the concentration gradients of all species ``j`` through
    cross-coupled dispersion coefficients ``D_{ij}`` (m² s⁻¹), defined along and
    perpendicular to the streamlines. This approach includes mechanical dispersion in both
    the concentration-gradient and the electromigration terms.

    In SimEK, the longitudinal and transverse coefficients of the [`CompoundSpecific`](@ref)
    model are calculated as in [Pérez-Illanes et al. (2025)](@ref model-references), but
    cross-coupled coefficients are not used because, as discussed above, mechanical
    dispersion does not contribute to the ionic mobilities. The Coulombic interactions are
    instead represented by the electromigration term, and the electric potential is computed
    together with the concentrations. This formulation is therefore also valid under an
    applied electric current and does not require a streamline-oriented grid. However, the
    accuracy of the dispersion tensor depends on the orientation of the grid with respect to
    the flow (see [Two-dimensional grids](@ref discretisation-2d)).


### [Electroosmosis](@id electroosmosis)

The electroosmotic flow per unit bulk area (m s⁻¹) is

```math
\mathbf{q}_{eo} = -k_{eo} \nabla \phi,
```

where ``k_{eo}`` (m² V⁻¹ s⁻¹) is the electroosmotic permeability of the medium
([`PorousMedium`](@ref)). By the Helmholtz–Smoluchowski equation with the porosity and
tortuosity terms introduced by Casagrande, ``k_{eo} = -\varepsilon \zeta n \tau / \mu``,
where ``\zeta`` is the zeta potential of the solid and ``\mu`` the viscosity of water
([Masi et al., 2017](@ref model-references)). For the negative zeta potential of most soils,
``k_{eo} > 0`` and water flows from the anode to the cathode.

### [Water flux in one dimension](@id water-flux-1d)

In one dimension, the conservation of the water volume in a saturated porous medium
requires a uniform water flux, ``\partial q / \partial x = 0``. Where the electric field
varies along the column, a pressure gradient develops, and the Darcy and electroosmotic
fluxes are not uniform separately. The integration of
``q = -K_h \partial h/\partial x - k_{eo} \partial\phi/\partial x`` over the column, for
uniform ``K_h`` and ``k_{eo}``, gives

```math
q = \frac{K_h}{L} \left[ h(0) - h(L) \right] + \frac{k_{eo}}{L} \left[ \phi(0) - \phi(L) \right],
```

where ``h(0)`` and ``h(L)`` are the heads specified at the boundaries. The first term is
the Darcy flux due to the hydraulic head gradient imposed across the column, which is
constant. The second term is
the electroosmotic flow, the mean of ``-k_{eo} \partial\phi/\partial x`` over the column;
without a hydraulic head gradient, the expression reduces to the one reported by
[Masi et al. (2017)](@ref model-references).

In a column that consists of layers ``j`` of length ``\ell_j`` (m), with hydraulic
conductivities ``K_{h,j}`` and electroosmotic permeabilities ``k_{eo,j}``, the same
expression is integrated over each layer. The mean hydraulic head gradient in layer ``j`` is
``-(q - k_{eo,j} \Delta\phi_j / \ell_j) / K_{h,j}``, where ``\Delta\phi_j`` (V) is the
difference between the potentials at the left and right ends of the layer. The integration
of the hydraulic head gradient over all layers, with the heads specified at the
boundaries, gives

```math
q = \frac{h(0) - h(L) + \sum_j \left( k_{eo,j} / K_{h,j} \right) \Delta\phi_j}
         {\sum_j \ell_j / K_{h,j}}.
```

The denominator is the hydraulic resistance of the layers in series. In the electroosmotic
term, each layer is weighted by its inverse hydraulic conductivity: electroosmosis in a
layer of low hydraulic conductivity induces a large pressure gradient, which drives the
water through the other layers. The expression requires a positive hydraulic conductivity in
all layers, and it reduces to the previous one in a uniform medium. In the discrete
equations, the sums run over the cells of the grid.

The water flux can be specified at an inflow boundary ([`Inflow`](@ref)), while it is zero 
at an impermeable boundary ([`NoFlux`](@ref)) and at the surface of a solid electrode 
([`Electrode`](@ref)). In one-dimensional models, the water flux 
throughout the column is then equal to the specified value. If it is zero, the pressure gradient 
induced by electroosmosis balances the electroosmotic flow. 
When using an ([`Inflow`](@ref)) boundary condition with a non-zero water flux, 
electroosmosis cannot be computed (not yet implemented).

The electroosmotic flow is computed from the potentials at the start of each time step and
held fixed over the step. In a uniform medium under voltage control, it depends only on the
potentials specified at the boundaries and is therefore constant. In an electroneutral
solution, the water flux carries no net charge and does not contribute to the current.

### [Water flow in two dimensions](@id water-flow-2d)

In two dimensions, the water flux is the sum of the Darcy flux and the electroosmotic flow,
``\mathbf{q} = -K_h \nabla h - k_{eo} \nabla \phi``. For incompressible pore water and a rigid solid
matrix, water-volume conservation requires ``\nabla \cdot \mathbf{q} = 0``. This condition yields the
steady-state flow equation:

```math
\nabla \cdot \left( K_h \nabla h + k_{eo} \nabla \phi \right) = 0,
```

where ``K_h`` and ``k_{eo}`` are uniform within each domain. To solve this equation, a flow condition
must be specified at each boundary of the model. The following options are available:

- **Specified head**: the piezometric head at the boundary is specified with the keyword
  `head` of [`Reservoir`](@ref), [`Outflow`](@ref) or [`Inflow`](@ref). The water flux through
  the boundary is then computed from the solution of the flow equation.
- **Specified water flux**: the water flux entering the domain, normal to the boundary, is
  specified with the keyword `water_flux` of [`Inflow`](@ref).
- **Impermeable boundary**: the water flux is zero ([`NoFlux`](@ref)). This condition is applied
  by default to the boundaries for which no condition is specified. It also applies to the surface of
  a solid electrode ([`Electrode`](@ref)).

If a water flux is specified at an [`Inflow`](@ref) boundary, the head must be specified at another
boundary, for example an [`Outflow`](@ref) boundary, so that water can leave the domain.

Assuming constant pore-water density and viscosity, the flow equation is linear in the hydraulic 
head and electric potential. The resulting water flow can therefore be decomposed into a Darcy-flow 
component and an electroosmotic component.

The Darcy flow is computed from ``\nabla \cdot (K_h \nabla h_D) = 0``, where ``h_D`` (m) is the head
due to Darcy flow, with the heads and water fluxes specified at the boundaries. It does not depend on
the electric potential or on the species concentrations. It is therefore computed only once, with
[`solve_flow!`](@ref), before the transport calculations, and remains constant in time.

The electroosmotic flow is driven by the electric field. It is computed by solving the flow equation 
with zero head at boundaries where the Darcy-flow head is specified, and zero water flux at the 
remaining boundaries. The electroosmotic water flux is given by:

```math
\mathbf{q}_{eo} = -k_{eo} \nabla \phi - K_h \nabla h_{eo},
```

where ``h_{eo}`` (m) is the head induced by electroosmosis. Where the electroosmotic permeability or
the electric field varies in space, for example at the interface between clay and sand, electroosmosis
alone would supply more or less water than it removes. Because water cannot accumulate, the pressure
changes and drives an additional flow, ``-K_h \nabla h_{eo}``, which restores the water balance. The
computation of the induced head requires a positive hydraulic conductivity in all domains.

Unlike the Darcy flow, the electroosmotic flow varies with time, because the electric potential changes
with the species concentrations. The electroosmotic flow is therefore updated at the start of each time
step and is assumed to be constant during the step, as assumed in one dimension.

### [Water dissociation](@id water-dissociation)

In electrokinetic remediation, electrolysis of water produces H⁺ at the anode and OH⁻ 
at the cathode. These ions recombine where the acidic and alkaline fronts meet. 
In models without PhreeqcRM, the reaction ``\mathrm{H_2O \rightleftharpoons H^+ + OH^-}`` can be 
included using the built-in reaction [`WaterDissociation`](@ref). In PhreeqcRM-coupled models, 
the equilibrium reaction is also applied during transport, allowing the ions to recombine where 
their fronts meet and improving convergence.

The recombination of H⁺ and OH⁻ is much faster than transport. With the rate constant measured at
25 °C, ``1.4 \times 10^{11}`` L mol⁻¹ s⁻¹ ([Eigen, 1972](@ref model-references)), the relaxation time
of the reaction is about ``4 \times 10^{-5}`` s in pure water. The two ions are therefore assumed to be
at local equilibrium:

```math
c_\mathrm{H} c_\mathrm{OH} = K_w,
```

where ``K_w = 10^{-\mathrm{p}K_w} \times 10^6`` (mol² m⁻⁶) is the ionic product of water,
expressed in terms of concentrations. Concentrations are used in place of activities, and
``\mathrm{p}K_w`` is not corrected for the temperature. In models coupled with PhreeqcRM, ``K_w`` is
instead equal to the product ``c_\mathrm{H} c_\mathrm{OH}`` computed by PhreeqcRM at each node at the
end of the previous coupling step, and therefore accounts for the temperature and the ionic strength.

The reaction changes ``c_\mathrm{H}`` and ``c_\mathrm{OH}`` by the same amount, therefore:

```math
n \frac{\partial (c_\mathrm{H} - c_\mathrm{OH})}{\partial t}
+ \nabla \cdot (\mathbf{J}_\mathrm{H} - \mathbf{J}_\mathrm{OH}) = 0.
```

This equation is solved for the difference ``c_\mathrm{H} - c_\mathrm{OH}``, from which the 
individual concentrations are computed using the equilibrium equation. With 
[`WaterDissociation`](@ref), the initial and boundary concentrations are adjusted in the same way 
to satisfy equilibrium while preserving the specified difference.

## [Electric potential](@id electric-potential)

The potential is described by one of three formulations, selected by the `potential`
argument of the model. The default formulation is [`Electroneutrality`](@ref).

### Poisson equation ([`Poisson`](@ref)) 

The electric potential is related to the charge density of the pore water by the Poisson
equation:

```math
-\nabla \cdot (\varepsilon_\mathrm{eff} \nabla \phi) = n F \sum_i z_i c_i,
\qquad \varepsilon_\mathrm{eff} = n \varepsilon_0 \varepsilon_r
```

where ``\varepsilon_\mathrm{eff}`` (F m⁻¹) is the effective permittivity of the medium,
``\varepsilon_0`` (F m⁻¹) the vacuum permittivity and ``\varepsilon_r`` (–) the relative
permittivity of the pore water.

Significant deviations from electroneutrality are restricted to regions whose characteristic
thickness is of the order of the Debye length, ``\lambda_D`` (m):

```math
\lambda_D = \sqrt{\frac{\varepsilon_0 \varepsilon_r R T}{F^2 \sum_i z_i^2 c_i}},
```

which is of the order of nanometres in natural pore waters. Where ``\lambda_D`` is much
smaller than the grid spacing ([`debye_ratio`](@ref)), the solution is electroneutral
outside thin boundary layers.

### Electroneutrality ([`Electroneutrality`](@ref)) 

When the Debye length is negligible compared with the macroscopic length scale of the
problem, the pore water is assumed to be locally electroneutral,
``\sum_i z_i c_i = 0``, and the electric potential is determined by the conservation of
charge:

```math
\nabla \cdot \mathbf{i} = 0, \qquad
\mathbf{i} = F \sum_i z_i \mathbf{J}_i
= -\sigma \nabla \phi - F \sum_i z_i \left( D_i^* \mathbf{I} + \mathbf{D}_{D,i} \right) \nabla c_i,
\qquad \sigma = \frac{F^2}{R T} \sum_i z_i^2 D_i^* c_i ,
```

where ``\mathbf{i}`` (A m⁻²) is the current density per unit bulk area of porous medium and
``\sigma`` (S m⁻¹) the bulk electric conductivity. The advective flux does not contribute to
the current density, because it is proportional to ``\sum_i z_i c_i``, which vanishes in an
electroneutral solution. If the mechanical dispersion tensor is the same for all species,
the dispersive term is proportional to ``\nabla \sum_i z_i c_i`` and vanishes as well; the
species-dependent transverse coefficients of the [`CompoundSpecific`](@ref) model, in
contrast, contribute to the current density in two dimensions.

Under the electroneutrality condition, which is generally satisfied at the macroscopic scale, 
the formulation gives the same potential as the Poisson equation, and it yields a 
better-conditioned system of equations. In the current-controlled operating mode, the
applied current density is a boundary condition of the potential equation, and the use of
this formulation is therefore mandatory if the current density is not zero (see
[Boundary conditions](@ref boundary-conditions)).

### Laplace equation with uniform conductivity ([`Laplace`](@ref))

In this formulation, the diffusion current is neglected and the electric conductivity is assumed to be uniform. The
current density is then given by Ohm's law, ``\mathbf{i} = -\sigma \nabla \phi``, and the
conservation of charge, ``\nabla \cdot (\sigma \nabla \phi) = 0``, reduces to the Laplace
equation

```math
\nabla^2 \phi = 0,
```

which is solved subject to the potentials specified at the boundaries. The potential is
therefore independent of the concentrations. In one dimension, the electric field,
``E = [\phi(0) - \phi(L)] / L``, is uniform and constant in time (constant field
approximation). Without applied current, the potential is specified at one boundary at
most, and the solution is a uniform potential: the species do not migrate, and each one is
transported independently, without Coulombic interactions.

The decoupling of the electric potential from the species concentrations results in linear
transport equations and generally improves numerical convergence. However, this formulation
does not enforce local charge conservation; the current density may vary spatially, and
electroneutrality may be violated as a result of the differential migration of species with
different mobilities. This formulation is primarily intended for comparison with analytical
solutions based on the constant-field approximation.

## [Boundary conditions](@id boundary-conditions)

The solution of the governing equations requires boundary conditions for the species
concentrations, the electric potential and the water flow. The conditions are assigned to
the named boundaries of the geometry (keyword `boundaries` of [`Model1D`](@ref) and
[`Model2D`](@ref)): `left` and `right` in one dimension, and in two dimensions the sides
`left`, `right`, `bottom` and `top` of the outer boundary, named parts of these sides, and
internal boundaries, such as the surfaces of electrodes. A boundary to which no condition is
assigned is [`NoFlux`](@ref).

### Reservoirs ([`Reservoir`](@ref))

One type of boundary condition for the concentrations is applied where the domain is in
contact with a reservoir, defined as a well-mixed solution of constant composition. In this
case, the concentrations at the boundary are specified as Dirichlet conditions,
``c_i = c_i^\mathrm{res}``, where ``c_i^\mathrm{res}`` (mol m⁻³) is the concentration of
species ``i`` in the reservoir. The composition of the reservoir is required to be
electroneutral.

In two dimensions, a `Reservoir` boundary can also represent an electrode well located within the modelled 
region. The well electrolyte is assumed to be continuously recirculated, maintaining a constant composition. 
Consequently, H⁺ and OH⁻ produced by water electrolysis are assumed not to enter the modelled region, while 
species reaching the well are removed. The hydraulic head and electric potential are uniform along the well boundary.

### [Electrode compartments](@id electrode-compartments)

A boundary of area ``A`` (m²) can be in contact with an electrode compartment
([`Compartment`](@ref)), defined as a well-mixed solution of volume ``V`` (m³). In two dimensions, a
compartment can also represent an electrode well inside the modelled region. The concentrations in the
compartment are assumed to be uniform, and change as a result of: i) the fluxes exchanged with the porous 
medium, ii) the supply of a solution (flushing) and, iii) water electrolysis:

```math
V \frac{\mathrm{d} c_i}{\mathrm{d} t} = \int_A \mathbf{J}_i \cdot \boldsymbol{\nu} \, \mathrm{d}A
+ (Q + Q_\mathrm{out}) \, c_{i,\mathrm{s}} - (Q + Q_\mathrm{in}) \, c_i + R_i,
```

where ``\boldsymbol{\nu}`` is the unit normal vector directed from the porous medium into the
compartment, ``Q`` (m³ s⁻¹) is the rate at which a solution with the concentrations
``c_{i,\mathrm{s}}`` (mol m⁻³) is supplied, and ``R_i`` (mol s⁻¹) is the production by electrolysis.

The volume of the compartment is constant. The compartment overflows if there is a net water flow
``Q_\mathrm{in}`` (m³ s⁻¹) from the porous medium into the compartment. It is refilled with the supplied
solution if there is a net water flow ``Q_\mathrm{out}`` (m³ s⁻¹) in the opposite direction.

By default, deionised water is supplied. Another composition can be specified to represent the
conditioning of the electrolyte, for example with an acid that neutralises the OH⁻ produced at the
cathode, or the delivery of reactants to the porous medium.

Electrolysis produces H⁺ at the anode and OH⁻ at the cathode,

```math
\mathrm{2\,H_2O \to O_2 + 4\,H^+ + 4\,e^-}, \qquad
\mathrm{2\,H_2O + 2\,e^- \to H_2 + 2\,OH^-},
```

at the rate ``R = |I| / F``, where ``I`` (A) is the current through the electrode; the gases are assumed
to escape. The anode is the electrode where the current enters the porous medium. If the current is
applied at one of two electrodes, it is equal at the other electrode. Otherwise, at a specified
potential, ``I`` is computed as the net ionic current across the boundary. The charge produced by
electrolysis is then equal to the charge transferred to the porous medium, and the compartment remains
electroneutral.

In the discrete equations, the compartment is represented by the nodes of its boundary, which have the
same concentrations. The mass balances of these nodes and of the compartment are summed. The control
volumes of the nodes also contain pore water, whose volume is usually negligible compared with ``V``.

### [Solid electrodes](@id solid-electrodes)

A solid (impermeable) electrode in direct contact with the porous medium can be represented using the 
[`Electrode`](@ref) boundary: 
``\mathbf{q} \cdot \boldsymbol{\nu} = 0``, where ``\boldsymbol{\nu}`` is the outward unit normal vector.
No pore-water composition is prescribed at the electrode surface; instead, it is determined by the species 
fluxes within the porous medium and across the electrode interface. The interfacial fluxes depend on how 
the electric current is transferred across the surface.

By default, the electrolysis reactions are not simulated (`electrolysis=false`), therefore the current 
is carried across the surface by the ions of the pore water, in proportion to their contribution 
to the electric conductivity:

```math
\mathbf{J}_i \cdot \boldsymbol{\nu} = \frac{z_i D_i c_i}{\sum_j z_j^2 D_j c_j} \,
\frac{\mathbf{i} \cdot \boldsymbol{\nu}}{F}.
```

With `electrolysis=true`, the current is transferred by water electrolysis, which produces H⁺ at the anode
and OH⁻ at the cathode (see [Electrode compartments](@ref electrode-compartments)). Their fluxes are given by

```math
\mathbf{J}_\mathrm{H} \cdot \boldsymbol{\nu} = \frac{\mathbf{i} \cdot \boldsymbol{\nu}}{F}
\quad \text{(anode)}, \qquad
\mathbf{J}_\mathrm{OH} \cdot \boldsymbol{\nu} = -\frac{\mathbf{i} \cdot \boldsymbol{\nu}}{F}
\quad \text{(cathode)},
```

and the surface is impermeable to all other species. The H⁺ and OH⁻ ions are released into the pore water
at the surface of the electrodes. Large pH changes can therefore develop close to the electrode, 
making the simulation unstable.

!!! "Experimental feature"
    Electrolysis at an [`Electrode`](@ref) (`electrolysis=true`) is an experimental feature. The
    tests verify the conservation of the species and of the electric charge, but the results have not been
    compared with experimental data or with other models.

In both cases, the specified potential corresponds to the pore-water potential at the electrode surface, 
as the overpotentials associated with electrode reactions are neglected. Other electrode reactions, 
such as metal deposition at the cathode, are not included.

In the discrete equations, the current density normal to the surface is computed at each node from the
fluxes of the ions in the porous medium. In two dimensions, the current density and the composition of the
pore water can therefore vary along the surface.

### Outflow boundary condition ([`Outflow`](@ref))

At the end of the domain, e.g., at the outlet of a column from which the effluent is collected, 
solute concentrations are not prescribed. Instead, solutes are assumed to leave the domain 
exclusively by advection, with no diffusive or electromigration flux across the boundary.

```math
\mathbf{J}_i \cdot \boldsymbol{\nu} = q_\mathrm{out} c_i,
```

where ``\boldsymbol{\nu}`` is the outward unit normal vector and ``q_\mathrm{out} \ge 0``
the water flux out of the domain. The diffusive and electromigration fluxes across the
boundary are therefore zero, as in the outlet condition of Danckwerts. A fixed concentration
at the outlet would instead produce a boundary layer, with a thickness of the order of
``D_i^* / q``, across which the concentration changes from the pore-water concentration to
the reservoir concentration.

The electric current across an outflow boundary is zero. In one dimension, the current density is
consequently zero along the column. This configuration describes flow-through experiments
without an applied electric field, in which the potential results from the different
mobilities of the ions (diffusion potential).

### Inflow boundary condition ([`Inflow`](@ref))

An inflow boundary represents an inlet through which an electrolyte of constant
composition enters the domain, such as the inlet of a column supplied by a pump.
Unlike at a [`Reservoir`](@ref) boundary, the fluxes of the species are specified instead of
the concentrations. The total flux of each species across the boundary is
determined by the **Danckwerts** boundary condition:

```math
\mathbf{J}_i \cdot \boldsymbol{\nu} = -q_\mathrm{in} c_{i,\mathrm{in}},
```

where ``q_\mathrm{in} \ge 0`` (m s⁻¹) is the water flux into the domain and
``c_{i,\mathrm{in}}`` (mol m⁻³) the concentration of species ``i`` in the inflowing water.
The concentration at the boundary results from the balance between this flux and the
diffusive and dispersive fluxes into the domain. A [`Reservoir`](@ref) at the inlet would
instead fix the concentration at the boundary, so that the solutes would also enter by
diffusion against the flow. The water flux into the domain is either specified or computed
from the head at the boundary. The composition of the inflowing water is required to be
electroneutral, and the electric current across the boundary is zero.

### Impermeable boundary ([`NoFlux`](@ref))

At an impermeable and electrically insulating boundary, the fluxes of solutes, water, and  electric current are zero:
``\mathbf{J}_i \cdot \boldsymbol{\nu} = 0``, ``\mathbf{q} \cdot \boldsymbol{\nu} = 0`` and
``\mathbf{i} \cdot \boldsymbol{\nu} = 0``.

### Operating mode

The system can be operated under either voltage control or current control. Under voltage
control, the electric potential is specified at the boundaries in contact with the
electrodes. Under current control, the potential is specified at one boundary, and a
current density ``i_\mathrm{app}`` (A m⁻²) is applied at another one:

```math
\mathbf{i} \cdot \boldsymbol{\nu}_\mathrm{in} = i_\mathrm{app},
```

where ``\boldsymbol{\nu}_\mathrm{in}`` is the unit normal vector pointing into the domain.
The applied current density is positive at the anode, where the current enters the domain,
and negative at the cathode. In one dimension, the current density is consequently uniform
along the column, and the potential at the boundary where the current is applied is part of
the solution.

In two dimensions, the potential ``\phi_\mathrm{el}`` (V) of the electrode is assumed to be uniform
along the boundary ``\Gamma``, and ``i_\mathrm{app}`` is the average current density over its surface:

```math
\phi = \phi_\mathrm{el} \quad \text{on } \Gamma, \qquad
\int_\Gamma \mathbf{i} \cdot \boldsymbol{\nu}_\mathrm{in} \, \mathrm{d}\Gamma = i_\mathrm{app} A,
```

where ``A`` (m²) is the area of the boundary. The potential ``\phi_\mathrm{el}`` is part of the solution,
and the current density can vary along the boundary. If ``i_\mathrm{app} = 0``, the current density is
instead zero at every point of the boundary, and the potential can vary along it.

A system without an externally applied current can be represented either as a particular case of 
current control, with ``i_\mathrm{app} = 0``, or by electrically insulating boundaries (inflow,
outflow and impermeable boundaries). The current density is then zero throughout the column,
and the electric field arises solely from the diffusion potential generated by Coulombic
interactions between ions with different mobilities. With the [`Laplace`](@ref) formulation
(uniform conductivity), the potential is instead uniform, and each species is transported
independently.

### [Reference potential](@id reference-potential)

If the potential is not specified at any boundary, a reference potential of zero is
assigned to a single node, called the reference node. By default, the reference node is a
node of the first outflow boundary or, in the absence of an outflow boundary, a node of the
first boundary (the left boundary in one dimension). Alternatively, the keyword `reference`
of [`Model1D`](@ref) and [`Model2D`](@ref) assigns the reference node to the node nearest to
a given coordinate ``x`` or point ``(x, y)``. Since a change of the reference node shifts the
potential by a constant, it does not affect the concentrations.


## [Discretisation](@id discretisation)

The equations are discretised in space by the vertex-centred finite-volume method of
[VoronoiFVM.jl](https://github.com/WIAS-PDELib/VoronoiFVM.jl): each node is surrounded by a
control volume, and the fluxes are evaluated on the edges between neighbouring nodes. The
Nernst–Planck flux of species ``i`` from node ``k`` to node ``l`` at distance ``h_{kl}`` is
approximated by the Scharfetter–Gummel expression ([`sg_flux`](@ref))

```math
J_{i,kl} = \frac{D_{h,i}}{h_{kl}} \left[ B(x_{i,kl})\, c_{i,k} - B(-x_{i,kl})\, c_{i,l} \right],
\qquad x_{i,kl} = \frac{D_i^*}{D_{h,i}} \frac{z_i F}{R T} \Delta\phi_{kl} - \frac{q_{kl} h_{kl}}{D_{h,i}},
\qquad B(x) = \frac{x}{e^x - 1},
```

where ``D_{h,i} = D_i^* + D_{D,i}`` is the hydrodynamic dispersion coefficient along the
edge, with ``D_{D,i} = D_D^L`` in one dimension, ``\Delta\phi_{kl} = \phi_l - \phi_k`` and
``q_{kl}`` the water flux from ``k`` to ``l``
([`SimEK.species_edge_flux`](@ref)). The factor ``D_i^* / D_{h,i}`` in ``x_{i,kl}``
ensures that the electromigration term contains the effective diffusion coefficient only;
without mechanical dispersion, ``D_{h,i} = D_i^*``. The expression is exact for a constant
flux, a linear potential and a constant water flux along the edge. It reduces to central differences where diffusion dominates and to
upwinding where electromigration or advection dominates.

The modelled region may consist of several domains with different properties of the porous
medium, for example layers of sand and clay. Each cell of the grid is assigned to one domain,
and the boundaries of the domains are nodes (one dimension) or edges (two dimensions) of the
grid ([`mesh`](@ref)). The flux along an edge is computed with the properties of the cell
that contains the edge, and the storage term of a node is the sum of the contributions of the
parts of its control volume that lie in the adjacent cells, each with the porosity of its
cell. Because the pore-water concentrations and the potential are defined at the nodes, they
are continuous at an interface between domains, and the fluxes across the interface are
conserved.

### [Two-dimensional grids](@id discretisation-2d)

In two dimensions, the cells of the grid are triangular elements, and the control volume of a node is
bounded by the perpendicular bisectors of the edges that meet at the node (Voronoi cell).
The flux between nodes ``k`` and ``l`` crosses the face shared by their control volumes, of
length ``\sigma_{kl}`` (m). Each element that contains the edge contributes the part of the
face that lies within it, computed with the properties of its domain and with its water
flux. On a boundary-conforming Delaunay grid, the coefficients ``\sigma_{kl} / h_{kl}`` are
non-negative, which is required for the concentrations to remain non-negative
([`Grid`](@ref)).

The interior of the internal boundaries is excluded from the grid, and the edges along their
perimeter are boundary edges. A circular boundary is approximated by an inscribed polygon with at
least 24 sides.

The flow equation is discretised on the same grid. The head and the electric potential are
interpolated linearly within each element, so that the water flux of an element,
``-K_h \nabla h - k_{eo} \nabla \phi``, is uniform, and its component along an edge, ``q_{kl}``,
equals the discrete water flux of the flow equation between the two nodes. The water fluxes in the
transport equations therefore satisfy the water balance of each control volume exactly.

The mechanical dispersion coefficient along an edge is the projection of the tensor
``\mathbf{D}_{D,i}`` of the element onto the edge ([`SimEK.edge_dispersion`](@ref)), as in
the simplified formulation of MODFLOW 6 ([Langevin et al., 2022](@ref model-references)):

```math
D_{D,i} = D_D^L \cos^2\theta + D_{D,i}^T \sin^2\theta,
```

where ``\theta`` is the angle between the edge and the Darcy flux. The dispersive flux is
thus computed from the concentration gradient along the edge only, and the off-diagonal terms
of the tensor are neglected. This approximation has the following limitations:

- The tensor is represented exactly only where the edges are parallel or perpendicular to the
  flow. A tensor-product grid aligned with the main direction of flow is therefore
  recommended.
- On a tensor-product grid with the flow inclined at an angle ``\theta`` to the ``x`` axis,
  the transverse coefficient is overestimated, and the longitudinal coefficient
  underestimated, by ``2 (D_D^L - D_{D,i}^T) \sin^2\theta \cos^2\theta``. For
  ``D_D^L = 10\, D_{D,i}^T``, the transverse coefficient is overestimated by about 14 % at
  ``\theta`` = 5° and by about 50 % at ``\theta`` = 10°.
- On a triangular grid, the representation is approximate for any direction of flow, because
  the edges have various orientations.

Where the flow is inclined to the edges, the numerical dispersion of the advective flux also
increases transverse mixing. This effect is reduced by refining the grid.

### [Time integration](@id time-integration)

The spatial discretisation yields a system of ordinary differential equations for the concentrations. This
system is coupled with algebraic equations for the electric potential, because the potential equation
contains no storage term. The coupled system is integrated in time with a step size that is adapted
automatically to satisfy the error tolerances, which are specified by the keywords `reltol` and `abstol` of
[`run!`](@ref). The electric potential is excluded from the error control because it is computed from 
the species concentrations at each time step, so its accuracy is determined by the accuracy of the 
concentrations.

Two integration methods from [OrdinaryDiffEq.jl](https://github.com/SciML/OrdinaryDiffEq.jl) are available:
the Rosenbrock method `Rodas5P` and the backward differentiation formulas `FBDF`. They are selected with the
keyword `solver` of [`run!`](@ref). Both methods are implicit and are therefore suitable for stiff systems,
such as the system formed by the transport and potential equations. They use the same error tolerances and
the same linear solvers, which are described in [Linear solvers](@ref linear-solvers).

`Rodas5P` (default) is a fifth-order, linearly implicit one-step method. The solution at each new time 
is computed using only the solution at the current time. Each step requires a fixed number of linear 
system solves and does not involve Newton iterations. Since previous time-step solutions are not required, 
the step size can vary freely between steps. This makes the method suitable for simulating sharp fronts moving 
by electromigration. However, the Jacobian matrix must be recomputed at every time step. When using the direct 
linear solver, the species mass balances are satisfied to within round-off error.

`FBDF` is a multistep method, in which the solution at the new time is computed from the solutions at several
previous times. Both the order of the method, which varies between 1 and 5, and the step size are adapted to
the solution. Each time step requires the solution of a nonlinear system by Newton's method. The Jacobian
matrix is reused in successive iterations and time steps as long as the iterations converge sufficiently
fast. If the solution varies slowly, long time steps can therefore be taken at a low computational cost. If
the solution changes rapidly, for example during the passage of a sharp front, both the order and the step
size are reduced. The Newton iterations are terminated when the estimated error is below a specified
tolerance. The mass balance of each species is therefore satisfied only to within this tolerance, with
relative errors typically of the order of `reltol`.

### [Linear solvers](@id linear-solvers)

Two methods are available to solve the linear systems that arise at each time step: a direct method and
an iterative method. They are selected with the keyword `linear_solver` of [`run!`](@ref). The matrix of
these systems results from the linearisation of the discretised transport and potential equations. It
combines the Jacobian matrix with the storage terms, whose contribution depends on the time step. Since
the fluxes connect only neighbouring nodes, the matrix is sparse.

The direct method (`:direct`, default) is based on the LU factorisation of the matrix, which is computed by
[UMFPACK](https://github.com/JuliaSparse/SparseArrays.jl). It requires no iterations and can be used with
all formulations of the electric potential. In two dimensions, however, the factors contain many more
nonzero entries than the original matrix. The run time and the memory requirements therefore increase
rapidly with the number of nodes.

The iterative method (`:iterative`) is the generalised minimal residual method (GMRES;
[Saad and Schultz, 1986](@ref model-references)), as implemented in
[Krylov.jl](https://github.com/JuliaSmoothOptimizers/Krylov.jl). It computes successive approximations of
the solution and does not require the factorisation of the complete matrix. The number of iterations is
reduced by a preconditioner, which provides an approximate solution of the system at a low computational
cost. This approximate solution is computed in two steps. First, the concentrations are computed using an
incomplete LU factorisation, in which no additional nonzero entries are introduced. In this step, the
dependence of the concentrations on the electric potential is neglected. The electric potential is then
computed from the potential equation with these concentrations. The LU factorisation used in the second
step is complete, but its cost is low because the potential equation has only one unknown per node.

The iterations are terminated when the norm of the preconditioned residual has decreased by a factor of
``10^6``. In this norm, the concentrations and the electric potential are divided by their characteristic
values, so that their residuals are comparable. If the criterion is not satisfied within 200 iterations,
the system is solved by the direct method. Since the solution obtained by GMRES is approximate, the accuracy
of the species mass balances also depends on this tolerance.

The number of iterations depends on the time step, because the preconditioner neglects the effect of the
electric potential on the concentrations. This effect is small if the time step is short compared with the
time required by the ions to migrate between neighbouring nodes. In this case, a few iterations are
sufficient, whereas more iterations are required for longer time steps. In the [`Poisson`](@ref)
formulation, the effect is small only if the time step is shorter than the charge relaxation time
([`charge_relaxation_time`](@ref)), which is of the order of ``10^{-9}`` s. The iterative method is
therefore not available with this formulation.

### [Steady state](@id steady-state)

The steady state can also be computed directly using Newton's method, without time integration
([`steady_state!`](@ref)). The mass balance of each species reduces to 
``\nabla \cdot \mathbf{J}_i + r_i = 0``.

Since the reactions conserve charge (``\sum_i z_i r_i = 0``), the sum of these mass balances
weighted by the charge numbers gives

```math
\nabla \cdot \sum_i z_i \mathbf{J}_i = 0,
```

which is the potential equation of the [`Electroneutrality`](@ref) formulation. This
equation is therefore linearly dependent on the mass balances, and the system is singular.
It is replaced by local electroneutrality, ``\sum_i z_i c_i = 0``, which is imposed by a
penalty term in the same way as the specified boundary values. The [`Poisson`](@ref) and
[`Laplace`](@ref) formulations are implemented unchanged.

Newton's method requires an initial estimate close to the solution. The steady state is
therefore computed by continuation: the effective diffusion coefficients are changed in steps
from their arithmetic mean in the domain, ``\bar{D}^*`` (m² s⁻¹), to the values of the
species, ``D_i^*(\lambda) = (1 - \lambda)\, \bar{D}^* + \lambda D_i^*`` with ``\lambda``
increasing from 0 to 1, and each step starts from the solution of the previous one. In two
dimensions, the transverse dispersion coefficients of the species are changed in the same way
from their mean to their own values. For ``\lambda = 0`` and without applied current, the
diffusion potential vanishes, and Newton's method converges from the current state of the
model.

The steady-state equations can also admit non-physical solutions with negative concentrations. To prevent convergence to a non-physical solution, the Newton update is damped so that no concentration can decrease by more than 99% of its current value in a single iteration. Starting from non-negative concentrations, this constraint ensures that all subsequent iterates remain non-negative, preventing convergence to a solution with negative concentrations.
The iteration terminates when the update of each unknown is smaller than ``10^{-10}`` times its characteristic scale,
i.e., the largest concentration of the species or ``R T / F`` for the potential.

The function [`steady_state!`](@ref) cannot be used if the model is coupled with PhreeqcRM, because the
reactions are computed separately from transport at each coupling step. It also cannot be used if the model
contains electrode compartments ([`Compartment`](@ref)) or solid electrodes ([`Electrode`](@ref)). In these
cases, the simulation is performed by time integration with [`run!`](@ref).

The electroosmotic flow and the electric potential at steady state depend on each other, and they are computed by Picard iteration. In each iteration, the transport equations are solved by Newton's method with a constant electroosmotic flow, which is then updated from the resulting electric potential. The iteration terminates when the change of each unknown between two successive iterations is not larger than ``10^{-8}`` times its characteristic scale. In a uniform column with fixed potentials at both boundaries, the electroosmotic flow is constant, and no iteration is required.

For a unique steady state to exist, species must be exchanged across the boundaries, either through a reservoir boundary or through water flow. In a closed system, the steady-state concentrations instead depend on the initial total amounts of each species.


## [Coupling with geochemical reactions](@id coupling)

The characteristic times of the geochemical reactions can span several orders
of magnitude, and the appropriate description of each reaction therefore 
depends on its rate relative to the rates of the transport processes. Reactions that 
are much faster than transport, such as acid–base and most aqueous complexation reactions, 
can be described under the local chemical equilibrium assumption. In contrast, reactions whose time
scales are comparable to or longer than the time scale of transport, as is often the case for mineral
dissolution and precipitation, are required to be described by kinetic rate laws
([Masi et al., 2019](@ref model-references)). 

Both equilibrium and kinetic descriptions are supported by SimEK through 
[PhreeqcRM](https://phreeqc-dev.github.io/phreeqcrm/), which allows both types of reactions 
to be included in the same simulation. The reactions are evaluated in every node and are
coupled with transport by the sequential non-iterative approach. The simulated period is
divided into coupling steps ``\Delta t_c``, and the following operations are performed in
each step:

1. the transport equations are integrated from ``t`` to ``t + \Delta t_c`` without
   reactions, except for the [dissociation of water](@ref water-dissociation);
2. the concentrations of the transported species are passed to PhreeqcRM, which integrates
   the kinetic reactions over ``\Delta t_c`` and establishes equilibrium in every node;
3. the concentrations of the transported species are replaced by the concentrations
   computed by PhreeqcRM after the reactions.

Only the aqueous species are exchanged between the transport model and PhreeqcRM. Minerals,
ion exchangers, surface sites and the other reactants defined in the PHREEQC input are
only stored in the PhreeqcRM cells and are therefore not transported. 

The behaviour at the boundary nodes depends on the boundary condition. 
The concentrations at the nodes of the reservoirs are not modified by the reactions, 
so that these nodes retain the prescribed composition of the reservoirs. 
The nodes of the electrode compartments, in contrast, react in the same manner as the pore water. 
At an inflow boundary, the composition of the entering water is defined by a PHREEQC solution;
its concentrations are computed by PhreeqcRM when the model is created and remain constant 
during the simulation.

Two further operations are performed to maintain the consistency of the coupled solution.
Small negative concentrations, which may be produced by the time integration of the
transport equations and have no physical meaning, are set to zero before they are passed
to PhreeqcRM. Furthermore, since the electric potential depends on the concentrations, it
is computed again at the output times from the concentrations obtained after the
reactions, so that the reported potential is consistent with the reported concentrations.

The splitting error decreases in proportion to ``\Delta t_c``. It is largest at sharp
reaction fronts, such as an acid front advancing in a carbonate medium. A suitable coupling 
step can be selected by comparing the results with those obtained using a shorter step.

Each PhreeqcRM cell contains 1 L of pore water; the amounts of minerals and other reactants
in the PHREEQC input are therefore per litre of pore water. Concentrations are exchanged as
concentrations of aqueous species, in mol per m³ of pore water (equal to mmol L⁻¹), so that
the amounts of the components are conserved by the transfer.

## [References](@id model-references)

- Acar, Y.B., Alshawabkeh, A.N., 1993. Principles of electrokinetic remediation. Environ. Sci. Technol. 27, 2638–2647. [https://doi.org/10.1021/es00049a002](https://doi.org/10.1021/es00049a002)
- Eigen, M., 1972. Immeasurably fast reactions. Nobel Lecture, 11 December 1967. In: Nobel Lectures, Chemistry 1963–1970. Elsevier, Amsterdam, pp. 170–203. [https://www.nobelprize.org/prizes/chemistry/1967/eigen/lecture/](https://www.nobelprize.org/prizes/chemistry/1967/eigen/lecture/)
- Langevin, C.D., Provost, A.M., Panday, S., Hughes, J.D., 2022. Documentation for the MODFLOW 6 Groundwater Transport Model. U.S. Geological Survey Techniques and Methods, book 6, chap. A61, 56 pp. [https://doi.org/10.3133/tm6A61](https://doi.org/10.3133/tm6A61)
- Masi, M., 2017. Electrokinetic remediation of heavy metal-contaminated marine sediments: experiments and modelling. PhD dissertation, University of Pisa. ISBN 978-88-90228-92-6. [https://doi.org/10.13131/unipi/etd/01122017-120456](https://doi.org/10.13131/unipi/etd/01122017-120456)
- Masi, M., Ceccarini, A., Iannelli, R., 2017. Multispecies reactive transport modelling of electrokinetic remediation of harbour sediments. J. Hazard. Mater. 326, 187–196. [https://doi.org/10.1016/j.jhazmat.2016.12.032](https://doi.org/10.1016/j.jhazmat.2016.12.032)
- Masi, M., Paz-Garcia, J.M., Gomez-Lahoz, C., Villen-Guzman, M., Ceccarini, A., Iannelli, R., 2019. Modeling of electrokinetic remediation combining local chemical equilibrium and chemical reaction kinetics. J. Hazard. Mater. 371, 728–733. [https://doi.org/10.1016/j.jhazmat.2019.03.014](https://doi.org/10.1016/j.jhazmat.2019.03.014)
- Muniruzzaman, M., Haberer, C.M., Grathwohl, P., Rolle, M., 2014. Multicomponent ionic dispersion during transport of electrolytes in heterogeneous porous media: Experiments and model-based interpretation. Geochim. Cosmochim. Acta 141, 656–669. [https://doi.org/10.1016/j.gca.2014.06.020](https://doi.org/10.1016/j.gca.2014.06.020)
- Parkhurst, D.L., Wissmeier, L., 2015. PhreeqcRM: A reaction module for transport simulators based on the geochemical model PHREEQC. Adv. Water Resour. 83, 176–189. [https://doi.org/10.1016/j.advwatres.2015.06.001](https://doi.org/10.1016/j.advwatres.2015.06.001)
- Pérez-Illanes, R., Langevin, C.D., Muniruzzaman, M., Rolle, M., 2025. Incorporating electrostatic coupling effects into multispecies solute transport simulations with MODFLOW. Groundwater 64, 210–222. [https://doi.org/10.1111/gwat.70033](https://doi.org/10.1111/gwat.70033)
- Reddy, K.R., Cameselle, C., 2009. Electrochemical Remediation Technologies for Polluted Soils, Sediments and Groundwater. John Wiley & Sons, Hoboken, NJ. [https://doi.org/10.1002/9780470523650](https://doi.org/10.1002/9780470523650)
- Revil, A., Woodruff, W.F., Lu, N., 2011. Constitutive equations for coupled flows in clay materials. Water Resour. Res. 47, W05548. [https://doi.org/10.1029/2010WR010002](https://doi.org/10.1029/2010WR010002)
- Rolle, M., Sprocati, R., Masi, M., Jin, B., Muniruzzaman, M., 2018. Nernst–Planck-based description of transport, Coulombic interactions, and geochemical reactions in porous media: Modeling approach and benchmark experiments. Water Resour. Res. 54, 3176–3195. [https://doi.org/10.1002/2017WR022344](https://doi.org/10.1002/2017WR022344)
- Saad, Y., Schultz, M.H., 1986. GMRES: A generalized minimal residual algorithm for solving nonsymmetric linear systems. SIAM J. Sci. Stat. Comput. 7, 856–869. [https://doi.org/10.1137/0907058](https://doi.org/10.1137/0907058)
- Sprocati, R., Masi, M., Muniruzzaman, M., Rolle, M., 2019. Modeling electrokinetic transport and biogeochemical reactions in porous media: A multidimensional Nernst–Planck–Poisson approach with PHREEQC coupling. Adv. Water Resour. 127, 134–147. [https://doi.org/10.1016/j.advwatres.2019.03.011](https://doi.org/10.1016/j.advwatres.2019.03.011)
- Sprocati, R., Gallo, A., Sethi, R., Rolle, M., 2021. Electrokinetic delivery of reactants: Pore water chemistry controls transport, mixing, and degradation. Environ. Sci. Technol. 55, 719–729. [https://doi.org/10.1021/acs.est.0c06054](https://doi.org/10.1021/acs.est.0c06054)