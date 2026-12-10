# Properties of electrolyte solutions: length and time scales of the electric charge, and
# conductivity.

@doc raw"""
    debye_length(c, z; εr=WATER_RELATIVE_PERMITTIVITY, T=298.15)

Return the Debye length ``\lambda_D`` (m) of an aqueous solution, given the concentrations
``c_i`` (mol m⁻³, `c`) and the charge numbers ``z_i`` (–, `z`) of the species, the
relative permittivity ``\varepsilon_r`` (–, `εr`) and the temperature ``T`` (K, `T`):

```math
\lambda_D = \sqrt{\frac{\varepsilon_0 \varepsilon_r R T}{F^2 \sum_i z_i^2 c_i}}
```

where ``\varepsilon_0`` (F m⁻¹) is the vacuum permittivity, ``R`` (J mol⁻¹ K⁻¹) the gas
constant and ``F`` (C mol⁻¹) the Faraday constant.

In a porous medium, ``\varepsilon_r`` is the relative permittivity of the pore water; in
the bulk form of the Poisson equation, it corresponds to
``\varepsilon_\mathrm{eff} / (n \varepsilon_0)``.
"""
function debye_length(c, z; εr=WATER_RELATIVE_PERMITTIVITY, T=298.15)
    s = sum(zi^2 * ci for (zi, ci) in zip(z, c))
    return sqrt(VACUUM_PERMITTIVITY * εr * GAS_CONSTANT * T / (FARADAY^2 * s))
end

@doc raw"""
    conductivity(c, z, D; T=298.15)

Return the electric conductivity ``\sigma`` (S m⁻¹) of an aqueous solution, given the
concentrations ``c_i`` (mol m⁻³, `c`), the charge numbers ``z_i`` (–, `z`) and the
diffusion coefficients ``D_i`` (m² s⁻¹, `D`) of the species and the temperature ``T``
(K, `T`). The conductivity is computed from the Nernst–Einstein relation:

```math
\sigma = \frac{F^2}{R T} \sum_i z_i^2 D_i c_i
```

where ``F`` (C mol⁻¹) is the Faraday constant and ``R`` (J mol⁻¹ K⁻¹) the gas constant.
If the effective diffusion coefficients ``D_i^* = n \tau D_i`` of a porous medium are
given instead of ``D_i``, the result is the bulk conductivity of the water-saturated
medium.
"""
function conductivity(c, z, D; T=298.15)
    return FARADAY^2 / (GAS_CONSTANT * T) * sum(zi^2 * Di * ci for (zi, Di, ci) in zip(z, D, c))
end

@doc raw"""
    charge_relaxation_time(c, z, D; εr=WATER_RELATIVE_PERMITTIVITY, T=298.15)

Return the charge (dielectric) relaxation time ``t_\mathrm{r}`` (s) of an aqueous solution,
defined as the characteristic time over which a local deviation from electroneutrality
decays:

```math
t_\mathrm{r} = \frac{\varepsilon_0 \varepsilon_r}{\sigma}
```

where ``\varepsilon_0`` (F m⁻¹) is the vacuum permittivity, ``\varepsilon_r`` (–, `εr`) the
relative permittivity and ``\sigma`` (S m⁻¹) the electric conductivity. The conductivity is
computed by [`conductivity`](@ref) from the concentrations `c` (mol m⁻³), the charge
numbers `z` (–), the diffusion coefficients `D` (m² s⁻¹) and the temperature `T` (K).
"""
function charge_relaxation_time(c, z, D; εr=WATER_RELATIVE_PERMITTIVITY, T=298.15)
    return VACUUM_PERMITTIVITY * εr / conductivity(c, z, D; T)
end
