# Mechanical dispersion models

"""
    DispersionModel

`DispersionModel` is the abstract type of the mechanical dispersion models, which are
assigned to a porous medium with the keyword `dispersion` of [`PorousMedium`](@ref). Two
models are available: [`Dispersivity`](@ref), based on longitudinal and transverse
dispersivities, and [`CompoundSpecific`](@ref), the compound-specific model used by Rolle et
al. (2018).
"""
abstract type DispersionModel end

@doc raw"""
    Dispersivity(; longitudinal, transverse=0.0)

Describe mechanical dispersion by the longitudinal and transverse dispersivities
``\alpha_L`` and ``\alpha_T`` (m), given by `longitudinal` and `transverse`. The
longitudinal and transverse mechanical dispersion coefficients per unit bulk area
(m² s⁻¹) are

```math
D_D^L = \alpha_L |q|, \qquad D_D^T = \alpha_T |q|,
```

where ``|q|`` (m s⁻¹) is the magnitude of the water flux. The coefficients are the same for
all species. These coefficients are added to the effective diffusion coefficient of each
species in the concentration-gradient term of the Nernst–Planck flux, and not in the
electromigration term (see [Mechanical dispersion](@ref dispersion)). In one-dimensional
models, only the longitudinal coefficient is used.

# Example
A sand with a longitudinal dispersivity of 1 mm:
```julia
medium = PorousMedium(; porosity=0.35, tortuosity=0.6, hydraulic_conductivity=1.0e-4,
                      dispersion=Dispersivity(; longitudinal=1.0e-3))
```
"""
struct Dispersivity <: DispersionModel
    longitudinal::Float64
    transverse::Float64
    function Dispersivity(; longitudinal::Real, transverse::Real=0.0)
        0 <= longitudinal < Inf ||
            throw(ArgumentError("The longitudinal dispersivity must be finite and non-negative, got $longitudinal"))
        0 <= transverse < Inf ||
            throw(ArgumentError("The transverse dispersivity must be finite and non-negative, got $transverse"))
        return new(longitudinal, transverse)
    end
end

@doc raw"""
    CompoundSpecific(; grain_size, δ=6.0, β=0.5)

Describe mechanical dispersion by the compound-specific model used by Rolle et al. (2018,
Eqs. 7 and 8), in which the transverse coefficient depends on the aqueous diffusion
coefficient of the species. The longitudinal and transverse mechanical dispersion
coefficients of species ``i`` per unit bulk area (m² s⁻¹) are

```math
D_D^L = \frac{|q| \, d}{2}, \qquad
D_{D,i}^T = n D_i \left( \frac{Pe_i^2}{Pe_i + 2 + 4 \delta^2} \right)^\beta, \qquad
Pe_i = \frac{v d}{D_i},
```

where ``|q|`` (m s⁻¹) is the magnitude of the water flux, ``v = |q|/n`` (m s⁻¹) the seepage
velocity, ``n`` (–) the porosity, ``D_i`` (m² s⁻¹) the aqueous diffusion coefficient of the
species, ``d`` (m, `grain_size`) the mean grain diameter and ``Pe_i`` (–) the grain Péclet
number. The parameter ``\delta`` (–) is the ratio of the length of a pore channel to its
hydraulic radius, and ``\beta`` (–), with ``0 < \beta \le 1``, is an empirical exponent that
accounts for incomplete mixing in the pore channels. 

The mechanical dispersion coefficients are added to the effective diffusion coefficient of
each species in the concentration-gradient term of the Nernst–Planck flux, and not in the
electromigration term (see [Mechanical dispersion](@ref dispersion)). In one-dimensional
models, only the longitudinal coefficient is used, and the model is therefore equivalent to a
[`Dispersivity`](@ref) with ``\alpha_L = d/2``.

# Example
Glass beads with a mean diameter of 1.25 mm, with the value of ``\delta`` adopted by Rolle
et al. (2018):
```julia
medium = PorousMedium(; porosity=0.41, tortuosity=0.41, hydraulic_conductivity=1.27e-2,
                      dispersion=CompoundSpecific(; grain_size=1.25e-3, δ=6.2))
```
"""
struct CompoundSpecific <: DispersionModel
    grain_size::Float64
    δ::Float64
    β::Float64
    function CompoundSpecific(; grain_size::Real, δ::Real=6.0, β::Real=0.5)
        0 < grain_size < Inf || throw(ArgumentError("The grain size must be finite and positive, got $grain_size"))
        0 < δ < Inf || throw(ArgumentError("The parameter δ must be finite and positive, got $δ"))
        0 < β <= 1 || throw(ArgumentError("The exponent β must satisfy 0 < β ≤ 1, got $β"))
        return new(grain_size, δ, β)
    end
end

@doc raw"""
    longitudinal_dispersivity(dispersion) -> Float64

Return the longitudinal dispersivity, ``\alpha_L`` (m), corresponding to the model's
longitudinal mechanical dispersion coefficient, ``D_D^L = \alpha_L |q|``.

For a [`Dispersivity`](@ref) model, ``\alpha_L`` is the given longitudinal dispersivity. For
a [`CompoundSpecific`](@ref) model, ``\alpha_L = d/2``, where ``d`` is the grain diameter.
Without mechanical dispersion (`nothing`), ``\alpha_L = 0``. Because both models use the
same equation, ``D_D^L = \alpha_L |q|``, for the longitudinal coefficient, the transport
equations store only ``\alpha_L`` and compute ``D_D^L`` from the local water flux.
"""
longitudinal_dispersivity(::Nothing) = 0.0
longitudinal_dispersivity(m::Dispersivity) = m.longitudinal
longitudinal_dispersivity(m::CompoundSpecific) = m.grain_size / 2

@doc raw"""
    longitudinal_dispersion(dispersion, q) -> Float64

Return the model's longitudinal mechanical dispersion coefficient, ``D_D^L`` (m² s⁻¹, per
unit bulk area), for the water flux `q` (m s⁻¹).
"""
longitudinal_dispersion(m::Union{DispersionModel,Nothing}, q::Real) = longitudinal_dispersivity(m) * abs(q)

@doc raw"""
    transverse_dispersion(dispersion, q, D, n) -> Float64

Return the model's transverse mechanical dispersion coefficient, ``D_{D,i}^T`` (m² s⁻¹, per
unit bulk area), for the water flux `q` (m s⁻¹), the aqueous diffusion coefficient `D`
(m² s⁻¹) of species ``i`` and the porosity `n` (–).

For a [`Dispersivity`](@ref) model, the coefficient is ``\alpha_T |q|`` and does not depend
on the species. For a [`CompoundSpecific`](@ref) model, the coefficient depends on the
species through its grain Péclet number, ``Pe_i = v d / D``. For a species with ``D = 0``,
which is not transported by diffusion, the Péclet number is infinite and the equation
cannot be evaluated. The function then returns
the value that the coefficient approaches as ``D`` tends to zero: ``D_{D,i}^T = 0`` for
``\beta < 1``, and ``D_{D,i}^T = |q| d`` for ``\beta = 1``. Without mechanical dispersion
(`nothing`), the coefficient is zero.
"""
transverse_dispersion(::Nothing, ::Real, ::Real, ::Real) = 0.0
transverse_dispersion(m::Dispersivity, q::Real, ::Real, ::Real) = m.transverse * abs(q)

function transverse_dispersion(m::CompoundSpecific, q::Real, D::Real, n::Real)
    v = abs(q) / n
    # For D → 0, Pe → ∞ and n D (Pe²/(Pe + 2 + 4δ²))^β tends to n D^(1-β) (v d)^β
    iszero(D) && return m.β == 1 ? abs(q) * m.grain_size : 0.0
    Pe = v * m.grain_size / D
    return n * D * (Pe^2 / (Pe + 2 + 4 * m.δ^2))^m.β
end

# Description of the dispersion model in the summary of a model
_summary(m::Dispersivity) = "α_L = $(_format(m.longitudinal)) m, α_T = $(_format(m.transverse)) m"
function _summary(m::CompoundSpecific)
    return "compound-specific model, d = $(_format(m.grain_size)) m, δ = $(_format(m.δ)), β = $(_format(m.β))"
end
