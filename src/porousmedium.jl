# Properties of the water-saturated porous medium.

@doc raw"""
    PorousMedium(; porosity=1.0, tortuosity=1.0, relative_permittivity=WATER_RELATIVE_PERMITTIVITY,
                 electroosmotic_permeability=0.0, hydraulic_conductivity=0.0, dispersion=nothing)

Collect the transport and electrical properties of the porous medium. The
properties are specified by the following keyword arguments:

- `porosity` ``n`` (–);
- `tortuosity` factor ``\tau`` (–), with ``0 < \tau \le 1``, so that the effective
  diffusion coefficient of a species is ``D^* = n \tau D``;
- `relative_permittivity` ``\varepsilon_r`` of the pore water (–). The effective
  permittivity of the medium in the Poisson equation is
  ``\varepsilon_\mathrm{eff} = n \varepsilon_0 \varepsilon_r``;
- `electroosmotic_permeability` ``k_{eo}`` (m² V⁻¹ s⁻¹), per unit cross-sectional area of
  the medium, so that the electroosmotic water flux is
  ``q = -k_{eo} \nabla\phi``. It is positive when the flow is directed from the anode to the
  cathode, as for solids with a negative zeta potential ``\zeta``. By the
  Helmholtz–Smoluchowski equation with the correction of Casagrande,
  ``k_{eo} = -\varepsilon \zeta n \tau / \mu`` (Masi et al., 2017, Eq. 6);
- `hydraulic_conductivity` ``K_h`` (m s⁻¹), so that the Darcy flux (pressure-driven flow)
  is ``q = -K_h \nabla h``, with ``h`` (m) the piezometric head. The water flux is the
  sum of the Darcy flux and of the electroosmotic flux;
- `dispersion`: specifies the mechanical dispersion model, either [`Dispersivity`](@ref), 
  [`CompoundSpecific`](@ref), or `nothing` (default).

"""
struct PorousMedium
    porosity::Float64
    tortuosity::Float64
    relative_permittivity::Float64
    electroosmotic_permeability::Float64
    hydraulic_conductivity::Float64
    dispersion::Union{DispersionModel,Nothing}
    function PorousMedium(;
        porosity::Real=1.0,
        tortuosity::Real=1.0,
        relative_permittivity::Real=WATER_RELATIVE_PERMITTIVITY,
        electroosmotic_permeability::Real=0.0,
        hydraulic_conductivity::Real=0.0,
        dispersion::Union{DispersionModel,Nothing}=nothing,
    )
        0 < porosity <= 1 || throw(ArgumentError("The porosity must lie in (0, 1], got $porosity"))
        0 < tortuosity <= 1 || throw(ArgumentError("The tortuosity factor must lie in (0, 1], got $tortuosity"))
        relative_permittivity > 0 ||
            throw(ArgumentError("The relative permittivity must be positive, got $relative_permittivity"))
        isfinite(electroosmotic_permeability) ||
            throw(ArgumentError("The electroosmotic permeability must be finite, got $electroosmotic_permeability"))
        0 <= hydraulic_conductivity < Inf || throw(
            ArgumentError("The hydraulic conductivity must be finite and non-negative, got $hydraulic_conductivity")
        )
        return new(
            porosity, tortuosity, relative_permittivity, electroosmotic_permeability, hydraulic_conductivity, dispersion
        )
    end
end

# Number in the display of a model, with three significant digits
_format(x::Real) = @sprintf("%.3g", x)

# Summary of the properties for the display of a model
function _summary(m::PorousMedium)
    s = "n = $(_format(m.porosity)), τ = $(_format(m.tortuosity)), εr = $(_format(m.relative_permittivity))"
    m.hydraulic_conductivity == 0 || (s *= ", K_h = $(_format(m.hydraulic_conductivity)) m/s")
    m.electroosmotic_permeability == 0 || (s *= ", k_eo = $(_format(m.electroosmotic_permeability)) m²/(V s)")
    m.dispersion === nothing || (s *= ", dispersion: " * _summary(m.dispersion))
    return s
end

@doc raw"Effective permittivity ``\varepsilon_\mathrm{eff} = n \varepsilon_0 \varepsilon_r`` (F m⁻¹) of the medium."
effective_permittivity(m::PorousMedium) = m.porosity * VACUUM_PERMITTIVITY * m.relative_permittivity

@doc raw"Effective diffusion coefficient ``D^* = n \tau D`` (m² s⁻¹) of a species in the medium."
effective_diffusion(m::PorousMedium, s::Species) = m.porosity * m.tortuosity * s.D
