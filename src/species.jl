# Aqueous species transported by the Nernst–Planck equations.

@doc raw"""
    Species(name, z, D)

Define an aqueous species by its `name`, its charge number ``z`` (–, `z`) and its
aqueous diffusion coefficient ``D`` (m² s⁻¹, `D`). In the porous medium, the
effective diffusion coefficient is given by ``D^* = n \tau D``, where ``n`` is the porosity
and ``\tau`` the tortuosity factor (see [`PorousMedium`](@ref)).

The diffusion coefficient can be changed after a species is created, but its name and 
charge number are immutable. When a model is created, it stores its own copy of each 
species. Subsequent changes to the original species therefore do not affect the model.


# Example
```julia
na = Species("Na+", 1, 1.33e-9)
na.D = 1.2e-9
```
"""
mutable struct Species
    const name::String
    const z::Int
    D::Float64
    function Species(name::AbstractString, z::Integer, D::Real)
        isempty(name) && throw(ArgumentError("The species name must not be empty"))
        return new(String(name), Int(z), _diffusion_coefficient(name, D))
    end
end

# The diffusion coefficient D as a Float64, or an error if D is negative
function _diffusion_coefficient(name, D::Real)
    D >= 0 || throw(ArgumentError("The diffusion coefficient of $name must be non-negative, got $D"))
    return Float64(D)
end

# A new diffusion coefficient is checked as in the constructor; the name and the charge
# number are constant fields, which Julia does not allow to be changed
function Base.setproperty!(s::Species, field::Symbol, value)
    field === :D && return setfield!(s, :D, _diffusion_coefficient(s.name, value))
    return setfield!(s, field, value)
end

# Two species are equal if their name, charge number and diffusion coefficient are equal
Base.:(==)(a::Species, b::Species) = a.name == b.name && a.z == b.z && a.D == b.D
Base.hash(s::Species, h::UInt) = hash(s.D, hash(s.z, hash(s.name, hash(:Species, h))))
Base.copy(s::Species) = Species(s.name, s.z, s.D)

Base.show(io::IO, s::Species) = print(io, "Species(\"", s.name, "\", z = ", s.z, ", D = ", s.D, " m²/s)")

"""
    concentration_vector(species, concentrations) -> Vector{Float64}

Convert a dictionary that maps species names to concentrations (mol m⁻³) into a vector of
concentrations, with one entry for each element of `species`. Species that are not listed
in the dictionary are assumed to be absent. An error is raised if the dictionary contains a
name that does not correspond to any species, or a negative concentration.
"""
function concentration_vector(species::AbstractVector{Species}, concentrations::AbstractDict)
    names = [s.name for s in species]
    for key in keys(concentrations)
        String(key) in names || throw(ArgumentError("Unknown species \"$key\"; the species are $(join(names, ", "))"))
    end
    c = [Float64(get(concentrations, s.name, 0.0)) for s in species]
    all(>=(0), c) || throw(ArgumentError("Concentrations must be non-negative"))
    return c
end

@doc raw"""
    charge_imbalance(species, c) -> Float64

Calculate the relative charge imbalance of a solution with concentrations ``c_i`` (`c`) of
the `species`, of charge numbers ``z_i``:

```math
\frac{\left|\sum_i z_i c_i\right|}{\sum_i |z_i| c_i}
```

The charge imbalance is zero for an electroneutral solution and for a solution without
ions.
"""
function charge_imbalance(species::AbstractVector{Species}, c::AbstractVector)
    total = sum(abs(s.z) * ci for (s, ci) in zip(species, c))
    total == 0 && return 0.0
    return abs(sum(s.z * ci for (s, ci) in zip(species, c))) / total
end
