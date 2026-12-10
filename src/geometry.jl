# Routines for defining the model geometry, domains, and boundaries.

"""
    Shape

`Shape` is the abstract type of the geometric shapes that describe the extent of the domains
of a model. In one dimension, the extent of a domain is described by an
[`Interval1D`](@ref).
"""
abstract type Shape end

@doc raw"""
    Interval1D(x₁, x₂)

Describe the part of the ``x`` axis between the coordinates ``x_1`` and ``x_2`` (m), with
``x_1 < x_2``. In a one-dimensional model, the extent of each domain is given by an interval
(see [`add_domain!`](@ref)): the interval of the first domain defines the extent of the
column, and the intervals of the domains defined later define the positions of layers within
it.
"""
struct Interval1D <: Shape
    x1::Float64
    x2::Float64
    function Interval1D(x1::Real, x2::Real)
        isfinite(x1) && isfinite(x2) || throw(ArgumentError("The ends of an interval must be finite, got $x1 and $x2"))
        x1 < x2 || throw(ArgumentError("The ends of an interval must satisfy x₁ < x₂, got x₁ = $x1 and x₂ = $x2"))
        return new(x1, x2)
    end
end

"""
    Geometry

`Geometry` is the abstract type of the model geometries, which consist of named domains and
boundaries. The geometry of [`Model1D`](@ref) is a [`Geometry1D`](@ref).
"""
abstract type Geometry end

@doc raw"""
    Geometry1D(; area=nothing)

Create the geometry of a one-dimensional model, a column along the ``x`` axis. The geometry
is created without domains, which are then added with [`add_domain!`](@ref).

The first domain defines the extent of the column. Its two ends are the boundaries of the
column, called `:left` (at the smaller coordinate) and `:right` (at the larger coordinate),
to which the boundary conditions of the model are assigned. The domains defined later
describe layers with different properties within the column, for example a layer of clay in
a sand column. The names of the domains and of the boundaries are returned by
[`domain_names`](@ref) and [`boundary_names`](@ref), and `display(geometry)` lists the
domains together with their intervals.

The solution is computed per unit cross-sectional area. The cross-sectional area ``A`` (m²,
`area`) is required only with electrode compartments, whose volume and flow rate are
converted into values per unit area (see [`Compartment`](@ref)).

The computational grid of the column is generated from the geometry with [`mesh`](@ref).
When the package Plots.jl is loaded, the geometry is drawn with `plot(geometry)`.

# Example
A sand column of 10 cm with a layer of clay between ``x`` = 4 cm and 6 cm:
```julia
geometry = Geometry1D()
add_domain!(geometry, :sand, Interval1D(0.0, 0.1))
add_domain!(geometry, :clay, Interval1D(0.04, 0.06))
```
"""
struct Geometry1D <: Geometry
    area::Union{Float64,Nothing}
    domains::Vector{Pair{Symbol,Interval1D}}
    function Geometry1D(area::Union{Real,Nothing}, domains::Vector{Pair{Symbol,Interval1D}})
        area === nothing ||
            0 < area < Inf ||
            throw(ArgumentError("The cross-sectional area must be finite and positive, got $area"))
        return new(area === nothing ? nothing : Float64(area), domains)
    end
end

Geometry1D(; area::Union{Real,Nothing}=nothing) = Geometry1D(area, Pair{Symbol,Interval1D}[])

@doc raw"""
    add_domain!(geometry, [name,] shape) -> geometry

Add a domain to the geometry of a model and return the modified geometry. A domain is a part
of the modelled region with uniform properties of the porous medium. Its extent is given by
`shape`, which is an [`Interval1D`](@ref) in one dimension.

The domain is identified by `name`, a `Symbol` such as `:sand`. When the model is created,
this name is used to assign the properties of the porous medium and the initial composition
of the pore water to the domain. If no name is given, the domain is named `:domain_k`, where
``k`` is the position of the shape in the order of definition (for example, `:domain_2` for
the second shape).

The first domain defines the extent of the modelled region and, consequently, its
boundaries. The domains defined later must lie inside the first one, and they replace it
within their own extent: each cell of the computational grid is assigned to the last defined
domain that contains it. Overlapping domains are thus resolved by the order of definition. Several shapes may be
given the same name; they then form a single domain, for example two separate layers of the
same clay.

# Example
A sand column of 10 cm in which a layer of clay replaces the sand between ``x`` = 4 cm and
6 cm:
```julia
geometry = Geometry1D()
add_domain!(geometry, :sand, Interval1D(0.0, 0.1))
add_domain!(geometry, :clay, Interval1D(0.04, 0.06))
domain_names(geometry)   # [:sand, :clay]
```
"""
function add_domain!(geometry::Geometry1D, name::Symbol, shape::Interval1D)
    if !isempty(geometry.domains)
        outer = last(first(geometry.domains))
        outer.x1 <= shape.x1 && shape.x2 <= outer.x2 || throw(
            ArgumentError(
                "The domain $(repr(name)), $shape, does not lie inside the first domain, $outer. " *
                "The domains defined after the first one must lie inside it.",
            ),
        )
    end
    push!(geometry.domains, name => shape)
    return geometry
end

function add_domain!(geometry::Geometry, shape::Shape)
    name = Symbol("domain_", length(geometry.domains) + 1)
    name in domain_names(geometry) && throw(
        ArgumentError("The default name $(repr(name)) is already used by another domain; give the domain a name")
    )
    return add_domain!(geometry, name, shape)
end

"""
    domain_names(geometry) -> Vector{Symbol}
    domain_names(grid) -> Vector{Symbol}

Return the names of the domains of a model geometry, or of the computational grid generated
from it. The names are given in the order in which the domains were first defined (see
[`add_domain!`](@ref)), and a name given to several shapes is returned once. These names are
used to assign the properties of the porous medium and the initial compositions to the
domains. The extent of each domain is listed by `display(geometry)`.
"""
domain_names(geometry::Geometry) = unique(first.(geometry.domains))

"""
    boundary_names(geometry) -> Vector{Symbol}
    boundary_names(grid) -> Vector{Symbol}

Return the names of the boundaries of a model geometry, or of the computational grid
generated from it. The boundary conditions of the model are assigned to these names. In one
dimension, the boundaries are the two ends of the column, that is, of the first domain:
`:left`, at the smaller coordinate, and `:right`, at the larger coordinate. A geometry
without domains has no boundaries.
"""
boundary_names(geometry::Geometry1D) = isempty(geometry.domains) ? Symbol[] : [:left, :right]

# Coordinates of the two ends of the column, in the order of boundary_names
function _boundary_coordinates(geometry::Geometry1D)
    outer = last(first(geometry.domains))
    return [outer.x1, outer.x2]
end

function Base.show(io::IO, ::MIME"text/plain", geometry::Geometry1D)
    area = geometry.area === nothing ? "not given" : "$(geometry.area) m²"
    print(io, "Geometry of a one-dimensional model (column along x)")
    print(io, "\n  Cross-sectional area: ", area)
    if isempty(geometry.domains)
        print(io, "\n  No domains")
        return nothing
    end
    print(io, "\n  Domains, in the order of definition:")
    width = maximum(length(repr(name)) for (name, _) in geometry.domains)
    for (name, shape) in geometry.domains
        print(io, "\n    ", rpad(repr(name), width), "  ", shape)
    end
    print(io, "\n  Boundaries:")
    for (name, x) in zip(boundary_names(geometry), _boundary_coordinates(geometry))
        print(io, "\n    ", rpad(repr(name), 6), "  x = ", x)
    end
    return nothing
end
