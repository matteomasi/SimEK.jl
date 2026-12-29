# Routines for defining the model geometry, domains, and boundaries.

"""
    Shape

`Shape` is the abstract type of the geometric entities that describe the domains and the boundaries of
a model: an [`Interval1D`](@ref) in one dimension; in two dimensions, a [`Rectangle`](@ref)
(domain or internal boundary), a [`Segment`](@ref) (part of the outer boundary) or a
[`Circle2D`](@ref) (internal boundary).
"""
abstract type Shape end

@doc raw"""
    Interval1D(x1, x2)

Represent the part of the ``x`` axis between the coordinates ``x_1`` and ``x_2`` (m), with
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

@doc raw"""
    Rectangle(; width, height, position=(0.0, 0.0), base=:corner)

Represent a rectangle with sides parallel to the coordinate axes, of extent `width` along
``x`` and `height` along ``y`` (m). `position` gives the coordinates ``(x, y)`` (m) of the
lower-left corner (`base=:corner`) or of the centre (`base=:center`). See [`Geometry2D`](@ref).

# Example
A lens 20 cm long and 1 cm thick, centred at ``x`` = 0.8 m and ``y`` = 0.04 m:
```julia
lens = Rectangle(; width=0.2, height=0.01, position=(0.8, 0.04), base=:center)
```
"""
struct Rectangle <: Shape
    x1::Float64
    x2::Float64
    y1::Float64
    y2::Float64
    function Rectangle(x1::Real, x2::Real, y1::Real, y2::Real)
        all(isfinite, (x1, x2, y1, y2)) && x1 < x2 && y1 < y2 ||
            throw(ArgumentError("A rectangle requires finite coordinates with x₁ < x₂ and y₁ < y₂"))
        return new(x1, x2, y1, y2)
    end
end

function Rectangle(; width::Real, height::Real, position=(0.0, 0.0), base::Symbol=:corner)
    0 < width < Inf && 0 < height < Inf || throw(
        ArgumentError("The width and the height of a rectangle must be finite and positive, got $width and $height")
    )
    length(position) == 2 && all(p -> p isa Real && isfinite(p), position) ||
        throw(ArgumentError("`position` must contain two finite coordinates (x, y), got $(repr(position))"))
    x, y = Float64(position[1]), Float64(position[2])
    base === :corner && return Rectangle(x, x + width, y, y + height)
    base === :center && return Rectangle(x - width / 2, x + width / 2, y - height / 2, y + height / 2)
    return throw(ArgumentError("`base` must be :corner or :center, got $(repr(base))"))
end

function Base.show(io::IO, r::Rectangle)
    x1, x2, y1, y2 = _rounded.((r.x1, r.x2, r.y1, r.y2))
    return print(io, "Rectangle(x = ", x1, " to ", x2, ", y = ", y1, " to ", y2, ")")
end

# Rrounded to 12 significant digits for display
_rounded(x::Real) = round(x; sigdigits=12)

@doc raw"""
    Segment(p1, p2)

Represent a line segment between the points ``p_1`` and ``p_2``, specified by their
coordinates ``(x, y)`` (m). 
A segment forming part of the outer boundary of a two-dimensional geometry can be assigned 
a name using [`add_boundary!`](@ref), allowing a boundary condition to be specified for it.
"""
struct Segment <: Shape
    p1::NTuple{2,Float64}
    p2::NTuple{2,Float64}
    function Segment(p1, p2)
        for p in (p1, p2)
            length(p) == 2 && all(c -> c isa Real && isfinite(c), p) || throw(
                ArgumentError("The ends of a segment must be points (x, y) with finite coordinates, got $(repr(p))")
            )
        end
        a, b = (Float64(p1[1]), Float64(p1[2])), (Float64(p2[1]), Float64(p2[2]))
        a != b || throw(ArgumentError("The ends of a segment must be distinct points, got $a twice"))
        return new(a, b)
    end
end

@doc raw"""
    Circle2D(; radius, position)

Represent a circle of the given `radius` (m), whose centre has the coordinates ``(x, y)`` (m)
given by `position`. A circle defines an internal boundary of a two-dimensional geometry (see
[`add_boundary!`](@ref)), for example the surface of a cylindrical electrode or of a well.

# Example
```julia
electrode = Circle2D(; radius=0.02, position=(0.3, 0.5))
```
"""
struct Circle2D <: Shape
    x::Float64
    y::Float64
    radius::Float64
    function Circle2D(; radius::Real, position)
        0 < radius < Inf || throw(ArgumentError("The radius of a circle must be finite and positive, got $radius"))
        length(position) == 2 && all(p -> p isa Real && isfinite(p), position) ||
            throw(ArgumentError("`position` must contain two finite coordinates (x, y), got $(repr(position))"))
        return new(position[1], position[2], radius)
    end
end

function Base.show(io::IO, c::Circle2D)
    return print(io, "Circle2D(centre (", _rounded(c.x), ", ", _rounded(c.y), "), radius ", _rounded(c.radius), ")")
end

"""
    Geometry

`Geometry` is the abstract type of the model geometries, which consist of domains and
boundaries. [`Model1D`](@ref) uses [`Geometry1D`](@ref), and [`Model2D`](@ref) uses [`Geometry2D`](@ref).
"""
abstract type Geometry end

@doc raw"""
    Geometry1D(; area=nothing)

Create the geometry for `Model1D` which consists of a column along the ``x`` axis. The geometry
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
    Geometry2D(; thickness=1.0)

Create the geometry of a two-dimensional model in the ``x``–``y`` plane, for example a
vertical section (``y`` upward) or a plan view. The concentrations and the potential are
assumed not to vary in the direction perpendicular to the plane, in which the model has the
thickness ``b`` (m, `thickness`), for example the width of a flow-through chamber. The
amounts ([`amount`](@ref)) are returned per unit thickness (mol m⁻¹). The thickness is also used to
convert the volume and the flow rate of electrode compartments ([`Compartment`](@ref)).

The domains are added as rectangles with [`add_domain!`](@ref). The first domain defines
the modelled region, whose outer boundaries are named `:left` and `:right` (at the minimum and
maximum ``x`` coordinates) and `:bottom` and `:top` (minimum and maximum ``y`` coordinates). 
Individual portions of these boundaries can be assigned separate names using [`add_boundary!`](@ref).
The same function adds internal boundaries, such as the surfaces of electrodes or wells.

# Example
A vertical section of 1 m × 0.12 m and 1 cm thick, with a lens of coarse sand in a finer
sand and a tracer inlet on the left boundary:
```julia
geometry = Geometry2D(; thickness=0.01)
add_domain!(geometry, :fine, Rectangle(; width=1.0, height=0.12))
add_domain!(geometry, :coarse, Rectangle(; width=0.2, height=0.01, position=(0.8, 0.04), base=:center))
add_boundary!(geometry, :source, Segment((0.0, 0.0525), (0.0, 0.0625)))
boundary_names(geometry)   # [:left, :right, :bottom, :top, :source]
```
"""
struct Geometry2D <: Geometry
    thickness::Float64
    domains::Vector{Pair{Symbol,Rectangle}}
    boundaries::Vector{Pair{Symbol,Segment}}                    # parts of the outer boundary
    internal::Vector{Pair{Symbol,Union{Rectangle,Circle2D}}}    # internal boundaries
    function Geometry2D(thickness::Real, domains, boundaries, internal)
        0 < thickness < Inf || throw(ArgumentError("The thickness must be finite and positive, got $thickness"))
        return new(thickness, domains, boundaries, internal)
    end
end

Geometry2D(; thickness::Real=1.0) = Geometry2D(thickness, [], [], [])

@doc raw"""
    add_domain!(geometry, [name,] shape) -> geometry

Add a domain to the geometry of a model and return the modified geometry. A domain is a part
of the modelled region with uniform properties of the porous medium. Its extent is given by
`shape`, which is an [`Interval1D`](@ref) in one dimension and a [`Rectangle`](@ref) in two
dimensions.

The domain is identified by `name`, a `Symbol` such as `:sand`. When the model is created,
this name is used to assign the properties of the porous medium and the initial composition
of the pore water to the domain. If no name is given, the domain is automatically named 
`:domain_k`, where ``k`` is the position of the shape in the order of definition (for example, 
`:domain_2` for the second shape).

The first domain defines the extent of the modelled region and its outer boundaries. 
All subsequent domains must lie within this extent and override the underlying domains 
wherever they overlap. Each cell of the computational grid is assigned to the last defined 
domain that contains it. Multiple shapes can share the same name and are then treated 
as a single domain, for example, two separate layers of the same clay.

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

function add_domain!(geometry::Geometry2D, name::Symbol, shape::Rectangle)
    if !isempty(geometry.domains)
        outer = last(first(geometry.domains))
        tol = _tolerance(outer)
        outer.x1 - tol <= shape.x1 &&
        shape.x2 <= outer.x2 + tol &&
        outer.y1 - tol <= shape.y1 &&
        shape.y2 <= outer.y2 + tol || throw(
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
    name in domain_names(geometry) &&
        throw(ArgumentError("The default name $(repr(name)) is already used by another domain; give the domain a name"))
    return add_domain!(geometry, name, shape)
end

@doc raw"""
    add_boundary!(geometry, name, shape) -> geometry

Add a boundary called `name` (a `Symbol`) to a two-dimensional geometry, allowing a separate
boundary condition to be specified for it. Returns the modified geometry. The boundary is either
a part of the outer boundary or an internal boundary, depending on `shape`.

# Part of the outer boundary
A [`Segment`](@ref) defines a portion of the outer boundary. The segment must lie along a side of the first domain and must not overlap 
any previously named segment. Any unnamed portion of the side retains the side's original name 
(see [`Geometry2D`](@ref)). A side fully covered by named segments is no longer available as a 
boundary under its original name. 
Multiple segments with the same name form a single boundary.

# Internal boundary
A [`Circle2D`](@ref) or a [`Rectangle`](@ref) defines an internal boundary, for example the
surface of an electrode or of a well. The interior of the shape is excluded from the model, and
its perimeter becomes the boundary. The shape must lie inside the first domain and must not touch
the outer boundary or another internal boundary. It may extend over several domains. Multiple
shapes with the same name form a single boundary.

# Examples
A tracer solution enters through the part of the left boundary between ``y`` = 5.25 cm and
6.25 cm:
```julia
add_boundary!(geometry, :source, Segment((0.0, 0.0525), (0.0, 0.0625)))
```

A cylindrical electrode with a radius of 2 cm:
```julia
add_boundary!(geometry, :anode, Circle2D(; radius=0.02, position=(0.3, 0.5)))
```
"""
function add_boundary!(geometry::Geometry2D, name::Symbol, shape::Segment)
    _check_boundary_name(geometry, name)
    outer = last(first(geometry.domains))
    tol = _tolerance(outer)
    part = _segment_side(outer, shape, tol)
    part === nothing && throw(ArgumentError("The segment $shape does not lie on a side of the first domain, $outer"))
    side, lo, hi = part
    hi - lo > tol || throw(ArgumentError("The segment $shape is too short"))
    for (other, s) in geometry.boundaries
        other_side, a, b = _segment_side(outer, s, tol)
        other_side === side &&
            min(hi, b) - max(lo, a) > tol &&
            throw(ArgumentError("The segment $shape overlaps the segment $s of the boundary $(repr(other))"))
    end
    push!(geometry.boundaries, name => shape)
    return geometry
end

function add_boundary!(geometry::Geometry2D, name::Symbol, shape::Union{Rectangle,Circle2D})
    _check_boundary_name(geometry, name)
    outer = last(first(geometry.domains))
    tol = _tolerance(outer)
    x1, x2, y1, y2 = _extent(shape)
    min(x1 - outer.x1, outer.x2 - x2, y1 - outer.y1, outer.y2 - y2) > tol || throw(
        ArgumentError("The internal boundary $(repr(name)), $shape, does not lie inside the first domain, $outer")
    )
    for (other, s) in geometry.internal
        _gap(shape, s) > tol ||
            throw(ArgumentError("The internal boundary $(repr(name)), $shape, touches or overlaps $(repr(other)), $s"))
    end
    push!(geometry.internal, name => shape)
    return geometry
end

function _check_boundary_name(geometry::Geometry2D, name)
    isempty(geometry.domains) && throw(
        ArgumentError(
            "The geometry contains no domains; the first domain, which defines the outer boundary, must be " *
            "added before the boundaries",
        ),
    )
    name in _SIDES &&
        throw(ArgumentError("$(repr(name)) is the name of a side of the outer boundary; give the shape another name"))
    return nothing
end

# Smallest and largest coordinates of a shape (x1, x2, y1, y2)
_extent(s::Rectangle) = (s.x1, s.x2, s.y1, s.y2)
_extent(c::Circle2D) = (c.x - c.radius, c.x + c.radius, c.y - c.radius, c.y + c.radius)

# Distance of the point (x, y) from a shape, zero inside it
_distance_to(s::Rectangle, x, y) = hypot(max(s.x1 - x, x - s.x2, 0.0), max(s.y1 - y, y - s.y2, 0.0))
_distance_to(c::Circle2D, x, y) = max(hypot(x - c.x, y - c.y) - c.radius, 0.0)

# Distance between two shapes, zero or negative if they touch or overlap
_gap(a::Circle2D, b::Union{Rectangle,Circle2D}) = _distance_to(b, a.x, a.y) - a.radius
_gap(a::Rectangle, b::Circle2D) = _gap(b, a)
function _gap(a::Rectangle, b::Rectangle)
    return hypot(max(a.x1 - b.x2, b.x1 - a.x2, 0.0), max(a.y1 - b.y2, b.y1 - a.y2, 0.0))
end

# Names of the sides of the outer boundary of a two-dimensional geometry
const _SIDES = (:left, :right, :bottom, :top)

# Tolerance for the comparison of coordinates: 1e-9 times the larger side of the rectangle
_tolerance(r::Rectangle) = 1.0e-9 * max(r.x2 - r.x1, r.y2 - r.y1)

# Range of the coordinate along a side of the rectangle (y on :left and :right, x on :bottom
# and :top), and the position of the side (its x or y coordinate)
_side_range(r::Rectangle, side::Symbol) = side in (:left, :right) ? (r.y1, r.y2) : (r.x1, r.x2)
_side_position(r::Rectangle, side::Symbol) = getfield(r, (left=:x1, right=:x2, bottom=:y1, top=:y2)[side])

# Side of the rectangle on which the segment lies, with the range of the coordinate along
# the side that the segment covers, or nothing if it does not lie on a side
function _segment_side(r::Rectangle, s::Segment, tol)
    (xa, ya), (xb, yb) = s.p1, s.p2
    if abs(xa - xb) <= tol
        lo, hi = minmax(ya, yb)
        r.y1 - tol <= lo && hi <= r.y2 + tol || return nothing
        for side in (:left, :right)
            abs(xa - _side_position(r, side)) <= tol && return (side, max(lo, r.y1), min(hi, r.y2))
        end
    elseif abs(ya - yb) <= tol
        lo, hi = minmax(xa, xb)
        r.x1 - tol <= lo && hi <= r.x2 + tol || return nothing
        for side in (:bottom, :top)
            abs(ya - _side_position(r, side)) <= tol && return (side, max(lo, r.x1), min(hi, r.x2))
        end
    end
    return nothing
end

# Parts of the outer boundary, as tuples (name, side, lo, hi), where lo and hi delimit the
# part along the side: the parts of the sides that are not covered by named segments, in
# the order of _SIDES, followed by the named segments in the order of definition
function _boundary_parts(geometry::Geometry2D)
    outer = last(first(geometry.domains))
    tol = _tolerance(outer)
    segments = [(name, _segment_side(outer, s, tol)...) for (name, s) in geometry.boundaries]
    parts = Tuple{Symbol,Symbol,Float64,Float64}[]
    for side in _SIDES
        a, b = _side_range(outer, side)
        start = a
        for (lo, hi) in sort([(lo, hi) for (_, s, lo, hi) in segments if s === side])
            lo - start > tol && push!(parts, (side, side, start, lo))
            start = max(start, hi)
        end
        b - start > tol && push!(parts, (side, side, start, b))
    end
    return append!(parts, segments)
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

Return the names of the boundaries of a geometry or of a grid generated from it, 
to which boundary conditions can be assigned. 

In 1D, the boundaries are the two ends of the first domain, named `:left` 
and `:right` (at the minimum and maximum coordinates). 

In 2D, they are the four sides of the first domain, named `:left`, `:right`, 
`:bottom` and `:top`, followed by any additional names assigned with [`add_boundary!`](@ref). 
A side covered entirely by named parts is not listed. A geometry with no domains has no boundaries.
"""
boundary_names(geometry::Geometry1D) = isempty(geometry.domains) ? Symbol[] : [:left, :right]

function boundary_names(geometry::Geometry2D)
    isempty(geometry.domains) && return Symbol[]
    return unique([first.(_boundary_parts(geometry)); first.(geometry.internal)])
end

# Coordinates of the two ends of the column, in the order of boundary_names
function _boundary_coordinates(geometry::Geometry1D)
    outer = last(first(geometry.domains))
    return [outer.x1, outer.x2]
end

function Base.show(io::IO, ::MIME"text/plain", geometry::Geometry1D)
    area = geometry.area === nothing ? "not given" : "$(geometry.area) m²"
    print(io, "Model1D geometry")
    print(io, "\n  Cross-sectional area: ", area)
    if isempty(geometry.domains)
        print(io, "\n  No domains")
        return nothing
    end
    print(io, "\n  Domains:")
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

function Base.show(io::IO, ::MIME"text/plain", geometry::Geometry2D)
    print(io, "Model2D geometry")
    print(io, "\n  Thickness: ", geometry.thickness, " m")
    if isempty(geometry.domains)
        print(io, "\n  No domains")
        return nothing
    end
    print(io, "\n  Domains:")
    width = maximum(length(repr(name)) for (name, _) in geometry.domains)
    for (name, shape) in geometry.domains
        print(io, "\n    ", rpad(repr(name), width), "  ", shape)
    end
    print(io, "\n  Boundaries:")
    outer = last(first(geometry.domains))
    parts = _boundary_parts(geometry)
    names = boundary_names(geometry)
    width = maximum(length ∘ repr, names)
    for name in names
        located = [_part_string(outer, side, lo, hi) for (n, side, lo, hi) in parts if n === name]
        append!(located, [string(s) for (n, s) in geometry.internal if n === name])
        print(io, "\n    ", rpad(repr(name), width), "  ", join(located, "; "))
    end
    return nothing
end

# Position of a part of the outer boundary, for example "x = 0.0, y = 0.0 to 0.05"
function _part_string(r::Rectangle, side::Symbol, lo, hi)
    along, across = side in (:left, :right) ? ("y", "x") : ("x", "y")
    return "$across = $(_rounded(_side_position(r, side))), $along = $(_rounded(lo)) to $(_rounded(hi))"
end
