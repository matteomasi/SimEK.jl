# Settings and grids of the one-dimensional models used in the tests.

using SimEK

# Only warnings are shown during the tests
set_logging(; level=:warn, progress=false)

# Grid of a column with the nodes `x` and a single domain
function column_grid(x; area=nothing)
    geometry = Geometry1D(; area)
    add_domain!(geometry, Interval1D(first(x), last(x)))
    return mesh(geometry; nodes=x)
end

# Grid of a column with the nodes `x` and the domains `layers`, given as pairs of a name and
# the ends of an interval; the first domain spans the column
function layered_grid(x, layers...; area=nothing)
    geometry = Geometry1D(; area)
    for (name, (x1, x2)) in layers
        add_domain!(geometry, name, Interval1D(x1, x2))
    end
    return mesh(geometry; nodes=x)
end
