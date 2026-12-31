# Settings, species, grids and functions used in several test files.

using SimEK

# Only warnings are shown during the tests
set_logging(; level=:warn, progress=false)

const WATER_SPECIES = [
    Species("Na+", 1, 1.33e-9), Species("Cl-", -1, 2.03e-9), Species("H+", 1, 9.31e-9), Species("OH-", -1, 5.27e-9)
]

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

# Vertical section of 1 m × 0.12 m with two lenses of coarse sand, a zone of silt that
# overlaps the lower lens, and an inlet on a part of the left boundary
function section_geometry()
    geometry = Geometry2D(; thickness=0.01)
    add_domain!(geometry, :fine, Rectangle(; width=1.0, height=0.12))
    add_domain!(geometry, :coarse, Rectangle(; width=0.2, height=0.01, position=(0.8, 0.04), base=:center))
    add_domain!(geometry, :silt, Rectangle(; width=0.1, height=0.03, position=(0.85, 0.03)))
    add_domain!(geometry, :coarse, Rectangle(; width=0.2, height=0.01, position=(0.8, 0.08), base=:center))
    add_boundary!(geometry, :source, Segment((0.0, 0.0525), (0.0, 0.0625)))
    return geometry
end

# Whether the Jacobian of a model with compartments or electrodes agrees with central differences of
# the right-hand side, for a perturbed state and one direction of the unknowns. Each equation is
# compared separately, because the magnitudes of the equations differ. The specified potentials are not
# varied, because the penalty terms are much larger than the others.
function jacobian_agrees(model)
    data = model.problem.data
    n, nnodes = size(model.state)
    state = copy(model.state)
    state[1:(n - 1), :] .+= 1 .+ 0.1 .* sin.((1:(n - 1)) .+ 7 .* (1:nnodes)')
    p, f = SimEK.ode_function(model.problem, state, 0.0)
    direction = cos.(3.0 .* reshape(1:(n * nnodes), n, nnodes))
    direction[n, :] .*= 0.01
    for nodes in (data.compartments[data.fixed_potential]..., data.solid_electrodes[data.fixed_potential]...)
        direction[n, nodes] .= 0.0
    end
    u, direction = vec(state), vec(direction)
    J = copy(f.jac_prototype)
    f.jac(J, u, p, 0.0)
    δ, r₊, r₋ = 1.0e-5, similar(u), similar(u)
    f.f(r₊, u .+ δ .* direction, p, 0.0)
    f.f(r₋, u .- δ .* direction, p, 0.0)
    scale = abs.(J) * abs.(direction)
    return all(abs.(J * direction .- (r₊ .- r₋) ./ 2δ) .<= 1.0e-6 .* scale)
end

# Path of the PHREEQC database, or `nothing` if no PhreeqcRM library is set
function phreeqc_database()
    lib = phreeqcrm_library()
    if lib === nothing
        @info "No PhreeqcRM library set (see `set_phreeqcrm_library`): tests with PhreeqcRM skipped" maxlog = 1
        return nothing
    end
    return get(ENV, "SIMEK_PHREEQC_DATABASE", joinpath(dirname(dirname(lib)), "database", "phreeqc.dat"))
end
