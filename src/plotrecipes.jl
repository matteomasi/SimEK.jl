# Functions for plotting the model geometry and computational grid.
#
# Plotting is implemented through the RecipesBase.jl interface, which allows Plots.jl to
# draw types defined by other packages. Thus, `plot(geometry)` and `plot(grid)` are available
# when Plots.jl is loaded, without making it a dependency of SimEK.

# Lower and upper y of the band that represents the column (the plot has unit height)
const _BAND = (0.475, 0.525)
# Lower and upper y of the vertical ticks that mark the nodes of the grid
const _TICKS = (0.35, 0.65)

@recipe function f(geometry::Geometry1D)
    isempty(geometry.domains) && throw(ArgumentError("The geometry contains no domains"))
    names = domain_names(geometry)
    xguide --> "x (m)"
    yticks --> false
    yshowaxis --> false
    ylims --> (0.0, 1.0)
    grid --> false
    legend --> :outerright
    size --> (700, 220)
    lo, hi = _BAND
    for (i, (name, shape)) in enumerate(geometry.domains)
        first_shape = findfirst(p -> first(p) == name, geometry.domains) == i
        @series begin
            seriestype := :shape
            seriescolor := findfirst(==(name), names)
            linewidth := 0
            label := first_shape ? string(name) : ""
            [shape.x1, shape.x2, shape.x2, shape.x1], [lo, lo, hi, hi]
        end
    end
    for (j, (name, x)) in enumerate(zip(boundary_names(geometry), _boundary_coordinates(geometry)))
        @series begin
            seriestype := :scatter
            seriescolor := length(names) + j
            markersize --> 7
            label := string(name)
            [x], [0.5]
        end
    end
end

@recipe function f(g::Grid{Geometry1D})
    x = coordinates(g)
    regions = g.grid[CellRegions]
    title --> "$(length(x)) nodes, $(length(regions)) cells"
    xguide --> "x (m)"
    yticks --> false
    yshowaxis --> false
    ylims --> (0.0, 1.0)
    grid --> false
    legend --> :outerright
    size --> (700, 240)
    # Nodes
    @series begin
        seriestype := :path
        seriescolor := :black
        linewidth --> 0.5
        label := ""
        vec(permutedims(hcat(x, x, fill(NaN, length(x))))), repeat([_TICKS..., NaN], length(x))
    end
    # Cells of each domain, drawn as one band per group of consecutive cells
    lo, hi = _BAND
    runs = _region_runs(regions)
    for (k, name) in enumerate(g.domains)
        xs, ys = Float64[], Float64[]
        for (region, i, j) in runs
            region == k || continue
            append!(xs, (x[i], x[j + 1], x[j + 1], x[i], NaN))
            append!(ys, (lo, lo, hi, hi, NaN))
        end
        isempty(xs) && continue
        @series begin
            seriestype := :shape
            seriescolor := k
            linewidth := 0
            label := string(name)
            xs, ys
        end
    end
    for (j, (name, node)) in enumerate(zip(g.boundaries, (1, length(x))))
        @series begin
            seriestype := :scatter
            seriescolor := length(g.domains) + j
            markersize --> 7
            label := string(name)
            [x[node]], [0.5]
        end
    end
end

# Groups of consecutive cells that belong to the same domain, as tuples (number of the domain,
# first cell, last cell)
function _region_runs(regions)
    runs = Tuple{Int,Int,Int}[]
    i = 1
    for j in eachindex(regions)
        if j == lastindex(regions) || regions[j + 1] != regions[i]
            push!(runs, (Int(regions[i]), i, j))
            i = j + 1
        end
    end
    return runs
end
