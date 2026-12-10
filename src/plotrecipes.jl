# Plots of the model geometry and of the computational grid.
#
# The plots are defined as "recipes" of RecipesBase.jl, the interface through which Plots.jl
# draws types defined by other packages. `plot(geometry)` and `plot(grid)` therefore work when
# Plots.jl is loaded, although SimEK does not depend on Plots.jl.
#
# In one dimension, the domains are drawn as a band of unit height along the x axis, with one
# colour per domain name, and the boundaries as markers at mid-height. The domains are drawn
# in the order of definition, so that a domain defined later covers the earlier ones. The plot
# of the grid also shows the nodes, as ticks below the band.

@recipe function f(geometry::Geometry1D)
    isempty(geometry.domains) && throw(ArgumentError("The geometry contains no domains"))
    names = domain_names(geometry)
    xguide --> "x (m)"
    yticks --> false
    yshowaxis --> false
    ylims --> (-0.5, 1.5)
    grid --> false
    legend --> :outerright
    for (i, (name, shape)) in enumerate(geometry.domains)
        first_shape = findfirst(p -> first(p) == name, geometry.domains) == i
        @series begin
            seriestype := :shape
            seriescolor := findfirst(==(name), names)
            linecolor --> :black
            linewidth --> 0.5
            label := first_shape ? string(name) : ""
            [shape.x1, shape.x2, shape.x2, shape.x1], [0.0, 0.0, 1.0, 1.0]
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
    ylims --> (-0.5, 1.5)
    grid --> false
    legend --> :outerright
    # Cells of each domain, drawn as one rectangle per group of consecutive cells
    runs = _region_runs(regions)
    for (k, name) in enumerate(g.domains)
        xs, ys = Float64[], Float64[]
        for (region, i, j) in runs
            region == k || continue
            append!(xs, (x[i], x[j + 1], x[j + 1], x[i], NaN))
            append!(ys, (0.0, 0.0, 1.0, 1.0, NaN))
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
    # Nodes, drawn as ticks below the domains
    @series begin
        seriestype := :path
        seriescolor := :black
        linewidth --> 0.5
        label := ""
        vec(permutedims(hcat(x, x, fill(NaN, length(x))))), repeat([-0.3, 0.0, NaN], length(x))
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
