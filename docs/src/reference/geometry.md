# Geometry and grid

A model can be built once a geometry and a computational grid are defined. The *geometry* consists 
of *domains*, which are parts of the modelled region with different properties of the porous
medium (for example the layers of a column), and of *boundaries*, all identified by a label (`name`). When
the model is created, these labels are used to assign the properties of the porous medium,
the initial compositions and the boundary conditions. Finally, the computational *grid* is generated once the geometry has been created.

The geometry and the grid can be checked before the model is created. `display(geometry)`
and `display(grid)` list the domains and the boundaries. When the package Plots.jl is
loaded, `plot(geometry)` draws the domains and the boundaries, and `plot(grid)` draws, in
addition, the nodes of the grid in one dimension and the edges of the cells in two dimensions.

## Geometry

```@docs
Geometry1D
Interval1D
Geometry2D
Rectangle
Segment
Circle2D
add_domain!
add_boundary!
domain_names
boundary_names
```

## Grid

```@docs
mesh
Grid
coordinates(::Grid{Geometry1D})
coordinates(::Grid{Geometry2D})
```
