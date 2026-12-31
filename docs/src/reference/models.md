# Models

```@docs
SimEK
Model1D
Model2D
solve_flow!
run!
steady_state!
set_logging
```

## Results

```@docs
coordinates(::Model1D)
coordinates(::Model2D)
output_times
concentration
electric_potential
voltage
current_density
species_flux
water_flow
head
darcy_flow
darcy_head
electroosmotic_flow
amount
write_vtk
selected_output(::SimEK.AbstractModel, ::Real)
debye_ratio
```
