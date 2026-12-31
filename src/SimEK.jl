"""
    SimEK

SimEK is a Julia package for simulating multicomponent electrokinetic transport and geochemical 
reactions in porous media. Species fluxes are described by the Nernst–Planck equations, 
while the electric potential is determined from charge conservation under the electroneutrality 
assumption (Electroneutrality), or alternatively by solving the Poisson equation ([`Poisson`](@ref))  
or the Laplace equation under the uniform-conductivity assumption ([`Laplace`](@ref)). 
Geochemical reactions are simulated using PhreeqcRM ([`PhreeqcRM`](@ref)).

Models are organised by spatial dimension (`Model1D`, `Model2D`, `Model3D`).
"""
module SimEK

using ExtendableGrids:
    ExtendableGrids,
    ExtendableGrid,
    simplexgrid,
    num_cells,
    dim_space,
    Coordinates,
    XCoordinates,
    YCoordinates,
    CellNodes,
    CellRegions,
    NumCellRegions,
    BFaceNodes,
    BFaceRegions,
    NumBFaceRegions
using ILUZero: ILU0Precon, ilu0
using Krylov: GmresWorkspace, gmres!
using LinearAlgebra: LinearAlgebra, Diagonal, diag, ldiv!, lu, mul!
using LinearSolve: LinearSolve, UMFPACKFactorization
using LoggingExtras:
    Logging,
    EarlyFilteredLogger,
    FormatLogger,
    LevelOverrideLogger,
    MinLevelLogger,
    TeeLogger,
    TransformerLogger,
    current_logger,
    with_logger
using OrdinaryDiffEqBDF: FBDF
using OrdinaryDiffEqRosenbrock: Rodas5P
using PrecompileTools: @compile_workload, @setup_workload
using Printf: @sprintf
using RecipesBase: RecipesBase, @recipe, @series
using SciMLBase: SciMLBase
using SparseArrays: SparseMatrixCSC, nonzeros, nzrange, rowvals, sparse, spzeros
using SparseArrays.UMFPACK: UmfpackLU
using Triangulate: Triangulate
using VoronoiFVM: VoronoiFVM, fbernoulli
using WriteVTK: MeshCell, VTKCellData, VTKCellTypes, VTKPointData, paraview_collection, vtk_grid

include("constants.jl")
include("electrolyte.jl")
include("species.jl")
include("dispersion.jl")
include("porousmedium.jl")
include("geometry.jl")
include("grids.jl")
include("physics/fluxes.jl")
include("physics/potential.jl")
include("physics/boundaries.jl")
include("reactions.jl")
include("logging.jl")
include("physics/waterflow2d.jl")
include("linearsolver.jl")
include("transport.jl")
include("jacobian.jl")
include("phreeqcrm/capi.jl")
include("chemistry.jl")
include("coupling.jl")
include("models/model1d.jl")
include("models/model2d.jl")
include("plotrecipes.jl")

using .LibPhreeqcRM: set_phreeqcrm_library, phreeqcrm_library, PhreeqcRMError

export FARADAY, GAS_CONSTANT, VACUUM_PERMITTIVITY, WATER_RELATIVE_PERMITTIVITY
export debye_length, conductivity, charge_relaxation_time
export Species, PorousMedium, Dispersivity, CompoundSpecific
export Geometry1D, Interval1D, add_domain!, domain_names, boundary_names, Grid, mesh
export Geometry2D, Rectangle, Segment, Circle2D, add_boundary!
export sg_flux
export PotentialModel, Poisson, Electroneutrality, Laplace
export BoundaryCondition, Reservoir, Compartment, Electrode, Inflow, Outflow, NoFlux
export WaterDissociation, PhreeqcRM, transported_species
export Model1D,
    Model2D, run!, coordinates, output_times, concentration, electric_potential, voltage, current_density, amount
export set_logging
export solve_flow!, steady_state!, head, darcy_head, water_flow, darcy_flow, electroosmotic_flow, species_flux
export write_vtk
export debye_ratio
export set_phreeqcrm_library, phreeqcrm_library, PhreeqcRMError
export Chemistry, aqueous_species, species_concentrations, set_species_concentrations!, component_concentrations
export react!, selected_output

# The output of VoronoiFVM is sent to the logging system of Julia instead of being printed, so
# that it can be filtered and written to the log file
__init__() = VoronoiFVM.log_output!()

# Precompilation workload: a quick simulation is run when the package is precompiled,
# to speed up the first simulation of a session.
@setup_workload begin
    __init__()      # not called automatically during precompilation
    function workload_model(grid, n; potential=Electroneutrality(), current=false)
        species = [Species("S$i", isodd(i) ? 1 : -1, 1.0e-9) for i in 1:n]
        # Equal concentrations of cations and anions (the last species is absent for odd n)
        c(value) = Dict(s.name => (iseven(n) || i < n ? value : 0.0) for (i, s) in enumerate(species))
        left = current ? Reservoir(c(1.0); current_density=1.0) : Reservoir(c(1.0); potential=0.1)
        return Model1D(
            grid; species, initial=c(1.0), boundaries=(left=left, right=Reservoir(c(2.0); potential=0.0)), potential
        )
    end
    @compile_workload begin
        set_logging(; level=:warn, progress=false)
        geometry = Geometry1D(; area=1.0e-4)
        add_domain!(geometry, Interval1D(0.0, 1.0e-3))
        grid = mesh(geometry; h_min=1.0e-4, h_max=2.0e-4)
        for n in 2:5
            run!(workload_model(grid, n), [1.0])
        end
        model = workload_model(grid, 2)
        redirect_stderr(devnull) do
            set_logging()                       # the progress line changes the compiled code
            run!(model, [1.0])
        end
        set_logging(; level=:warn, progress=false)
        run!(model, [2.0]; solver=:FBDF)
        concentration(model, "S1", 2.0)
        electric_potential(model, 2.0)
        voltage(model, 2.0)
        current_density(model, 2.0)
        amount(model, "S1", 2.0)
        steady_state!(model)
        concentration(model, "S1")
        sprint(show, MIME("text/plain"), model)
        run!(workload_model(grid, 2; current=true), [1.0])
        run!(workload_model(grid, 2; potential=Poisson()), [1.0])
        run!(workload_model(grid, 2; potential=Laplace()), [1.0])
        # Electrode compartment (water electrolysis)
        water = [Species("H+", 1, 1.0e-9), Species("OH-", -1, 1.0e-9)]
        c = Dict("H+" => 1.0, "OH-" => 1.0)
        compartment = Model1D(
            grid;
            species=water,
            initial=c,
            boundaries=(left=Compartment(c; volume=1.0e-6, current_density=1.0), right=Reservoir(c; potential=0.0)),
        )
        run!(compartment, [1.0])
        # Compartments under voltage control
        compartments = Model1D(
            grid;
            species=water,
            initial=c,
            boundaries=(
                left=Compartment(c; volume=1.0e-6, potential=0.1), right=Compartment(c; volume=1.0e-6, potential=0.0)
            ),
        )
        run!(compartments, [1.0])
        # Two-dimensional flow-through model with a lens, an electrode and electroosmosis, on a
        # tensor-product and a triangular grid
        solution(value) = Dict("S1" => value, "S2" => value)
        geometry2d = Geometry2D()
        add_domain!(geometry2d, :sand, Rectangle(; width=0.01, height=0.005))
        add_domain!(geometry2d, :lens, Rectangle(; width=0.004, height=0.001, position=(0.005, 0.002), base=:center))
        add_boundary!(geometry2d, :source, Segment((0.0, 0.002), (0.0, 0.003)))
        add_boundary!(geometry2d, :electrode, Rectangle(; width=0.002, height=0.0005, position=(0.004, 0.0035)))
        medium = PorousMedium(;
            hydraulic_conductivity=1.0e-3,
            electroosmotic_permeability=1.0e-9,
            dispersion=Dispersivity(; longitudinal=1.0e-4, transverse=1.0e-5),
        )
        for grid2d in (mesh(geometry2d; h=(1.0e-3, 5.0e-4)), mesh(geometry2d; h_max=1.0e-3))
            model2d = Model2D(
                grid2d;
                species=[Species("S1", 1, 1.0e-9), Species("S2", -1, 2.0e-9)],
                initial=solution(1.0),
                medium,
                boundaries=(
                    source=Inflow(solution(2.0); water_flux=1.0e-5),
                    left=Inflow(solution(1.0); water_flux=1.0e-5),
                    right=Outflow(),
                    electrode=Reservoir(solution(1.0); potential=0.1),
                ),
            )
            solve_flow!(model2d)
            run!(model2d, [1.0])
            steady_state!(model2d)
            concentration(model2d, "S1"; at=[(0.01, 0.0025)])
            electric_potential(model2d)
            species_flux(model2d, "S1")
            current_density(model2d)
            amount(model2d, "S1")
            sprint(show, MIME("text/plain"), model2d)
        end
        set_logging()                           # default settings
    end
end

end # module SimEK
