using Test

@testset "SimEK" begin
    include("test_electrolyte.jl")
    include("test_dispersion.jl")
    include("test_fluxes.jl")
    include("test_grids.jl")
    include("test_model1d.jl")
    include("test_model2d.jl")
    include("test_linearsolver.jl")
    include("test_phreeqcrm_capi.jl")
    include("test_chemistry.jl")
    include("test_coupling.jl")
    include("test_compartments.jl")
    include("test_electrodes.jl")
end
