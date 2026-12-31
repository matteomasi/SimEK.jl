# Test of the path of the PhreeqcRM library. The low-level C interface is tested through the chemistry
# layer (test_chemistry.jl).

using Test
using TOML
using SimEK
using SimEK.LibPhreeqcRM

@testset "PhreeqcRM library preference" begin
    # The path is saved in LocalPreferences.toml next to the given Project.toml. A temporary
    # project is used, so that no real project is modified.
    mktempdir() do dir
        uuid = string(Base.PkgId(SimEK).uuid)
        project = joinpath(dir, "Project.toml")
        write(project, "[deps]\nSimEK = \"$uuid\"\n")
        library = joinpath(dir, "lib", "PhreeqcRM.dll")
        LibPhreeqcRM._save_library(library; project_toml=project)
        prefs = TOML.parsefile(joinpath(dir, "LocalPreferences.toml"))
        @test prefs["SimEK"]["phreeqcrm_library"] == library
        # Saving again replaces the previous value
        LibPhreeqcRM._save_library("other.dll"; project_toml=project)
        @test TOML.parsefile(joinpath(dir, "LocalPreferences.toml"))["SimEK"]["phreeqcrm_library"] == "other.dll"
        # The project file itself is not modified
        @test read(project, String) == "[deps]\nSimEK = \"$uuid\"\n"
    end
end
