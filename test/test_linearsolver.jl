using Test
using SimEK
using SimEK: LinearSolve, sparse
@isdefined(column_grid) || include("helpers.jl")

@testset "Iterative linear solver" begin
    @testset "Linear systems without convergence of GMRES" begin
        # Two unknowns per node, coupled by a permutation of the nodes: the eigenvalues of the
        # preconditioned matrix lie on a circle around the origin, and GMRES does not converge. The
        # system is then solved by UMFPACK.
        n = 300
        c, φ = 1:2:(2n), 2:2:(2n)
        A = sparse([1:(2n); c; φ], [1:(2n); φ; circshift(c, 1)], [fill(0.1, 2n); ones(2n)])
        b = sin.(1:(2n))
        solution = LinearSolve.solve(LinearSolve.LinearProblem(A, b), SimEK.IterativeSolver([1.0, 1.0]))
        @test A * solution.u ≈ b
    end

    # Electrode wells in a closed section with a lens
    species = [
        Species("Na+", 1, 1.33e-9), Species("Cl-", -1, 2.03e-9), Species("H+", 1, 9.31e-9), Species("OH-", -1, 5.27e-9)
    ]
    nacl(c) = Dict("Na+" => c, "Cl-" => c, "H+" => 1.0e-4, "OH-" => 1.0e-4)
    geometry = Geometry2D(; thickness=0.1)
    add_domain!(geometry, :sand, Rectangle(; width=0.05, height=0.03))
    add_domain!(geometry, :lens, Rectangle(; width=0.02, height=0.01, position=(0.025, 0.02), base=:center))
    add_boundary!(geometry, :anode, Rectangle(; width=0.01, height=0.005, position=(0.005, 0.005)))
    add_boundary!(geometry, :cathode, Rectangle(; width=0.01, height=0.005, position=(0.035, 0.005)))
    grid = mesh(geometry; h=0.0025)
    section(; kwargs...) = Model2D(
        grid;
        species,
        initial=(sand=nacl(10.0), lens=nacl(20.0)),
        medium=(sand=PorousMedium(; porosity=0.4, tortuosity=0.5), lens=PorousMedium(; porosity=0.5, tortuosity=0.2)),
        boundaries=(
            anode=Compartment(nacl(10.0); volume=1.0e-5, potential=1.0),
            cathode=Compartment(nacl(10.0); volume=1.0e-5, potential=0.0),
        ),
        kwargs...,
    )

    @testset "Comparison with the direct solver" begin
        for potential in (Electroneutrality(), Laplace()), reactions in (nothing, [WaterDissociation()])
            for solver in (:Rodas5P, :FBDF)
                direct, iterative = section(; potential, reactions), section(; potential, reactions)
                run!(direct, [3600.0]; solver)
                run!(iterative, [3600.0]; solver, linear_solver=:iterative)
                for s in species
                    @test concentration(iterative, s.name, 3600.0) ≈ concentration(direct, s.name, 3600.0) rtol = 1.0e-3
                end
                @test electric_potential(iterative, 3600.0) ≈ electric_potential(direct, 3600.0) rtol = 1.0e-3
                for s in ("Na+", "Cl-")
                    @test amount(iterative, s, 3600.0) ≈ amount(iterative, s, 0.0) rtol = 1.0e-6
                end
            end
        end
    end

    @testset "Input checks" begin
        @test_throws "linear solver" run!(section(), [1.0]; linear_solver=:unknown)
        @test_throws "Poisson" run!(section(; potential=Poisson()), [1.0]; linear_solver=:iterative)
    end
end
