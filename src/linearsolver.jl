# This file contains the iterative solver, used when `run!` is called with `linear_solver=:iterative`.
# At each time step, it solves the linear systems with the GMRES method of the package Krylov.jl.
# If GMRES does not converge, the direct solver is used instead.

"Linear solvers available for the time integration of the transport equations."
const LINEAR_SOLVERS = (:direct, :iterative)

"""
    IterativeSolver(scales)

Solve the linear systems of the time integration by the GMRES method (Krylov.jl) with the
[`BlockPreconditioner`](@ref). The vector `scales` contains the characteristic scale of each unknown
at a node. The iteration stops when the norm of the preconditioned residual, in which each unknown is
divided by its scale, is reduced by the factor [`GMRES_TOLERANCE`](@ref).
"""
struct IterativeSolver <: LinearSolve.SciMLLinearSolveAlgorithm
    scales::Vector{Float64}
end

"Relative tolerance of the GMRES iteration."
const GMRES_TOLERANCE = 1.0e-6
"Largest number of GMRES iterations for one linear system."
const GMRES_MAXITERS = 200

"""
Preconditioner of the GMRES iteration. The unknowns are divided into two blocks: the
concentrations, for which an incomplete LU factorisation without fill-in, ILU(0), is used, and the
electric potential, for which the matrix is factorised by UMFPACK. The potential is computed after
the concentrations, with the derivatives of the potential equation with respect to them (`coupling`).
"""
mutable struct BlockPreconditioner
    ic::Vector{Int}                 # positions of the concentrations in the vector of unknowns
    iφ::Vector{Int}                 # positions of the electric potential
    scales::Vector{Float64}         # scale of each element of the vector of unknowns
    ilu::Union{Nothing,ILU0Precon{Float64,Int,Float64}}
    lu::Union{Nothing,UmfpackLU{Float64,Int}}
    coupling::SparseMatrixCSC{Float64,Int}
    c::Vector{Float64}              # work vectors
    φ::Vector{Float64}
    r::Vector{Float64}
end

function BlockPreconditioner(scales, n)
    nunknowns = length(scales)
    iφ = collect(nunknowns:nunknowns:n)
    ic = filter(i -> i % nunknowns != 0, 1:n)
    work(indices) = zeros(length(indices))
    return BlockPreconditioner(
        ic, iφ, repeat(scales, n ÷ nunknowns), nothing, nothing, spzeros(0, 0), work(ic), work(iφ), work(iφ)
    )
end

# Compute the factorisations for the matrix `A`
function update!(P::BlockPreconditioner, A)
    P.ilu = ilu0(A[P.ic, P.ic])
    P.lu = lu(A[P.iφ, P.iφ])
    P.coupling = A[P.iφ, P.ic]
    return P
end

# Apply the preconditioner to the vector `x`, and divide each unknown by its scale
function LinearAlgebra.mul!(y::AbstractVector, P::BlockPreconditioner, x::AbstractVector)
    (; ic, iφ, scales, c, φ, r) = P
    @views c .= x[ic]
    @views r .= x[iφ]
    ldiv!(P.ilu, c)
    mul!(r, P.coupling, c, -1.0, 1.0)
    ldiv!(φ, P.lu, r)
    @views y[ic] .= c ./ scales[ic]
    @views y[iφ] .= φ ./ scales[iφ]
    return y
end

# Interface of LinearSolve.jl: the solver receives the assembled matrix, which it does not modify
LinearSolve.needs_concrete_A(::IterativeSolver) = true
LinearSolve.default_alias_A(::IterativeSolver, ::Any, ::Any) = true
LinearSolve.default_alias_b(::IterativeSolver, ::Any, ::Any) = true

function LinearSolve.init_cacheval(solver::IterativeSolver, A, b, args...)
    n = length(b)
    return (; preconditioner=BlockPreconditioner(solver.scales, n), workspace=GmresWorkspace(n, n, Vector{Float64}))
end

function SciMLBase.solve!(cache::LinearSolve.LinearCache, solver::IterativeSolver; kwargs...)
    (; A, b, u) = cache
    (; preconditioner, workspace) = cache.cacheval
    if cache.isfresh        # the matrix has changed
        update!(preconditioner, A)
        cache.isfresh = false
    end
    gmres!(
        workspace,
        A,
        b;
        M=preconditioner,
        N=Diagonal(preconditioner.scales),
        atol=0.0,
        rtol=GMRES_TOLERANCE,
        itmax=GMRES_MAXITERS,
        restart=true,
    )
    if workspace.stats.solved
        u .= workspace.x
    else
        @debug "GMRES did not converge in $GMRES_MAXITERS iterations; the linear system is solved by UMFPACK"
        u .= lu(A) \ b
    end
    return SciMLBase.build_linear_solution(solver, u, nothing, cache; retcode=SciMLBase.ReturnCode.Success)
end
