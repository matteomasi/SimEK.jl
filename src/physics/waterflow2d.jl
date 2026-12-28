# Steady water flow in two dimensions
#
# The water flux is q = −K_h ∇h − k_eo ∇φ, with ∇·q = 0. The discrete balance of the control volume
# of node k is
#     Σₗ (σₖₗ/hₖₗ) [K_h (hₖ − hₗ) + k_eo (φₖ − φₗ)] = sₖ − Qₖ,
# where the sum runs over the edges of the triangles around k, with the properties of each
# triangle, sₖ is the water that enters through the parts of the boundary with a specified
# water flux, and Qₖ the water that leaves through the parts with a specified head (all per
# unit thickness, m² s⁻¹). The heads of the other nodes are the unknowns of a linear system;
# Qₖ then follows from the balance.
#
# The balance is linear, and the solution is the sum of two parts:
# - the Darcy flow, driven by the specified heads and water fluxes with a uniform potential, which
#   is constant in time;
# - the electroosmotic flow, driven by the potential, with zero head where the head is specified
#   and zero water flux on the rest of the boundary. It includes the flow driven by the pressure
#   gradient that electroosmosis induces, and it changes with the potential.
# The second part is computed after each time step. The matrix of the system does not change, and
# its factorisation is therefore stored.

# Steady water flow: solution of the Darcy flow, and data for the electroosmotic flow
struct WaterFlow2D{E}
    head::Vector{Float64}               # head of the Darcy flow at the nodes (m)
    darcy::Matrix{Float64}              # Darcy flux in each triangle, 2 × cells (m s⁻¹)
    # Darcy flux through the boundary, positive out of the model (m s⁻¹), and length of the
    # boundary that belongs to each node (m), per boundary region and node
    boundary_flux::Matrix{Float64}
    boundary_length::Matrix{Float64}
    electroosmosis::E                   # Electroosmosis2D, or nothing without electroosmosis
end

# Balance of the control volumes
#     Σₗ (σₖₗ/hₖₗ) Kₑ (uₖ − uₗ) = sₖ − Qₖ,
# the discrete form of ∇·(K ∇u) = 0, with the coefficient Kₑ of each triangle, u prescribed at the
# nodes where `fixed` is true, and the factorisation of the matrix of the other nodes
struct NodeBalance{F}
    matrix::SparseMatrixCSC{Float64,Int}
    fixed::BitVector
    free::Vector{Int}
    free_matrix::SparseMatrixCSC{Float64,Int}
    factor::F
end

function NodeBalance(g::ExtendableGrid, coefficient, fixed)
    A = _balance_matrix(g, coefficient)
    free = findall(!, fixed)
    A_free = A[free, free]
    return NodeBalance(A, BitVector(fixed), free, A_free, lu(A_free))
end

function _balance_matrix(g::ExtendableGrid, coefficient)
    cells = g[CellNodes]
    nnodes = size(g[Coordinates], 2)
    en = ExtendableGrids.local_celledgenodes(ExtendableGrids.Triangle2D)
    edgefactors, _ = _voronoi_factors(g)
    rows, cols, values = Int[], Int[], Float64[]
    for c in axes(cells, 2), e in 1:3
        w = edgefactors[e, c] * coefficient[c]
        a, b = cells[en[1, e], c], cells[en[2, e], c]
        append!(rows, (a, a, b, b))
        append!(cols, (a, b, b, a))
        append!(values, (w, -w, w, -w))
    end
    return sparse(rows, cols, values, nnodes, nnodes)
end

# Solution of the balance for the prescribed values, given in `u`, and the inflows sₖ at the
# other nodes (per unit thickness). Return u and the outflows Qₖ of the nodes with prescribed
# values (zero at the other nodes).
function _solve(b::NodeBalance, u, inflow)
    (; matrix, fixed, free, free_matrix, factor) = b
    u = copy(u)
    u[free] .= 0.0
    # LU factorisation (UMFPACK), with one step of iterative refinement: on strongly
    # anisotropic grids, the residual of the first solution is not negligible compared with
    # the inflow, and the balance would not close to round-off
    rhs = (inflow - matrix * u)[free]
    x = factor \ rhs
    x += factor \ (rhs - free_matrix * x)
    u[free] = x
    Q = inflow - matrix * u
    Q[free] .= 0.0
    return u, Q
end

# Darcy flow of a model, and the data for the electroosmotic flow if any domain has an
# electroosmotic permeability
function _water_flow(grid::Grid{Geometry2D}, media, conditions)
    g = grid.grid
    regions = g[CellRegions]
    nnodes, nb = size(g[Coordinates], 2), length(conditions)
    K = [media[r].hydraulic_conductivity for r in regions]
    k_eo = [media[r].electroosmotic_permeability for r in regions]
    water = water_condition.(conditions)
    head_regions = [kind === :head for (kind, _) in water]

    # Length of the boundary of each node in each region, specified heads and inflows
    boundary_length = _boundary_lengths(g, nb)
    fixed, h = falses(nnodes), zeros(nnodes)
    inflow = zeros(nnodes)
    for r in 1:nb, k in 1:nnodes
        boundary_length[r, k] > 0 || continue
        kind, value = water[r]
        if kind === :head
            fixed[k], h[k] = true, value
        else
            inflow[k] += value * boundary_length[r, k]
        end
    end

    heads = [value for (kind, value) in water if kind === :head]
    flows = any(!iszero, inflow) || !allequal(heads)
    electroosmosis = any(!iszero, k_eo)
    # If the head is not specified at any boundary, water circulates by electroosmosis only, and
    # the head is set to zero at the first node
    electroosmosis && !any(fixed) && (fixed[1] = true)
    balance = flows || electroosmosis ? NodeBalance(g, K, fixed) : nothing
    if flows
        h, Q = _solve(balance, h, inflow)
    else
        # No Darcy flow: uniform head, zero if no boundary prescribes it
        fill!(h, isempty(heads) ? 0.0 : first(heads))
        Q = zeros(nnodes)
    end
    darcy = zeros(2, size(g[CellNodes], 2))
    flows && _add_flux!(darcy, g, K, h)

    # Darcy flux through the boundary, positive out of the model: the specified flux, or the
    # outflow Qₖ of the nodes with a specified head
    boundary_flux = _head_boundary_flux(Q, boundary_length, head_regions)
    for r in 1:nb, k in 1:nnodes
        head_regions[r] || boundary_length[r, k] == 0 || (boundary_flux[r, k] = -last(water[r]))
    end
    _check_flow_direction(boundary_flux, conditions, grid.boundaries)
    eo = electroosmosis ? Electroosmosis2D(g, K, k_eo, _balance_matrix(g, k_eo), balance, head_regions) : nothing
    return WaterFlow2D(h, darcy, boundary_flux, boundary_length, eo)
end

# Data for the electroosmotic flow
struct Electroosmosis2D{B}
    grid::ExtendableGrid{Float64,Int32}
    K::Vector{Float64}                      # hydraulic conductivity of each triangle (m s⁻¹)
    k_eo::Vector{Float64}                   # electroosmotic permeability of each triangle (m² V⁻¹ s⁻¹)
    matrix::SparseMatrixCSC{Float64,Int}    # balance matrix with the coefficient k_eo
    balance::B                              # balance of the control volumes with the coefficient K_h
    head_regions::Vector{Bool}              # boundary regions with a specified head
end

# Electroosmotic flow for the potential φ at the nodes: the head induced by electroosmosis (m), the
# water flux in each triangle (m s⁻¹), and the water flux through the boundary, positive out of
# the model (m s⁻¹)
function _electroosmotic_flow(flow::WaterFlow2D{<:Electroosmosis2D}, φ)
    (; grid, K, k_eo, matrix, balance, head_regions) = flow.electroosmosis
    h, Q = _solve(balance, zeros(length(φ)), -(matrix * φ))
    flux = zeros(2, length(K))
    _add_flux!(flux, grid, K, h)
    _add_flux!(flux, grid, k_eo, φ)
    return (; head=h, flux, boundary_flux=_head_boundary_flux(Q, flow.boundary_length, head_regions))
end

# Water flux through the boundaries with a specified head: the outflow Qₖ of each node divided by
# the length of its boundary with a specified head
function _head_boundary_flux(Q, boundary_length, head_regions)
    flux = zeros(size(boundary_length))
    head_length = vec(sum(view(boundary_length, head_regions, :); dims=1))
    for r in findall(head_regions), k in eachindex(Q)
        boundary_length[r, k] > 0 && (flux[r, k] = Q[k] / head_length[k])
    end
    return flux
end

# Add to `flux` (2 × triangles) the flux −K ∇u of each triangle, computed from the gradient of the
# linear interpolant of the values u at the nodes
function _add_flux!(flux, g::ExtendableGrid, K, u)
    coord, cells = g[Coordinates], g[CellNodes]
    for c in axes(cells, 2)
        p1, p2, p3 = cells[1, c], cells[2, c], cells[3, c]
        x21, y21 = coord[1, p2] - coord[1, p1], coord[2, p2] - coord[2, p1]
        x31, y31 = coord[1, p3] - coord[1, p1], coord[2, p3] - coord[2, p1]
        u21, u31 = u[p2] - u[p1], u[p3] - u[p1]
        det = x21 * y31 - x31 * y21
        flux[1, c] -= K[c] * (u21 * y31 - u31 * y21) / det
        flux[2, c] -= K[c] * (x21 * u31 - x31 * u21) / det
    end
    return flux
end

# Length of the boundary of each region that belongs to each node, half the length of each
# adjacent boundary edge (region × node)
function _boundary_lengths(g::ExtendableGrid, nb)
    coord, bnodes, bregions = g[Coordinates], g[BFaceNodes], g[BFaceRegions]
    lengths = zeros(nb, size(coord, 2))
    for f in eachindex(bregions), k in view(bnodes, :, f)
        lengths[bregions[f], k] += _distance(coord, bnodes[1, f], bnodes[2, f]) / 2
    end
    return lengths
end

# Error if water enters through an outflow boundary or leaves through an inflow boundary,
# beyond round-off relative to the largest boundary flux
function _check_flow_direction(boundary_flux, conditions, names)
    tol = 1.0e-9 * maximum(abs, boundary_flux; init=0.0)
    for (r, b) in enumerate(conditions)
        if b isa Outflow && any(<(-tol), view(boundary_flux, r, :))
            throw(ArgumentError("Water enters the model through the outflow boundary $(repr(names[r]))"))
        elseif b isa Inflow && any(>(tol), view(boundary_flux, r, :))
            throw(ArgumentError("Water leaves the model through the inflow boundary $(repr(names[r]))"))
        end
    end
    return nothing
end
