# Custom assembly of the Jacobian for the two-dimensional transport equations.
# Analytical derivatives of the fluxes are used, since each species' flux depends only
# on its own concentration and the electric potential.

"""
    BalanceJacobian(problem)

Jacobian of the equations assembled by [`balances!`](@ref) for a two-dimensional problem. 
The structure stores the sparse matrix and the matrix positions corresponding to the contributions 
computed by [`balance_derivatives!`](@ref), which are determined once during initialization. 
The Jacobian is assembled by [`jacobian!`](@ref).
"""
struct BalanceJacobian
    matrix::SparseMatrixCSC{Float64,Int}
    positions::Vector{Int32}
end

function BalanceJacobian(problem::TransportProblem{<:NamedTuple})
    n = (problem.data.nspecies + 1) * size(problem.geometry.coord, 2)
    rows, cols = Int[], Int[]
    balance_derivatives!(zeros(n), problem) do row, col, _
        push!(rows, row)
        return push!(cols, col)
    end
    matrix = sparse(rows, cols, 1.0, n, n)
    position(row, col) = nzrange(matrix, col)[searchsortedfirst(view(rowvals(matrix), nzrange(matrix, col)), row)]
    return BalanceJacobian(matrix, position.(rows, cols))
end

"""
    jacobian!(J::BalanceJacobian, u, problem) -> SparseMatrixCSC

Compute the Jacobian for the vector of unknowns `u`, and return the matrix.
"""
function jacobian!(J::BalanceJacobian, u, problem::TransportProblem)
    values = nonzeros(J.matrix)
    fill!(values, 0.0)
    entry = Ref(0)
    balance_derivatives!(u, problem) do _, _, value
        entry[] += 1
        return values[J.positions[entry[]]] += value
    end
    return J.matrix
end

"""
    balance_derivatives!(add!, u, problem)

Compute the derivatives of the terms of [`balances!`](@ref) for the vector of unknowns `u`, and pass each
contribution to `add!(row, column, value)`. The number and the order of the contributions do not
depend on `u`.
"""
function balance_derivatives!(add!::F, u, problem::TransportProblem{<:NamedTuple}) where {F}
    d = problem.data
    (; coord, cells, regions, edgefactors, nodefactors, bfacenodes, bfaceregions, bfacelengths) = problem.geometry
    en = ExtendableGrids.local_celledgenodes(ExtendableGrids.Triangle2D)
    iφ = d.nspecies + 1
    U = reshape(u, iφ, :)
    index(i, k) = (k - 1) * iφ + i
    # Derivatives of a flux from node k to node l in equation i, with respect to the unknown j at the
    # two nodes. The flux is subtracted from the equation of node l.
    function add_flux!(i, j, k, l, value_k, value_l)
        add!(index(i, k), index(j, k), value_k)
        add!(index(i, k), index(j, l), value_l)
        add!(index(i, l), index(j, k), -value_k)
        add!(index(i, l), index(j, l), -value_l)
        return nothing
    end
    for c in axes(cells, 2)
        reg = regions[c]
        for e in 1:3
            w = edgefactors[e, c]
            iszero(w) && continue
            k, l = cells[en[1, e], c], cells[en[2, e], c]
            dx, dy = coord[1, l] - coord[1, k], coord[2, l] - coord[2, k]
            qh = d.q_elements[1, c] * dx + d.q_elements[2, c] * dy
            h = hypot(dx, dy)
            Δψ = d.f_RT * (U[iφ, l] - U[iφ, k])
            for i in 1:(d.nspecies)
                c_k, j, dc_k = concentration_derivative(view(U, :, k), i, k, d)
                c_l, _, dc_l = concentration_derivative(view(U, :, l), i, l, d)
                D, z = edge_coefficients(d, i, reg, edge_dispersion(d, i, reg, c, qh, h))
                J_k, J_l, J_ψ = w .* sg_flux_derivatives(D, z, c_k, c_l, Δψ, qh)
                J_φ = d.f_RT * J_ψ
                row, sign = balance_equation(i, d)
                add_flux!(row, j, k, l, sign * J_k * dc_k, sign * J_l * dc_l)
                add_flux!(row, iφ, k, l, -sign * J_φ, sign * J_φ)
                if d.formulation == ELECTRONEUTRALITY
                    add_flux!(iφ, j, k, l, d.z[i] * J_k * dc_k, d.z[i] * J_l * dc_l)
                    add_flux!(iφ, iφ, k, l, -d.z[i] * J_φ, d.z[i] * J_φ)
                end
            end
            if d.formulation != ELECTRONEUTRALITY
                ε = d.formulation == POISSON ? d.ε_F[reg] : 1.0
                add_flux!(iφ, iφ, k, l, w * ε, -w * ε)
            end
        end
        for a in 1:3
            k, w = cells[a, c], nodefactors[a, c]
            if has_water_dissociation(d)
                _, j, dc = concentration_derivative(view(U, :, k), d.iOH, k, d)
                add!(index(d.iOH, k), index(d.iOH, k), w)
                add!(index(d.iOH, k), index(j, k), -w * dc)
            end
            if d.formulation == POISSON
                for i in 1:(d.nspecies)
                    _, j, dc = concentration_derivative(view(U, :, k), i, k, d)
                    add!(index(iφ, k), index(j, k), -w * d.porosity[reg] * d.z[i] * dc)
                end
            end
            k == d.reference && add!(index(iφ, k), index(iφ, k), w * PENALTY)
        end
    end
    for f in axes(bfacenodes, 2), k in (bfacenodes[1, f], bfacenodes[2, f])
        ireg, w = bfaceregions[f], bfacelengths[f] / 2
        for i in 1:(d.nspecies)
            _, j, dc = concentration_derivative(view(U, :, k), i, k, d)
            row, sign = balance_equation(i, d)
            add!(index(row, k), index(j, k), w * sign * boundary_coefficient(d, ireg, d.boundary_flux[ireg, k]) * dc)
        end
        d.fixed_potential[ireg] && add!(index(iφ, k), index(iφ, k), w * PENALTY)
    end
    return nothing
end

# Returns:
# - the concentration of species i at node k with the unknowns u;
# - the index of the unknown on which it depends;
# - its derivative with respect to this unknown.
@inline function concentration_derivative(u, i, k, d::NPPData)
    has_water_dissociation(d) && (i == d.iH || i == d.iOH) || return u[i], i, 1.0
    c_H, c_OH = water_ions(u[d.iH], d.water_Kw[k])
    return i == d.iH ? (c_H, d.iH, c_H / (c_H + c_OH)) : (c_OH, d.iH, -c_OH / (c_H + c_OH))
end

# Index of the equation that contains the balance of species i, and the sign of the balance in this
# equation. With water dissociation, the balance of OH- is subtracted from that of H+.
@inline balance_equation(i, d::NPPData) = has_water_dissociation(d) && i == d.iOH ? (d.iH, -1.0) : (i, 1.0)
