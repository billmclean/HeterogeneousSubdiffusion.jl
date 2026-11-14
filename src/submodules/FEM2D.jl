module FEM2D

import ..MatC64, ..VecF64, ..VecC64
import ..FEM1D: contour_quadrature_rule!
import SparseArrays: SparseMatrixCSC, spzeros
import LinearAlgebra: mul!, lu, ldiv!
const SpMatComplexF64 = SparseMatrixCSC{ComplexF64, Int64}
import OrderedCollections
import Ferrite: FacetIndex
const GridBoundary = OrderedCollections.OrderedSet{FacetIndex}
using Ferrite

"""
    setup_FEM(Nx, Ny, lower_left, upper_right, shape, refshape)

Creates a mesh on the rectangle specified by the lower left and upper
right corners, and assigns degrees of freedom for the flux and density.  
The `shape` argument can be `Triangular` or `Quadrilateral`,
and `refshape` is the corresponding `RefTriangle` or `RefQuadrilateral`.
"""
function setup_FEM(Nx::Int64, Ny::Int64, 
                   lower_left::Vec{2}, upper_right::Vec{2},
                   shape, refshape)
    grid = generate_grid(shape, (Nx, Ny), lower_left, upper_right)
    boundary = union(getfacetset(grid, "top"),
                 getfacetset(grid, "bottom"),
                 getfacetset(grid, "left"),
                 getfacetset(grid, "right"))
    flux_element = RaviartThomas{refshape, 1}()
    density_element = DiscontinuousLagrange{refshape, 0}()
    geometry_element = Lagrange{refshape, 1}()
    qr = QuadratureRule{refshape}(2)
    flux_cellvalues = CellValues(qr, flux_element, geometry_element)
    density_cellvalues = CellValues(qr, density_element, geometry_element)
    dh = DofHandler(grid)
    add!(dh, :flux, flux_element)
    add!(dh, :density, density_element)
    close!(dh)
    renumber!(dh, DofOrder.FieldWise())
    ch = ConstraintHandler(dh)
    essential_bc = ProjectedDirichlet(:flux, boundary, (x, t, n) -> 0.0)
    add!(ch, essential_bc)
    close!(ch)
    return dh, ch, flux_cellvalues, density_cellvalues
end

"""
    setup_FEM(grid, boundary)

Alternative version when grid is constructed via gmsh.
"""
function setup_FEM(grid::Grid{2, Triangle, Float64},
                   boundary::GridBoundary)
    flux_element = RaviartThomas{RefTriangle, 1}()
    density_element = DiscontinuousLagrange{RefTriangle, 0}()
    geometry_element = Lagrange{RefTriangle, 1}()
    qr = QuadratureRule{RefTriangle}(2)
    flux_cellvalues = CellValues(qr, flux_element, geometry_element)
    density_cellvalues = CellValues(qr, density_element, geometry_element)
    dh = DofHandler(grid)
    add!(dh, :flux, flux_element)
    add!(dh, :density, density_element)
    close!(dh)
    renumber!(dh, DofOrder.FieldWise())
    ch = ConstraintHandler(dh)
    essential_bc = ProjectedDirichlet(:flux, boundary, (x, t, n) -> 0.0)
    add!(ch, essential_bc)
    close!(ch)
    return dh, ch, flux_cellvalues, density_cellvalues
end


"""
    initial_pulse(dh, i, density_cellvalues)

Returns the initial density with all mass concentrated on the `i`th cell of
the finite element mesh.
"""
function initial_pulse(dh, i, density_cellvalues)
    grid = dh.grid
    P₀ = zeros(ComplexF64, ndofs(dh))
    range_density = dof_range(dh, :density)
    @assert length(range_density) == 1
    cc = CellCache(grid)
    reinit!(cc, i)
    reinit!(density_cellvalues, cc)
    cell_measure = 0.0
    for m = 1:getnquadpoints(density_cellvalues)
        cell_measure += getdetJdV(density_cellvalues, m)
    end
    global_dofs = celldofs(dh, i)
    n = global_dofs[range_density[1]]
    P₀[n] = 1 / cell_measure
    return P₀, n
end

"""
    dof_ranges(dh)

Returns `flux_range` and `density_range` such that `U[flux_range]` and
`U[density_range]` gives the degrees of freedom for the flux and density,
respectively.
"""
function dof_ranges(dh)
    ndofs_density = getncells(dh.grid)
    ndofs_flux = ndofs(dh) - ndofs_density
    flux_range = 1:ndofs_flux
    density_range = ndofs_flux+1:ndofs(dh)
    return flux_range, density_range
end

"""
    element_matrix!(LHSₑ, z, α, κⱼ, κₚ, dh, cell, 
                    flux_cellvalues, density_cellvalues)

Updates `LHSₑ` to hold the contribution to the LHS matrix `A(z)` 
from the element `cell`.
"""
function element_matrix!(LHSₑ::MatC64, z::ComplexF64,
                         α::Function, κⱼ::Float64, κₚ::Float64,
                         dh, cell, flux_cellvalues, density_cellvalues)
    range_flux = dof_range(dh, :flux)
    range_density = dof_range(dh, :density)
    reinit!(flux_cellvalues, cell)
    reinit!(density_cellvalues, cell)
    coords = getcoordinates(cell)
    fill!(LHSₑ, 0.0)
    for m = 1:getnquadpoints(flux_cellvalues)
        dΩ = getdetJdV(flux_cellvalues, m)
        x = spatial_coordinate(flux_cellvalues, m, coords)
        for (i, I) in pairs(range_flux)
            Φᵢ  = shape_value(flux_cellvalues, m, i)
            div_Φᵢ = shape_divergence(flux_cellvalues, m, i)
            for (j, J) in pairs(range_flux)
                Φⱼ = shape_value(flux_cellvalues, m, j)
                LHSₑ[I,J] += κⱼ * (Φⱼ ⋅ Φᵢ) * dΩ   # M
            end
            for (j, J) in pairs(range_density)
                Ψⱼ = shape_value(density_cellvalues, m, j)
                LHSₑ[I,J] -= κₚ * z^(1-α(x)) * Ψⱼ * div_Φᵢ * dΩ  # -zB̂(z)
            end
        end
        for (i, I) in pairs(range_density)
            Ψᵢ = shape_value(density_cellvalues, m, i)
            for (j, J) in pairs(range_flux)
                div_Φⱼ = shape_divergence(flux_cellvalues, m, j)
                LHSₑ[I,J] += div_Φⱼ * Ψᵢ * dΩ # C
            end
            for (j, J) in pairs(range_density)
                Ψⱼ = shape_value(density_cellvalues, m, j)
                LHSₑ[I,J] += z * Ψⱼ * Ψᵢ * dΩ # zD
            end
        end
    end
end

"""
    assembled_matrix(z, α, κⱼ, κₚ, dh, ch, flux_cellvalues, density_cellvalues)

Returns the global matrix `A(z)`.
"""
function assembled_matrix(z::ComplexF64, α::Function, κⱼ::Float64, κₚ::Float64,
                          dh, ch, flux_cellvalues, density_cellvalues)
    LHS_matrix = allocate_matrix(SpMatComplexF64, dh)
    n = ndofs_per_cell(dh)
    LHSₑ = zeros(ComplexF64, n, n)
    LHS_assembler = start_assemble(LHS_matrix)
    for cell in CellIterator(dh)
        element_matrix!(LHSₑ, z, α, κⱼ, κₚ, dh, cell,
                        flux_cellvalues, density_cellvalues)
        assemble!(LHS_assembler, celldofs(cell), LHSₑ)
    end
    return LHS_matrix
end

"""
    assembled_matrix(z, α, κⱼ, κₚ, dh, ch, flux_cellvalues, density_cellvalues)

Alternative version for which `α`, `κⱼ` and `κₚ` have type 
`Dict{String, Float64}` to describe functions that are piecewise-constant
with respect to subdomains defined in the `.msh` file.
"""
function assembled_matrix(z::ComplexF64, α::Dict{String, Float64},
                          κⱼ::Dict{String,  Float64}, 
                          κₚ::Dict{String,  Float64},
                          dh, ch, flux_cellvalues, density_cellvalues)
    LHS_matrix = allocate_matrix(SpMatComplexF64, dh)
    n = ndofs_per_cell(dh)
    LHSₑ = zeros(ComplexF64, n, n)
    LHS_assembler = start_assemble(LHS_matrix)
    αs = zeros(getncells(dh.grid))
    κⱼs = zeros(getncells(dh.grid))
    κₚs = zeros(getncells(dh.grid))
    for (label, α_value) in α
        for c_id in getcellset(dh.grid, label)
            αs[c_id] = α_value
            κⱼs[c_id] = κⱼ[label]
            κₚs[c_id] = κₚ[label]
        end
    end
    for cell in CellIterator(dh)
        c_id = cellid(cell)
        α_cell = αs[c_id]
        κⱼ_cell = κⱼs[c_id]
        κₚ_cell = κₚs[c_id]
#        println("cell $c_id: $α_cell")
        element_matrix!(LHSₑ, z, x -> α_cell, κⱼ_cell, κₚ_cell, dh, cell,
                        flux_cellvalues, density_cellvalues)
        assemble!(LHS_assembler, celldofs(cell), LHSₑ)
    end
    return LHS_matrix
end

"""
    compute_solution(dh, ch, flux_cellvalues, density_cellvalues,
                          assembled_matrix, U₀, t, NQ)

Returns a matrix `U` such that `U[:,m]` holds the degrees of freedom for 
the finite element solution at time `t[m]`.  The function argument
`assembled_matrix` typically wraps the version above, fixing the values
of `α`, `κⱼ` and `κₚ`.
"""
function compute_solution(dh, ch, flux_cellvalues, density_cellvalues,
                          assembled_matrix::Function, U₀::VecC64,
                          t::VecF64, NQ::Int64)
    Nₜ = length(t)
    A = assembled_matrix(complex(1.0,0.0), dh, ch,
                         flux_cellvalues, density_cellvalues)
    apply!(A, ch)
    flux_range, density_range = dof_ranges(dh)
    ndofs_flux = length(flux_range)
    ndofs_density = length(density_range)
    D = A[density_range, density_range]
    RHS_matrix = [spzeros(ComplexF64, ndofs_flux, ndofs(dh))
                  spzeros(ComplexF64, ndofs_density,ndofs_flux) D]
    RHS = zeros(ComplexF64, ndofs(dh))
    mul!(RHS, RHS_matrix, U₀)
    U = zeros(ndofs(dh), Nₜ)
    if t[1] == 0.0
        U[:,1] .= U₀
        lo = 2
    else
        lo = 1
    end
    for m = lo:lastindex(t)
        z = zeros(ComplexF64, 0:NQ)
        w = zeros(ComplexF64, 0:NQ)
        contour_quadrature_rule!(z, w, t[m])
        Uhat = zeros(ComplexF64, ndofs(dh))
        for n = 0:NQ
            A = assembled_matrix(z[n], dh, ch, 
                                 flux_cellvalues, density_cellvalues)
            apply!(A, ch)
            factorisation = lu(A)
            ldiv!(Uhat, factorisation, RHS)
            for r = 1:ndofs(dh)
                U[r,m] += imag.(w[n] * Uhat[r])
            end
        end
    end
    return U
end

"""
    compute_solution(dh, ch, flux_cellvalues, density_cellvalues,
                     assembled_matrix, p₀, t, NQ)

Convenience version that takes a function `p₀` instead of a vector `U₀`.
"""
function compute_solution(dh, ch, flux_cellvalues, density_cellvalues,
                          assembled_matrix::Function, p₀::Function,
                          t::VecF64, NQ::Int64)
    U₀ = zeros(ComplexF64, ndofs(dh))
    apply_analytical!(U₀, dh, :density, p₀)
    compute_solution(dh, ch, flux_cellvalues, density_cellvalues,
                     assembled_matrix, U₀, t, NQ)
end

function cellid_to_density_dof(dh)
    density_dof = zeros(Int64, getncells(dh.grid))
    range_density = dof_range(dh, :density)
    for cell in CellIterator(dh)
        c_id = cellid(cell)
        global_dofs = celldofs(dh, c_id)
        density_dof[c_id] = global_dofs[range_density[1]]
    end
    return density_dof
end

function L2_projection(U::VecF64, dh, density_cellvalues, flux_cellvalues,
                       refshape)
    Nₕ = getncells(dh.grid)
    M = getnquadpoints(density_cellvalues)
    pvals = zeros(M, Nₕ)
    qr = flux_cellvalues.qr
    jvals = [ [zero(Vec{2}) for _ in 1:getnquadpoints(qr)] for _ in 1:Nₕ ]
    density_range = dof_range(dh, :density)
    for cell in CellIterator(dh)
        reinit!(density_cellvalues, cell)
        reinit!(flux_cellvalues, cell)
        Pᴷ = U[celldofs(cell)][dof_range(dh, :density)]
        Jᴷ = U[celldofs(cell)][dof_range(dh, :flux)]
        for m = 1:M
            pvals[m,cellid(cell)] = function_value(density_cellvalues, m, Pᴷ)
            jvals[cellid(cell)][m] = function_value(flux_cellvalues, m, Jᴷ)
        end
    end
    proj_P = L2Projector(Lagrange{refshape, 1}(), dh.grid)
    proj_J = L2Projector(Lagrange{refshape, 1}()^2, dh.grid)
    ΠP = project(proj_P, pvals, density_cellvalues.qr)
    ΠJ = project(proj_J, jvals, flux_cellvalues.qr)
    return ΠP, ΠJ, proj_P, proj_J
end

end # module
