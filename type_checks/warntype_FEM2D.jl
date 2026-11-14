import HeterogeneousSubdiffusion.FEM2D as FEM2D
import HeterogeneousSubdiffusion.FEM2D: GridBoundary
using Ferrite

@code_warntype FEM2D.setup_FEM(10, 10, Vec(0.0, 0.0), Vec(1.0, 1.0),
                               Quadrilateral, RefQuadrilateral)

code_warntype(FEM2D.setup_FEM, (Grid{2, Triangle, Float64}, GridBoundary))

dh, ch, flux_cellvalues, density_cellvalues = begin
    FEM2D.setup_FEM(10, 10, Vec(0.0, 0.0), Vec(1.0, 1.0), 
                   Quadrilateral, RefQuadrilateral)
end

@code_warntype FEM2D.initial_pulse(dh, 3, density_cellvalues)

@code_warntype FEM2D.dof_ranges(dh)

LHSₑ = zeros(ComplexF64, 5, 5)
z = 0.5 - 2.1im
α(x) = 0.5 + 0.1*x
κⱼ = 1.0
κₚ = 1.0
cell = Quadrilateral((12, 13, 24, 23))
@code_warntype FEM2D.element_matrix!(LHSₑ, z, α, κⱼ, κₚ, dh, cell, 
                                     flux_cellvalues, density_cellvalues)

@code_warntype FEM2D.assembled_matrix(z, α, κⱼ, κₚ, dh, ch, 
                                      flux_cellvalues, density_cellvalues)

@code_warntype FEM2D.assembled_matrix(z, Dict("Omega" => 1.0),
                                      Dict("Omega" => 1.0), 
                                      Dict("Omega" => 1.0), dh, ch, 
                                      flux_cellvalues, density_cellvalues)

asmbl_mat(z, dh, ch, flux_cellvalues, density_cellvalues) = begin
    FEM2D.assembled_matrix(z, α, κⱼ, κₚ, dh, ch, 
                           flux_cellvalues, density_cellvalues)
end
U₀ = ones(ComplexF64, 10)

@code_warntype FEM2D.compute_solution(dh, ch, flux_cellvalues, 
                                      density_cellvalues, asmbl_mat, 
                                      U₀, [1.0], 10)

p₀(x) = 1.0
@code_warntype FEM2D.compute_solution(dh, ch, flux_cellvalues, 
                                      density_cellvalues, asmbl_mat, 
                                      p₀, [1.0], 10)

@code_warntype FEM2D.cellid_to_density_dof(dh)

U = zeros(Float64, 10)
@code_warntype FEM2D.L2_projection(U, dh, density_cellvalues, flux_cellvalues,
                                   RefQuadrilateral)
