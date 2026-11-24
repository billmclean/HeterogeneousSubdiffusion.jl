import HeterogeneousSubdiffusion: Gaussian
import HeterogeneousSubdiffusion.FEM2D as FEM2D
import JLD2: @save
using Ferrite, FerriteGmsh
using Printf

msh_filename = "output/circle_in_ellipse.msh"
if !isfile(msh_filename)
    `bash geo2msh.sh`
end

grid = togrid(msh_filename)
boundary = getfacetset(grid, "Gamma")

α = Dict("Omega1" => 1.0, "Omega2" => 0.6)
κₚ = Dict("Omega1" => 0.25, "Omega2" => 0.25)
κⱼ = Dict("Omega1" => 1.0, "Omega2" => 1.0)
t = [0.0, 0.1, 1.0, 10.0, 100.0]
NQ = 10

centre_p₀ = [-1.0, 0.0]
p₀(x) = Gaussian(x, centre_p₀, 0.4)
common_range = (0.0, p₀(centre_p₀))

function assembled_matrix(z, dh, ch,
                         flux_cellvalues, density_cellvalues)
    FEM2D.assembled_matrix(z, α, κⱼ, κₚ,
                          dh, ch, flux_cellvalues, density_cellvalues)
end

start = time()
dh, ch, flux_cellvalues, density_cellvalues = begin
    FEM2D.setup_FEM(grid, boundary)
end
U = FEM2D.compute_solution(dh, ch, flux_cellvalues, density_cellvalues,
                           assembled_matrix, p₀, t, NQ)
flux_range, density_range = FEM2D.dof_ranges(dh)
elapsed = time() - start
@printf("Finite element scheme took %g seconds", elapsed)

@save "output/figure_6_8.jld2" dh U t common_range

for k in eachindex(t)
    VTKGridFile("output/figure_6_8_FE_$(k-1)", dh) do vtk
        write_solution(vtk, dh, U[:,k])
    end
end

