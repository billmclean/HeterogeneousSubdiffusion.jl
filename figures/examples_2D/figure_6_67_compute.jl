import HeterogeneousSubdiffusion: OVecF64, dimple, Gaussian
import HeterogeneousSubdiffusion.RandomWalk as RW
import HeterogeneousSubdiffusion.FEM2D as FEM2D
import JLD2: @save
using Ferrite, FerriteViz, CairoMakie
using Printf

dim = 2
L = (2.0, 2.0)
N = (20, 20)
R = 8

npoints = prod(N)
Nw = 1_000_000
@printf("%0d x %0d lattice\n", N[1], N[2])
nt = Threads.nthreads()
println("$R realisations on $nt threads")

snapshot = [0.0, 0.1, 1.0, 10.0, 100.0]

lat = RW.Lattice(N, L)

centre_α = [0.6, 1.4]
α(x) = dimple(x, centre_α)
κₚ(x) = 0.2
h = L ./ N
b(x) = ((h[1]^2 + h[2]^2) / (2 * dim * κₚ(x)))^(1/α(x))

α_lat = zeros(npoints)
κₚ_lat = zeros(npoints)
b_lat = zeros(npoints)
for i = 1:npoints
    α_lat[i] = α(lat.point[:,i])
    κₚ_lat[i] = κₚ(lat.point[:,i])
    b_lat[i] = b(lat.point[:,i])
end
centre_p₀ = [1.4, 0.6]
p₀(x) = Gaussian(x, centre_p₀, 0.4)

start = time()
initial_state, ∫p₀ = RW.assign_points(p₀, Nw, lat)
W_samples, Nw = RW.realisations(R, initial_state, snapshot, lat, α_lat, b_lat)
density, std_err = RW.expectation(W_samples, Nw, lat)
elapsed = time() - start
@printf("Monte Carlo scheme took %g seconds\n", elapsed)
@printf("Number of random walkers = %0d\n", Nw)

left = Ferrite.Vec(0.0, 0.0)
right = Ferrite.Vec(L[1], L[2])
dh_MC, _, _, _ = begin
    FEM2D.setup_FEM(N[1], N[2], left, right, Quadrilateral, 
                    RefQuadrilateral)
end
density_dof_MC = FEM2D.cellid_to_density_dof(dh_MC)
U_MC = zeros(ndofs(dh_MC), length(snapshot))
U_std_err = zeros(ndofs(dh_MC), length(snapshot))
for k in eachindex(snapshot)
    U_MC[density_dof_MC,k] = density[:,k]
    U_std_err[density_dof_MC,k] = std_err[:,k]
end

function assembled_matrix(z, dh, ch,
                         flux_cellvalues, density_cellvalues)
    κⱼ = 1.0
    κₚ = 0.1
    FEM2D.assembled_matrix(z, α, κⱼ, κₚ,
                          dh, ch, flux_cellvalues, density_cellvalues)
end

t = snapshot
NQ = 10
start = time()
N_FE = 5 .* N
dh_FE, ch, flux_cellvalues, density_cellvalues = begin
    FEM2D.setup_FEM(N_FE[1], N_FE[2], left, right, Quadrilateral, 
                    RefQuadrilateral)
end
U_FE = FEM2D.compute_solution(dh_FE, ch, flux_cellvalues, density_cellvalues,
                     assembled_matrix, p₀, t, NQ)
flux_range, density_range = FEM2D.dof_ranges(dh_FE)
elapsed = time() - start
@printf("Finite element mesh is %d x %d\n", N_FE[1], N_FE[2])
@printf("Finite element scheme took %g seconds", elapsed)

for k in eachindex(snapshot)
    VTKGridFile("output/figure1_MC_$(k-1)", dh_MC) do vtk
        write_solution(vtk, dh_MC, U_MC[:,k])
    end
    VTKGridFile("output/figure1_std_err_$(k-1)", dh_MC) do vtk
        write_solution(vtk, dh_MC, U_std_err[:,k])
    end
    VTKGridFile("output/figure1_FE_$(k-1)", dh_FE) do vtk
        write_solution(vtk, dh_FE, U_FE[:,k])
    end
end

common_range = (0.0, p₀(centre_p₀))
@save "output/figure_6_67.jld2" snapshot dh_FE U_FE dh_MC U_MC common_range
