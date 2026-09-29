import HeterogeneousSubdiffusion: OVecF64, dimple, Gaussian
import HeterogeneousSubdiffusion.RandomWalk as RW
import HeterogeneousSubdiffusion.FEM2D as FEM2D
import JLD2: @save
using Ferrite, FerriteViz, CairoMakie
using Printf

dim = 2
L = [2.0, 2.0]
#N = [5, 5]
N = [20, 20]
@printf("%0d x %0d lattice\n", N[1], N[2])
npoints = prod(N)
nwalkers_per_thread = 1_000_000
snapshot = [0.0, 0.1, 1.0, 10.0, 100.0]
#initial_pulse_point = 9
#initial_pulse_point = 28

lat = RW.Lattice(N, L)

#centre = lat.point[:,17]
centre = [0.6, 1.4]
α(x) = dimple(x, centre)
κₚ(x) = 0.2
Δx = L ./ N
b(x) = ((Δx[1]^2 + Δx[2]^2) / (2 * dim * κₚ(x)))^(1/α(x))

α_lat = zeros(npoints)
κₚ_lat = zeros(npoints)
b_lat = zeros(npoints)
for i = 1:npoints
    α_lat[i] = α(lat.point[:,i])
    κₚ_lat[i] = κₚ(lat.point[:,i])
    b_lat[i] = b(lat.point[:,i])
end
p₀(x) = Gaussian(x, (1.4, 0.6), 0.4)

start = time()
#initial_state = fill(initial_pulse_point, nwalkers_per_thread)
initial_state, ∫p₀ = RW.start_points(p₀, nwalkers_per_thread, lat)
tally = RW.parallel_walk(initial_state, α_lat, b_lat, snapshot, lat)
density, std_err, nwalkers_per_thread = begin
    RW.expected_density(tally, lat)
end
elapsed = time() - start
@printf("Monte Carlo scheme took %g seconds\n", elapsed)
@printf("Number of random walkers per thread = %0d\n", nwalkers_per_thread[1])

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
    VTKGridFile("output/figure1_MC_$(k-1)", dh_MC) do vtk
        write_solution(vtk, dh_MC, U_MC[:,k])
    end
    VTKGridFile("output/figure1_std_err_$(k-1)", dh_MC) do vtk
        write_solution(vtk, dh_MC, U_std_err[:,k])
    end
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
 N_FE = 5N
 dh, ch, flux_cellvalues, density_cellvalues = begin
     FEM2D.setup_FEM(N_FE[1], N_FE[2], left, right, Quadrilateral, 
                     RefQuadrilateral)
 end
 #P₀, n = FEM2D.initial_pulse(dh, initial_pulse_point, density_cellvalues)
 U, D = FEM2D.compute_solution(dh, ch, flux_cellvalues, density_cellvalues,
                      assembled_matrix, p₀, t, NQ)
 flux_range, density_range = FEM2D.dof_ranges(dh)
 elapsed = time() - start
 @printf("Finite element mesh is %d x %d\n", N_FE[1], N_FE[2])
 @printf("Finite element scheme took %g seconds", elapsed)

 fig = CairoMakie.Figure()
 ax1 = CairoMakie.Axis(fig[1,1])
 p = FerriteViz.solutionplot!(ax1, dh, U[:,1]; color=:density)
 ax2 = CairoMakie.Axis(fig[1,2])
 FerriteViz.meshplot!(ax2, dh.grid, celllabels=true)
 
 for k in eachindex(t)
     VTKGridFile("output/figure1_FE_$(k-1)", dh) do vtk
         write_solution(vtk, dh, U[:,k])
         ΠP, ΠJ, proj_P, proj_J = begin
         FEM2D.L2_projection(U[:,k], dh, density_cellvalues, flux_cellvalues,
                             RefQuadrilateral)
         end
         write_projection(vtk, proj_J, ΠJ, "proj_flux")
     end
 end
