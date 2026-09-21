import HeterogeneousSubdiffusion: OVecF64, dimple
import HeterogeneousSubdiffusion.RandomWalk as RW
import HeterogeneousSubdiffusion.FEM2D as FEM2D
import JLD2: @save
using Ferrite, FerriteViz, CairoMakie
using Printf

dim = 2
L = [1.0, 1.0]
#N = [5, 5]
N = [10, 10]
@printf("%0d x %0d spatial grid\n", N[1], N[2])
npoints = prod(N)
multiplier = 5_000
nwalkers_per_thread = npoints * multiplier
snapshot = [0.0, 0.1, 1.0, 10.0, 100.0]
#initial_pulse_point = 9
initial_pulse_point = 28
lat = RW.Lattice(N, L)

#centre = lat.point[:,17]
centre = lat.point[:,73]
α(x) = dimple(x, centre)
κₚ(x) = 0.1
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


start = time()
initial_state = fill(initial_pulse_point, nwalkers_per_thread)
tally = RW.parallel_walk(initial_state, α_lat, b_lat, snapshot, lat)
density, std_err = RW.tally_to_density(tally, nwalkers_per_thread, lat)
elapsed = time() - start
@printf("Monte Carlo scheme took %g seconds\n", elapsed)
@printf("Number of random walkers per thread = %0d\n", nwalkers_per_thread)

left = Ferrite.Vec(0.0, 0.0)
right = Ferrite.Vec(L[1], L[2])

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
dh, ch, flux_cellvalues, density_cellvalues = begin
    FEM2D.setup_FEM(N[1], N[2], left, right, Quadrilateral, 
                    RefQuadrilateral)
end
P₀, n = FEM2D.initial_pulse(dh, initial_pulse_point, density_cellvalues)
U, D = FEM2D.compute_solution(dh, ch, flux_cellvalues, density_cellvalues,
                     assembled_matrix, P₀, t, NQ)
flux_range, density_range = FEM2D.dof_ranges(dh)
density_dof = FEM2D.cellid_to_density_dof(dh)
elapsed = time() - start
@printf("Finite element scheme took %g seconds", elapsed)

fig = CairoMakie.Figure()
ax1 = CairoMakie.Axis(fig[1,1])
p = FerriteViz.solutionplot!(ax1, dh, U[:,1]; color=:density)
ax2 = CairoMakie.Axis(fig[1,2])
FerriteViz.meshplot!(ax2, dh.grid, celllabels=true)

U_MC = copy(U)
for k in eachindex(t)
    VTKGridFile("output/figure1_FE_$(k-1)", dh) do vtk
        write_solution(vtk, dh, U[:,k])
    end
    U_MC[density_dof,k] = density[:,k]
    VTKGridFile("output/figure1_MC_$(k-1)", dh) do vtk
        write_solution(vtk, dh, U_MC[:,k])
    end
end
