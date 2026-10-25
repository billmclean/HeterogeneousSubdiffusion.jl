import HeterogeneousSubdiffusion: OVecF64, dimple
import HeterogeneousSubdiffusion.RandomWalk as RW
import HeterogeneousSubdiffusion.FEM1D as FEM1D
import JLD2: @save
import Printf: @printf

dim = 1
N = 20
L = 1.0
R = 8
walkers_per_lattice_point = 50_000
Nw = N * walkers_per_lattice_point
snapshot = [0.1, 1.0, 10.0]
Δt = [0.05, 0.1, 0.5]
lat = RW.Lattice([N], [L])
println("$N lattice points and $Nw random walkers")
nt = Threads.nthreads()
println("$R realisations on $nt threads")

centre = 0.5
minval = 0.5
width = 0.05
α(x) = dimple(x, centre; minval=minval, width=width)
κₚ(x) = 0.1
h = L / N
τ = h^2
b(x) = (τ / (2 * dim * κₚ(x)))^(1/α(x))

α_lat = α.(lat.point)[:]
κₚ_lat = κₚ.(lat.point)[:]
b_lat = b.(lat.point)[:]
initial_state = zeros(Int64, Nw)
for j = 0:walkers_per_lattice_point - 1
    for i = 1:N
        initial_state[i + j * N] = i
    end
end
start_tally = zeros(Int64, N)
for n in eachindex(initial_state)
    start_tally[initial_state[n]] += 1
end
@assert all(start_tally .== walkers_per_lattice_point)

W_samples, X_samples, Nw = RW.realisations(R, initial_state, 
                                           snapshot, Δt, lat, α_lat, b_lat)
density, std_err = RW.expectation(W_samples, Nw, lat)
flux, flux_std_err = RW.expectation(X_samples, Nw, Δt)
@printf("Maximum standard error in the density = %0.5f\n", maximum(std_err))
@printf("Maximum standard error in the flux = %0.5f\n", maximum(flux_std_err))

N_FEM = N
x = OVecF64(collect(range(0, L, N_FEM+1)), 0:N_FEM)
h = x[1:N_FEM] - x[0:N_FEM-1]
x_mid = x[0:N_FEM-1] + h/2
P₀ = ones(N_FEM)
NQ = 10
println("$N_FEM finite elements")
println("$NQ quadrature points for the inverse Laplace transform")
t = snapshot
J, P = FEM1D.compute_solution(t, x, α.(x_mid), κₚ.(x_mid), P₀, NQ)

point = lat.point
@save "figure3_results.jld2" point density x x_mid P t J flux centre minval width

