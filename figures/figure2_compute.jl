import HeterogeneousSubdiffusion: OVecF64
import HeterogeneousSubdiffusion.RandomWalk as RW
import HeterogeneousSubdiffusion.FEM1D as FEM1D
import JLD2: @save

dim = 1
N = 21
L = 1.0

walkers_per_thread = 125_000
snapshot = [0.1, 1.0, 10.0]
lat = RW.Lattice([N], [L])

α(x) = 0.6 + 0.15x
κₚ(x) = 0.1
Δx = L / N
b(x) = (Δx^2 / (2 * dim * κₚ(x)))^(1/α(x))

α_lat = α.(lat.point)[:]
κₚ_lat = κₚ.(lat.point)[:]
b_lat = b.(lat.point)[:]
start = zeros(Int64, walkers_per_thread)
middle = (N + 1) ÷ 2
start = fill(middle, walkers_per_thread)
tally = RW.parallel_walk(walkers_per_thread, start, α_lat, b_lat,
                         snapshot, lat)
density = RW.tally_to_density(tally, lat)

k = 3
N_FEM = (2k+1) * N
x = OVecF64(collect(range(0, L, N_FEM+1)), 0:N_FEM)
h = x[1:N_FEM] - x[0:N_FEM-1]
x_mid = x[0:N_FEM-1] + h/2
P₀ = zeros(N_FEM)
middle = (N_FEM + 1) ÷ 2
middle_length = x[middle + k] - x[middle - k - 1]
P₀[middle-k:middle+k] .= 1 / middle_length
NQ = 10
t = snapshot
J, P = FEM1D.compute_solution(t, x, α.(x_mid), κₚ.(x_mid), P₀, NQ)

point = lat.point
@save "figure2_results.jld2" point density x x_mid P t

