import HeterogeneousSubdiffusion: OVecF64
import HeterogeneousSubdiffusion.RandomWalk as RW
import HeterogeneousSubdiffusion.FEM1D as FEM1D
import JLD2: @save

dim = 1
N = 15 # must be an odd number
L = 1.0

Nw = 1_000_000
snapshot = [0.1, 1.0, 10.0]
lat = RW.Lattice([N], [L])

α(x) = 0.6 + 0.15x
κₚ(x) = 0.1
h = L / N
b(x) = (h^2 / (2 * dim * κₚ(x)))^(1/α(x))

α_lat = α.(lat.point)[:]
κₚ_lat = κₚ.(lat.point)[:]
b_lat = b.(lat.point)[:]
initial_state = zeros(Int64, walkers_per_thread)
middle = (N + 1) ÷ 2
fill!(initial_state, middle)
tally, Nw = RW.parallel_walk(initial_state, α_lat, b_lat, snapshot, lat)
xtally, std_err = RW.expected_tally(tally)
RW.normalise!(xtally, std_err, Nw, lat)
density = xtally
println("Number of random walkers = ", Nw)

N_FEM = N
x = OVecF64(collect(range(0, L, N_FEM+1)), 0:N_FEM)
h = x[1:N_FEM] - x[0:N_FEM-1]
x_mid = x[0:N_FEM-1] + h/2
P₀ = zeros(N_FEM)
middle = (N_FEM + 1) ÷ 2
P₀[middle] = L / h[middle]
NQ = 10
t = snapshot
J, P = FEM1D.compute_solution(t, x, α.(x_mid), κₚ.(x_mid), P₀, NQ)

point = lat.point
@save "figure1_results.jld2" point density x x_mid P J t

