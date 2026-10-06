import HeterogeneousSubdiffusion: OVecF64
import HeterogeneousSubdiffusion.RandomWalk as RW
import HeterogeneousSubdiffusion.FEM1D as FEM1D
import JLD2: @save

dim = 1
N = 20
L = 1.0
walkers_per_thread = 1_000_000 # must be a multiple of N
snapshot = [0.1, 1.0, 10.0]
lat = RW.Lattice([N], [L])

α(x) = 0.6
κₚ(x) = (x < L/2 ? 0.1 : 0.5)
h = L / N
b(x) = (h^2 / (2 * dim * κₚ(x)))^(1/α(x))

α_lat = α.(lat.point)[:]
κₚ_lat = κₚ.(lat.point)[:]
b_lat = b.(lat.point)[:]
initial_state = RW.uniform(Nw, lat)

tally, Nw = RW.parallel_walk(initial_state, α_lat, b_lat, snapshot, lat)
xtally, std_err = RW.expected_tally(tally)
RW.normalise!(xtally, std_err, Nw, lat; ∫p₀ = L)
density = xtally
println("Number of random walkers = ", Nw)

x = OVecF64(collect(range(0, L, N+1)), 0:N)
h = x[1:N] - x[0:N-1]
x_mid = x[0:N-1] + h/2
P₀ = ones(N)
NQ = 10
t = snapshot
J, P = FEM1D.compute_solution(t, x, α.(x_mid), κₚ.(x_mid), P₀, NQ)

point = lat.point
@save "figure4_results.jld2" point density x x_mid P t J

