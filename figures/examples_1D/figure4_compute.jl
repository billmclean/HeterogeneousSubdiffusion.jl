import HeterogeneousSubdiffusion: OVecF64, dimple
import HeterogeneousSubdiffusion.RandomWalk as RW
import HeterogeneousSubdiffusion.FEM1D as FEM1D
import JLD2: @save

dim = 1
N = 20
L = 1.0
multiplier = 6_250
walkers_per_thread = N * multiplier
snapshot = [0.1, 1.0, 10.0]
lat = RW.Lattice([N], [L])

centre = 0.5
minval = 0.5
width = 0.05
α(x) = dimple(x, centre; minval=minval, width=width)
κₚ(x) = 0.1
Δx = L / N
b(x) = (Δx^2 / (2 * dim * κₚ(x)))^(1/α(x))

α_lat = α.(lat.point)[:]
κₚ_lat = κₚ.(lat.point)[:]
b_lat = b.(lat.point)[:]
start = zeros(Int64, walkers_per_thread)
for j = 0:multiplier-1
    for i = 1:N
        start[i + j * N] = i
    end
end
start_tally = zeros(Int64, N)
for i in eachindex(start)
    start_tally[start[i]] += 1
end
@assert all(start_tally .== multiplier)

tally = RW.parallel_walk(start, α_lat, b_lat, snapshot, lat)
nwalkers = sum(tally, dims=1)
@assert all(nwalkers .== nwalkers[1])
println("Number of random walkers = ", nwalkers[1])
density = RW.tally_to_density(tally, lat)

x = OVecF64(collect(range(0, L, N+1)), 0:N)
h = x[1:N] - x[0:N-1]
x_mid = x[0:N-1] + h/2
P₀ = ones(N)
NQ = 10
t = snapshot
J, P = FEM1D.compute_solution(t, x, α.(x_mid), κₚ.(x_mid), P₀, NQ)

point = lat.point
@save "figure4_results.jld2" point density x x_mid P t J centre minval width

