import HeterogeneousSubdiffusion: OVecF64
import HeterogeneousSubdiffusion.RandomWalk as RW
import HeterogeneousSubdiffusion.FEM1D as FEM1D
import JLD2: @save
import Printf: @printf

dim = 1
N = 11
L = 1.0
R = 8

Nw = 1_000_000
snapshot = [0.05, 0.1, 0.5, 1.0, 100.0]
Δt = [0.025,  0.05, 0.1, 0.1, 1.0]
lat = RW.Lattice((N,), (L,))
println("$N lattice points and $Nw random walkers")
nt = Threads.nthreads()
println("$R realisations on $nt threads")

α(x) = (x < L/2 ? 0.6 : 1.0)
κₚ(x) = 0.1
κⱼ(x) = 1.0
h = L / N
τ = h^2
b(x) = (τ / (2 * dim * κₚ(x)))^(1/α(x))

α_lat = α.(lat.point)[:]
κₚ_lat = κₚ.(lat.point)[:]
b_lat = b.(lat.point)[:]

initial_state = zeros(Int64, Nw)
middle = (N+1) ÷ 2
fill!(initial_state, middle) # all walkers start in the middle cell
W_samples, X_samples, Nw = RW.realisations(R, initial_state, 
                                           snapshot, Δt, lat, α_lat, b_lat)
density, std_err = RW.expectation(W_samples, Nw, lat)
flux, flux_std_err = RW.expectation(X_samples, Nw, Δt)
@printf("Maximum standard error in the density = %0.5f\n", maximum(std_err))
@printf("Maximum standard error in the flux = %0.5f\n", maximum(flux_std_err))

N_FEM = 100
x = OVecF64(collect(range(0, L, N_FEM+1)), 0:N_FEM)
h = x[1:N_FEM] - x[0:N_FEM-1]
x_mid = x[0:N_FEM-1] + h/2
P₀ = zeros(N_FEM)
middle = N_FEM ÷ 2
P₀[middle] = P₀[middle+1] = L / (h[middle] + h[middle+1])
NQ = 10
println("$N_FEM finite elements")
println("$NQ quadrature points for the inverse Laplace transform")
t = snapshot
J, P = FEM1D.compute_solution(t, x, α.(x_mid), κⱼ.(x_mid), κₚ.(x_mid), P₀, NQ)

point = lat.point
@save "output/figure_bruce_results.jld2" point density x x_mid P t J flux

