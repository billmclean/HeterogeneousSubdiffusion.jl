import HeterogeneousSubdiffusion.RandomWalk as RW
import HeterogeneousSubdiffusion.MittagLeffler: MLQuad
import SpecialFunctions: erfcx
import OffsetArrays: OffsetVector
using Printf
using JLD2

include("exact_soln.jl")

function print_row(row, Nₓ, Nw_, Δt, save_density)
    lat = RW.Lattice([Nₓ], [L])
    α_lat = fill(α, Nₓ)
    h = L / Nₓ
    τ = h^2
    b = (τ / (2κₚ))^(1/α)
    b_lat = fill(b, Nₓ)
    start = time()
    initial_state, ∫p₀ = RW.assign_points(p₀, Nw_, lat)
    W_samples, X_samples, Nw = RW.realisations(R, initial_state, snapshot, Δt,
                                               lat, α_lat, b_lat, )
    density, std_err = RW.expectation(W_samples, Nw, lat; ∫p₀=∫p₀)
    flux, flux_std_err = RW.expectation(X_samples, Nw, Δt; ∫p₀=∫p₀)
    elapsed = time() - start
    if save_density
        xx = range(0, L, 201)
        yy = p.(xx, snapshot[1])
        point = lat.point
        @save "output/table2_plot_$row.jld2" xx yy point density
    end
    err_density = maximum(abs, density[:,1] - p.(lat.point[1,:], snapshot[1]))
    x = Float64[ n*h for n = 1:Nₓ-1 ]
    err_flux = maximum(abs, flux[:,1] - j.(x, snapshot[1]))
    @printf("%4d& %6d& %10.2e& %6.3f& %10.2e& %6.3f& %8.2f\\\\\n", 
            Nₓ, Nw÷1_000, err_density, maximum(std_err), 
            err_flux, maximum(flux_std_err), elapsed)
end

nrows = 6
Nₓ_vals = fill(16, nrows)
Nw_ratio = 4
Nw_vals = [ 10_000 * Nw_ratio^l for l = 0:nrows-1 ]
err_density = zeros(nrows)
snapshot = [1.0]
Δt = [0.1]
R = 8
nt = Threads.nthreads()
@printf("\nComputing R = %d realisations on %d threads.\n", R,nt)
@printf("Errors at time t = %0.1f, flux estimated using Δt = %0.2f\n",
        snapshot[1], Δt[1])

@printf("\n\n%4s  %6s  %10s  %6s  %10s  %6s  %8s\n\n", 
        "Nₓ", "N_w*", "P error", "std", "J error", "std", "seconds")
for row in eachindex(Nₓ_vals)
    local Nₓ, Nw_
    Nₓ = Nₓ_vals[row]
    Nw_ = Nw_vals[row]
    print_row(row, Nₓ, Nw_, Δt, true)
end

@printf("\nN_w* = Nw / 1000\n")


@printf("\n\nConvergence with increasing Nₓ \n")
Nₓ_vals = [10, 20, 40, 80]
nrows = length(Nₓ_vals)
Nw_vals = fill(2_000_000, nrows)

@printf("\n\n%4s  %6s  %10s  %6s  %10s  %6s  %8s\n\n", 
        "Nₓ", "N_w*", "P error", "std", "J error", "std", "seconds")
for row in eachindex(Nₓ_vals)
    local Nₓ, Nw_
    Nₓ = Nₓ_vals[row]
    Nw_ = Nw_vals[row]
    Δt[1] /= 2
    print_row(row, Nₓ, Nw_, Δt, false)
end
