import HeterogeneousSubdiffusion.RandomWalk as RW
import HeterogeneousSubdiffusion.MittagLeffler: MLQuad
import SpecialFunctions: erfcx
import OffsetArrays: OffsetVector
using Printf
using PythonPlot

const L = float(π)
const T = 1.0
#const α = 0.5
const α = 1.0 
const κₚ = 1.0
wobble = 0.0

if α == 1.0
    @printf("Classical diffusion\n")
    p(x, t) = 1 + exp(-t) * cos(x)
    flux(x, t) = exp(-t) * sin(x)
else 
    @printf("Fractional diffusion with α = %g\n", α)
    if α == 0.5
        p(x, t) = 1 + erfcx(sqrt(t)) * cos(x)
    else
        Eα = MLQuad(α, 1.0, 10, :hyperbola)
        p(x, t) = 1 + Eα(-t^α) * cos(x)
    end
    Eαα = MLQuad(α, α, 10, :hyperbola)
    flux(x, t) = t^(α-1) * Eαα(-t) * sin(x)
end
p₀(x) = 1 + cos(x)

if wobble == 0.0
    @printf("Using uniform spatial grids\n")
else
    @printf("Using non-uniform spatial grids with wobble = %g\n", wobble)
end

@printf("\nConvergence as h -> 0\n")
@printf("\n\n%4s  %10s  %10s  %6s  %8s  %8s\n\n", 
        "Nₓ", "N_w", "P", "rate", "std_err", "seconds")
Nₓ_vals = [10, 20, 40, 80]
nrows = length(Nₓ_vals)
err_P = zeros(nrows)
N_w = nwalkers_per_thread = 500
snapshot = [1.0]
for row in eachindex(Nₓ_vals)
#row = 4
    local Nₓ, lat, α_lat, Δx, b, b_lat, start, tally
    local P, std_err, ∫p₀, N_w, ratio_P, xx, start, elapsed
    global nwalkers_per_thread
    Nₓ = Nₓ_vals[row]
    lat = RW.Lattice([Nₓ], [L])
    α_lat = fill(α, Nₓ)
    Δx = L / Nₓ
    b = (Δx^2 / (2κₚ))^(1/α)
    b_lat = fill(b, Nₓ)
    start = time()
    initial_state, ∫p₀ = RW.start_points(p₀, nwalkers_per_thread, lat)
    tally = RW.parallel_walk(initial_state, α_lat, b_lat, snapshot, lat)
    P, std_err, N_w = RW.expected_density(tally, lat, ∫p₀)
    elapsed = time() - start
    err_P[row] = RW.L2_error(P[:], p.(lat.point[:], snapshot[1]), lat)
    if row == 1
        @printf("%4d& %10d& %10.2e& %6s  %8s  %8.4f\\\\\n", 
                Nₓ, N_w, err_P[row], "", "", elapsed)
    else
        ratio_P = log2(err_P[row-1] / err_P[row])
        @printf("%4d& %10d& %10.2e& %6.3f  %8.5f  %8.4f\\\\\n", 
                Nₓ, N_w, err_P[row], ratio_P, maximum(std_err), elapsed)
    end
    figure(row)
    xx = range(0, L, 201)
    plot(lat.point[:], P[:], "o", xx, p.(xx, 1.0))
    grid(true)
    savefig("soln$row.pdf")
    nwalkers_per_thread *= 16
end
#


#@printf("\n\nConvergence with increasing NQ \n")
#@printf("\n\n%4s  %4s  %10s  %6s  %10s  %6s  %10s  %6s\n\n",
#        "Nₓ", "NQ", "P mid", "ratio", "P node", "ratio", "J", "ratio")
#NQ_vals = [2, 3, 4, 5, 6, 7]
#nrows = length(NQ_vals)
#err_Pmid = zeros(nrows)
#err_Pnode = zeros(nrows)
#err_J = zeros(nrows)
#Nₓ = 1280
#x = OffsetVector(collect(range(0, L, Nₓ+1)), 0:Nₓ)
#h = x[1:Nₓ] - x[0:Nₓ-1]
#x_mid = x[0:Nₓ-1] + h/2
#P₀ = p₀.(x_mid)
#for row in eachindex(NQ_vals)
#    NQ = NQ_vals[row]
#    t = [1.0]
#    J, P = FEM1D.compute_solution(t, x, fill(α, Nₓ), fill(κ, Nₓ), P₀, NQ)
#    err_Pmid[row] = maximum(abs, P[:,1] - p.(x_mid, t[1]))
#    P_node = FEM1D.pcwise_constant_to_pcwise_linear_interp(P[:,1], x)
#    err_Pnode[row] = maximum(abs, P_node - p.(x, t[1]))
#    err_J[row] = maximum(abs, J - flux.(x, t[1]))
#    if row == 1
#        @printf("%4d& %4d& %10.2e& %6s& %10.2e& %6s& %10.2e& %6s\\\\\n", 
##        @printf("%4d  %4d  %10.2e  %6s  %10.2e  %6s  %10.2e\n", 
#                Nₓ, NQ, err_Pmid[row], "", err_Pnode[row], "", err_J[row], "")
#    else
#        ratio_Pmid  = err_Pmid[row-1] / err_Pmid[row]
#        ratio_Pnode = err_Pnode[row-1] / err_Pnode[row]
#        ratio_J     = err_J[row-1] / err_J[row]
#        @printf("%4d& %4d& %10.2e& %6.2f& %10.2e& %6.2f& %10.2e& %6.2f\\\\\n", 
##        @printf("%4d  %4d  %10.2e  %6.3f  %10.2e  %6.3f  %10.2e  %6.3f\n", 
#                Nₓ, NQ, err_Pmid[row], ratio_Pmid, err_Pnode[row], ratio_Pnode, 
#                err_J[row], ratio_J)
#    end
#end
