import HeterogeneousSubdiffusion: FEM1D
import OffsetArrays: OffsetVector
using Printf

include("exact_soln.jl")

@printf("\nConvergence as h -> 0\n")
#@printf("\n\n%4s  %4s  %10s  %6s  %10s  %6s  %10s  %6s\n\n",
#        "Nₓ", "NQ", "P mid", "rate", "P node", "rate", "J", "rate")
@printf("\n\n%4s  %4s  %10s  %6s  %10s  %6s\n\n",
        "Nₓ", "NQ", "P mid", "rate", "J", "rate")
Nₓ_vals = [20, 40, 80, 160, 320]
nrows = length(Nₓ_vals)
err_Pmid = zeros(nrows)
err_Pnode = zeros(nrows)
err_J = zeros(nrows)
elapsed = zeros(nrows)
for row in eachindex(Nₓ_vals)
    local Nₓ, NQ, x, h, x_mid, P₀, t, J, P, ratio_Pmid, ratio_Pnode, ratio_J
    Nₓ = Nₓ_vals[row]
    NQ = 10
    x = FEM1D.wobbly_grid(Nₓ, L, wobble)
    h = x[1:Nₓ] - x[0:Nₓ-1]
    x_mid = x[0:Nₓ-1] + h/2
    P₀ = p₀.(x_mid)
    t = [1.0]
    start = time()
    J, P = FEM1D.compute_solution(t, x, fill(α, Nₓ), fill(κⱼ, Nₓ), 
                                  fill(κₚ, Nₓ), P₀, NQ)
    elapsed[row] = time() - start
    err_Pmid[row] = maximum(abs, P[:,1] - p.(x_mid, t[1]))
    P_node = FEM1D.pcwise_constant_to_pcwise_linear_interp(P[:,1], x)
    err_Pnode[row] = maximum(abs, P_node - p.(x, t[1]))
    err_J[row] = maximum(abs, J - j.(x, t[1]))
    if row == 1
#        @printf("%4d& %4d& %10.2e& %6s& %10.2e& %6s& %10.2e& %6s\\\\\n", 
#                Nₓ, NQ, err_Pmid[row], "", err_Pnode[row], "", err_J[row], "")
        @printf("%4d& %4d& %10.2e& %6s& %10.2e& %6s\\\\\n", 
                Nₓ, NQ, err_Pmid[row], "", err_J[row], "")
    else
        ratio_Pmid  = log2(err_Pmid[row-1] / err_Pmid[row])
        ratio_Pnode = log2(err_Pnode[row-1] / err_Pnode[row])
        ratio_J     = log2(err_J[row-1] / err_J[row])
#        @printf("%4d& %4d& %10.2e& %6.3f& %10.2e& %6.3f& %10.2e& %6.3f\\\\\n", 
#                Nₓ, NQ, err_Pmid[row], ratio_Pmid, err_Pnode[row], ratio_Pnode, 
#                err_J[row], ratio_J)
        @printf("%4d& %4d& %10.2e& %6.3f& %10.2e& %6.3f\\\\\n", 
                Nₓ, NQ, err_Pmid[row], ratio_Pmid, err_J[row], ratio_J)
    end
end

@printf("\nMax runtime = %0.2e\n", elapsed[end])

@printf("\n\nConvergence with increasing NQ \n")
#@printf("\n\n%4s  %4s  %10s  %6s  %10s  %6s  %10s  %6s\n\n",
#        "Nₓ", "NQ", "P mid", "ratio", "P node", "ratio", "J", "ratio")
@printf("\n\n%4s  %4s  %10s  %6s  %10s  %6s\n\n",
        "Nₓ", "NQ", "P mid", "ratio", "J", "ratio")
NQ_vals = [2, 3, 4, 5, 6, 7]
nrows = length(NQ_vals)
err_Pmid = zeros(nrows)
err_Pnode = zeros(nrows)
err_J = zeros(nrows)
Nₓ = 1280
x = OffsetVector(collect(range(0, L, Nₓ+1)), 0:Nₓ)
h = x[1:Nₓ] - x[0:Nₓ-1]
x_mid = x[0:Nₓ-1] + h/2
P₀ = p₀.(x_mid)
elapsed = zeros(nrows)
for row in eachindex(NQ_vals)
    NQ = NQ_vals[row]
    t = [1.0]
    start = time()
    J, P = FEM1D.compute_solution(t, x, fill(α, Nₓ), fill(κⱼ, Nₓ),
                                  fill(κₚ, Nₓ), P₀, NQ)
    elapsed[row] = time() - start
    err_Pmid[row] = maximum(abs, P[:,1] - p.(x_mid, t[1]))
    P_node = FEM1D.pcwise_constant_to_pcwise_linear_interp(P[:,1], x)
    err_Pnode[row] = maximum(abs, P_node - p.(x, t[1]))
    err_J[row] = maximum(abs, J - j.(x, t[1]))
    if row == 1
#        @printf("%4d& %4d& %10.2e& %6s& %10.2e& %6s& %10.2e& %6s\\\\\n", 
#                Nₓ, NQ, err_Pmid[row], "", err_Pnode[row], "", err_J[row], "")
        @printf("%4d& %4d& %10.2e& %6s& %10.2e& %6s\\\\\n", 
                Nₓ, NQ, err_Pmid[row], "", err_J[row], "")
    else
        ratio_Pmid  = err_Pmid[row-1] / err_Pmid[row]
        ratio_Pnode = err_Pnode[row-1] / err_Pnode[row]
        ratio_J     = err_J[row-1] / err_J[row]
#        @printf("%4d& %4d& %10.2e& %6.2f& %10.2e& %6.2f& %10.2e& %6.2f\\\\\n", 
#                Nₓ, NQ, err_Pmid[row], ratio_Pmid, err_Pnode[row], ratio_Pnode, 
#                err_J[row], ratio_J)
        @printf("%4d& %4d& %10.2e& %6.2f& %10.2e& %6.2f\\\\\n", 
                Nₓ, NQ, err_Pmid[row], ratio_Pmid, err_J[row], ratio_J)
    end
end

@printf("\nMax runtime = %0.2e\n", elapsed[end])

