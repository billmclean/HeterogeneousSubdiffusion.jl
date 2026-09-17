using JLD2

include("compare_1D_solutions.jl")

@load "figure2_results.jld2" point density x x_mid P t

N = length(point)
fmt_density = [":", "--", "-."]
fmt_P = ["-", "-", "-"]
compare_1D_solutions(N, density, fmt_density, x, x_mid, 
                     P, fmt_P, t, "figure2.pdf")
