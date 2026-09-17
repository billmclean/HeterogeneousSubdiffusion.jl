using JLD2

include("compare_1D_solutions.jl")

@load "figure3_results.jld2" point density x x_mid P t

N = length(point)
fmt_density = [":", "--", "-."]
fmt_P = [ "o", "+", "x" ]
compare_1D_solutions(N, density, fmt_density, x, x_mid, 
                     P, fmt_P, t, "figure3.pdf")
