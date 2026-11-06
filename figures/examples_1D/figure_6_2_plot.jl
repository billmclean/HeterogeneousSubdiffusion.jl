using JLD2

include("compare_1D_solutions.jl")

@load "output/figure_6_2_results.jld2" point density x x_mid P t J flux

N = length(point)
fmt_density = ["o", "+", "x"]
fmt_flux = ["o", "+", "x"]
fmt_PJ = ["-", "-", "-"]

compare_1D_solutions(N, vec(point), density, fmt_density, flux, fmt_flux,
                      x, P, J, fmt_PJ, t, 2)

