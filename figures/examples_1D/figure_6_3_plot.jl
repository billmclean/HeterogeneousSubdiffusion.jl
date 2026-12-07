using JLD2
import HeterogeneousSubdiffusion: dimple

include("compare_1D_solutions.jl")

@load "output/figure_6_3_results.jld2" point density x x_mid P t J flux 
@load "output/figure_6_3_results.jld2" centre minval width

N = length(point)
fmt_density = ["o", "+", "x"]
fmt_flux = ["o", "+", "x"]
fmt_PJ = ["-", "-", "-"]

compare_1D_solutions(N, vec(point), density, fmt_density, flux, fmt_flux,
                      x, P, J, fmt_PJ, t, 3)

figure(6)
xx = range(0, L, 201)
yy = dimple.(xx, centre; minval=minval, width=width)
plot(xx, yy)
axis((-0.05, 1.05, -0.05, 1.05))
grid(true)
xlabel(L"$x$")
ylabel(L"$\alpha(x)$")
savefig("output/figure_6_3_alpha.pdf")

