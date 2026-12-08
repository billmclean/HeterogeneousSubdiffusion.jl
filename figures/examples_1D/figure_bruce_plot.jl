using JLD2


@load "output/figure_bruce_results.jld2" point density x x_mid P t J flux

N = length(point)
fmt_density = ["o", "+", "x", "v"]
fmt_flux = fmt_density
fmt_PJ = ["-", "-", "-", "-"]
point = vec(point)

figure(1)
for i in eachindex(t)
    plot(point, density[:,i], "o--", label=L"$t = %$(t[i])$")
end
legend()
grid(true)
xlabel("x")
ylabel("density")
title("Monte-Carlo Simulation")
savefig("output/bruce_MC.pdf")

figure(2)
for i in eachindex(t)
    plot(x_mid, P[:,i], "-", label=L"$t = %$(t[i])$")
end
legend()
grid(true)
xlabel("x")
ylabel(L"$p(x,t)$")
title("Mixed Finite Element Solution")
savefig("output/bruce_FE.pdf")
