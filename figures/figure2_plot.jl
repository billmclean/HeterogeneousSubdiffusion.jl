import HeterogeneousSubdiffusion.RandomWalk as RW
using PythonPlot
using JLD2
using OffsetArrays

@load "results.jld2" point density x x_mid P t

N = length(point)
x_RW = OffsetVector{Float64}(collect(range(x[0], x[end], N+1)), 0:N)

idx = [1, 2, 3]
x_stairs, p_stairs = RW.staircase_points(density, x_RW, idx)

figure(1)
plot(x_mid, P, "-", x_stairs, p_stairs', ":")
xlabel(L"$x$")
s = String[]
for i in eachindex(t)
    push!(s, L"$t = %$(t[i])$ FEM")
end
for i in eachindex(t)
    push!(s, L"$t = %$(t[i])$ MC")
end
legend(s)

savefig("figure2.pdf")
