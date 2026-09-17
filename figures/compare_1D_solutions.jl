using PythonPlot
import HeterogeneousSubdiffusion.RandomWalk as RW
import HeterogeneousSubdiffusion.RandomWalk: MatF64, OVecF64, VecF64 

function compare_1D_solutions(N::Int64, density::MatF64, 
                              fmt_density::Vector{String},
                              x::OVecF64, x_mid::VecF64, P::MatF64, 
                              fmt_P::Vector{String}, t::VecF64,
                              filename::String)
    x_RW = OVecF64(collect(range(x[0], x[end], N+1)), 0:N)
    M = length(t)
    idx = collect(1:M)
    x_stairs, p_stairs = RW.staircase_points(density, x_RW, idx)
    figure(1)
    xlabel(L"$x$")
    labels = String[]
    for i in eachindex(t)
        plot(x_mid, P[:,i], fmt_P[i], label=L"$t = %$(t[i])$ FEM")
    end     
    for i in eachindex(t)
        plot(x_stairs, vec(p_stairs[i,:]), fmt_density[i], 
             label=L"$t = %$(t[i])$ MC")
    end     
    legend()
    savefig(filename)
end 
