using PythonPlot
import HeterogeneousSubdiffusion.FEM1D as FEM1D
import HeterogeneousSubdiffusion: MatF64, OVecF64, VecF64, OMatF64

function compare_1D_solutions(N::Int64, point::VecF64, density::MatF64, 
                              fmt_density::Vector{String},
                              flux::MatF64, fmt_flux::Vector{String},
                              x::OVecF64, P::MatF64, J::OMatF64,
                              fmt_PJ::Vector{String}, t::VecF64,
                              figno::Int64)
    x_RW = OVecF64(collect(range(x[0], x[end], N+1)), 0:N)
    M = length(t)
    idx = collect(1:M)
    x_step, P_step = FEM1D.step_points(P, x, idx)
    figure(figno)
    xlabel(L"$x$")
    ylabel(L"density $p(x,t)$")
    labels = String[]
    for i in eachindex(t)
        plot(x_step, P_step[:,i], fmt_PJ[i], label=L"$t = %$(t[i])$ FE")
    end     
    for i in eachindex(t)
        plot(point, density[:,i], fmt_density[i], 
             label=L"$t = %$(t[i])$ MC")
    end     
    legend()
    grid(true)
    filename = "output/figure_6_$(figno)_P.pdf"
    println("Writing to ", filename)
    savefig(filename)

    figure(figno+1)
    N_FEM = lastindex(x)
    for i = 1:3
        plot(x[0:N_FEM], J[0:N_FEM,i], fmt_PJ[i], label=L"$t = %$(t[i])$ FE")
    end
    for i in eachindex(t)
        plot(x_RW[1:N-1], flux[:,i], fmt_flux[i], 
             label=L"$t = %$(t[i])$ MC")
    end     
    xlabel(L"$x$")
    ylabel(L"flux $j(x,t)$")
    legend()
    grid(true)
    filename = "output/figure_6_$(figno)_J.pdf"
    println("Writing to ", filename)
    savefig(filename)
end 
