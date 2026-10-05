using Ferrite, FerriteViz
using CairoMakie
using JLD2

@load "output/figure1.jld2" snapshot dh_FE U_FE dh_MC U_MC common_range

fig = []
for k in eachindex(snapshot)
    local p
    push!(fig, Figure(size=(1100,500)))
    FE_ax = Axis(fig[k][1,1], aspect=1)
    p_FE = FerriteViz.solutionplot!(FE_ax, dh_FE, U_FE[:,k]; color=:density,
                                    colorrange=common_range, colormap=:jet1)
    MC_ax = Axis(fig[k][1,2], aspect=1)
    p_MC = FerriteViz.solutionplot!(MC_ax, dh_MC, U_MC[:,k]; color=:density,
                                    colorrange=common_range, colormap=:jet1)
    Colorbar(fig[k][1,3], p_MC)
    save("output/figure1_$k.png", fig[k])
end

