import HeterogeneousSubdiffusion: FEM2D
using Ferrite, FerriteViz
using CairoMakie
using JLD2

@load "output/figure_6_8.jld2" dh U t common_range


dh_density = DofHandler(dh.grid)
add!(dh_density, :density, DiscontinuousLagrange{RefTriangle, 0}())
close!(dh_density)

flux_range, density_range = FEM2D.dof_ranges(dh)

fig = []
for n in eachindex(t)
    local U_density, ds_density, ax
    U_density = U[density_range, n]
    ds_density = FEData(dh_density, U_density)
    push!(fig, Figure(size=(1200,900)))
    ax = Axis3(fig[n][1, 1], azimuth = -3π/8, elevation = 0.4,
               limits=(nothing, nothing, (0, 2)))
#    ax = Axis3(fig[n][1, 1], azimuth = -3π/8, elevation = 0.4)
    p_surf = surfaceplot!(ax, ds_density; colorrange=common_range, 
                          colormap=:jet1)
    p_surf.rasterize = 4
    save("output/figure_6_8_$n.pdf", fig[n])
end

