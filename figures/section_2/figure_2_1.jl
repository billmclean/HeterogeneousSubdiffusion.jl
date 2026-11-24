using Ferrite, FerriteViz
using CairoMakie
import HeterogeneousSubdiffusion.RandomWalk as RW

N = [8, 5]
L = [2.0, 1.0]
grid = generate_grid(Quadrilateral, (N[1], N[2]), 
                     Ferrite.Vec(0.0, 0.0), Ferrite.Vec(L[1], L[2]))
fig = Figure(size=(600,400))
ax = Axis(fig[1,1], aspect=2)
meshplot!(ax, grid; celllabels=true)
save("figure_2_1.png", fig)

lat = RW.Lattice(N, L)
for k in (20, 16, 33)
    println("Neighbours of point $k are ", lat.neighbour[:,k])
end
