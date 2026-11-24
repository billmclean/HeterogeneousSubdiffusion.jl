import HeterogeneousSubdiffusion: FEM1D
using OffsetArrays
using PythonPlot

NQ = 10
t = [0.5, 1.0, 5.0]
z = OffsetVector{ComplexF64}(undef, 0:NQ)
w = OffsetVector{ComplexF64}(undef, 0:NQ)

figure(1)
marker = ["o", "x", "+"]
for i in eachindex(t)
    FEM1D.contour_quadrature_rule!(z, w, t[i])
    plot(real.(z[0:NQ]), imag.(z[0:NQ]), marker[i], label=L"t = %$(t[i])")
end
legend()
grid(true)
xlabel("Re(z)")
ylabel("Im(z)")
plotshow()
savefig("figure_5_1.pdf")
