using PythonPlot
using JLD2

nrows = 6
for row = 1:nrows
    local xx, yy, point, P
    figure(row)
    @load "output/table2_plot_$row.jld2" xx yy point P
    plot(xx, yy, "-", point[:], P[:], "o")
    savefig("output/fig_$row.pdf")
end
