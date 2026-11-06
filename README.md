# HeterogeneousSubdiffusion.jl

Source code for the paper **Monte Carlo and Mixed Finite Element Schemes for
Heterogeneous Subdiffusion**.

The Monte Carlo code runs each of the $R=8$ realisations in a separate 
thread, so start Julia with the `-t 8` option if your processor has at
least 8 cores.

Look in `figures/` for the scripts used to generate the figures.  In most
cases a 'compute' script outputs a `.jld2` file with the solution(s), and
a corresponding 'plot' script creates the pdf(s).  The scripts should run
as is in any recent Linux version, and probably also in MacOS, but will 
need tweaking for Windows.  The `examples_2D/figure_6_8.jl` script assumes
that `gmsh` is installed. 

Look in `tables/` for the scripts used to generate the tables.

