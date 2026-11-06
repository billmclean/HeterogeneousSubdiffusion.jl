import HeterogeneousSubdiffusion: FEM2D
using Ferrite
import Printf: @printf

include("exact_solution.jl")

function assembled_matrix(z, dh, ch, flux_cellvalues, density_cellvalues)
    FEM2D.assembled_matrix(z, x -> α, κⱼ, κₚ, dh, ch,
                          flux_cellvalues, density_cellvalues)
end

function compute_errors(Uⁿ, tₙ, dh, flux_cellvalues)
    flux_range, density_range = FEM2D.dof_ranges(dh)
    p_analytic = zeros(ndofs(dh))
    apply_analytical!(p_analytic, dh, :density, x -> p(x, tₙ))
    err_p = maximum(abs, Uⁿ[density_range] - p_analytic[density_range])
    qr = flux_cellvalues.qr
    Nₕ = getncells(dh.grid)
    M = getnquadpoints(qr)
    jvals = [ [zero(Vec{2}) for _ in 1:M] for _ in 1:Nₕ ]
    for cell in CellIterator(dh)
        reinit!(flux_cellvalues, cell)
        Jᴷ = Uⁿ[celldofs(cell)][dof_range(dh, :flux)]
        for m = 1:M
            jvals[cellid(cell)][m] = function_value(flux_cellvalues, m, Jᴷ)
        end
    end
    proj_J = L2Projector(Lagrange{RefQuadrilateral, 1}()^2, dh.grid)
    ΠJ = project(proj_J, jvals, qr)
    err_p = maximum(abs, Uⁿ[density_range] - p_analytic[density_range])
        grid = dh.grid
    j1_analytic = zeros(ndofs(dh))
    j2_analytic = zeros(ndofs(dh))
    apply_analytical!(j1_analytic, proj_J.dh, :_, x -> j₁(x, tₙ))
    apply_analytical!(j2_analytic, proj_J.dh, :_, x -> j₂(x, tₙ))
    err_ΠJ = 0.0
    for n in eachindex(ΠJ)
        j_n = ΠJ[n]
        next_err = hypot(j_n[1] - j1_analytic[n], j_n[2] - j2_analytic[n])
        err_ΠJ = max(err_ΠJ, next_err)
    end
    return err_p, err_ΠJ
end

N = [20, 20]
NQ = 10
t = [1.0]
nrows = 5
err_p = zeros(nrows)
err_ΠJ = zeros(nrows)

@printf("%5s  %5s  %8s  %10s  %6s  %10s  %6s  %6s\n\n", 
        "N₁", "N₂", "ndofs", "density", "rate", "flux", "rate", "secs")
for row = 1:nrows
    start = time()
    dh, ch, flux_cellvalues, density_cellvalues = begin
        FEM2D.setup_FEM(N[1], N[2], lower_left, upper_right, Quadrilateral,
                        RefQuadrilateral)
    end
    U = FEM2D.compute_solution(dh, ch, flux_cellvalues, density_cellvalues,
                               assembled_matrix, p₀, t, NQ)
    err_p[row], err_ΠJ[row] = compute_errors(U[:,1], t[1], dh, flux_cellvalues)
    elapsed = time() - start
    if row == 1
        @printf("%5d& %5d& %8d& %10.2e& %6s& %10.2e& %6s& %6.2f\\\\\n", 
                N[1], N[2], ndofs(dh), err_p[row], "", err_ΠJ[row], "", elapsed)
    else
        rate_p  = log2(err_p[row-1]  / err_p[row])
        rate_ΠJ = log2(err_ΠJ[row-1] / err_ΠJ[row])
        @printf("%5d& %5d& %8d& %10.2e& %6.3f& %10.2e& %6.3f& %6.2f\\\\\n", 
                N[1], N[2], ndofs(dh), err_p[row], rate_p, 
                err_ΠJ[row], rate_ΠJ, elapsed)
    end
    N .*= 2
end
