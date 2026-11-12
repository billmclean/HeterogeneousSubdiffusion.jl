"""
Functions implementing the mixed finite element solver for 1D problems.
"""
module FEM1D

import ..OVecC64, ..AVecC64, ..VecF64, ..VecI64, ..AVecF64, ..OVecF64, 
       ..TridiagC64, ..AMatF64, ..OMatC64
import LinearAlgebra: lu!, ldiv!

"""
    contour_quadrature_rule!(z, w, t)

Computes the points `z[n]` and weights `w[n]` for the quadrature approximation
to the contour integral in the Laplace inversion formula at time `t`.  
"""
function contour_quadrature_rule!(z::OVecC64{AA}, w::OVecC64{AA}, 
                                  t::Float64) where {AA}
    NQ = lastindex(z)
    δ = 1.17210423
    Δξ = 1.08179214 / NQ
    λ = 4.49207528 * NQ / t
    for n = 0:NQ
        ξₙ = n * Δξ
        z[n] = λ * (1 - sin(complex(δ, -ξₙ)))
        z′ₙ = im * λ * cos(complex(δ, -ξₙ))
        w[n] = (Δξ / π) * exp(z[n] * t) * z′ₙ
    end
    w[0] /= 2
end

"""
    compute_transforms!(Ĵ, P̂, z, α, κⱼ, κₚ, P₀, h, A)

Solve the Schur complement equation to find `Ĵ(z)` and thence find `P̂(z)`.
"""
function compute_transforms!(Ĵ::AVecC64, P̂::AVecC64, z::ComplexF64, α::VecF64,
                             κⱼ::VecF64, κₚ::VecF64, P₀::VecF64, h::VecF64, 
                             A::TridiagC64)
    subdiag, diag, supdiag = A.dl, A.d, A.du
    Nₓ = length(h)
    # Entries of M
    for r = 1:Nₓ-1
        diag[r] = (κⱼ[r] * h[r] + κⱼ[r+1] * h[r+1]) / 3
    end
    for r = 1:Nₓ-2
        subdiag[r] = supdiag[r] = κⱼ[r+1] * h[r+1] / 6
    end
    # Add entries of B̂(z)D⁻¹C and compute RHS B̂(z)P₀
    cᵣ₊₁ = κₚ[1] * z^(-α[1])
    for r = 1:Nₓ-2
        cᵣ = cᵣ₊₁
        cᵣ₊₁ = κₚ[r+1] * z^(-α[r+1])
        diag[r] += cᵣ / h[r] + cᵣ₊₁ / h[r+1]
        subdiag[r] = supdiag[r] -= cᵣ₊₁ / h[r+1]
        Ĵ[r] = cᵣ * P₀[r] - cᵣ₊₁ * P₀[r+1]
    end
    cᵣ = cᵣ₊₁
    cᵣ₊₁ = κₚ[Nₓ] * z^(-α[Nₓ])
    diag[Nₓ-1] += cᵣ / h[Nₓ-1] + cᵣ₊₁ / h[Nₓ]
    Ĵ[Nₓ-1] = cᵣ * P₀[Nₓ-1] - cᵣ₊₁ * P₀[Nₓ]
    F = lu!(A)
    ldiv!(F, Ĵ)
    P̂[1] = Ĵ[1] / h[1]
    for r = 2:Nₓ-1
        P̂[r] = (Ĵ[r] - Ĵ[r-1]) / h[r]
    end
    P̂[Nₓ] = -Ĵ[Nₓ-1] / h[Nₓ]
    # Compute P̂
    for r = 1:Nₓ
        P̂[r] = (P₀[r] - P̂[r]) / z
    end
end

"""
    invert_transforms!(J, P, Ĵ, P̂)

Apply the quadrature approximation to the Laplace inversion formula to find 
the flux `J` and density `P` from their transforms `Ĵ` and `P̂`.
"""
function invert_transforms!(J::AVecF64, P::AVecF64,
                            Ĵ::OMatC64, P̂::OMatC64, w::OVecC64)
    Nₓ = lastindex(P)
    fill!(P, 0.0)
    fill!(J, 0.0)
    for n in eachindex(w)
        for r = 1:Nₓ-1
            J[r] += imag(w[n] * Ĵ[r,n])
        end
        for r = 1:Nₓ
            P[r] += imag(w[n] * P̂[r,n])
        end
    end
end

"""
    compute_solution(t, x, α, κ, P₀, NQ)

Compute the nodal values of the flux `J` and density `P` for each time `t[m]`.
"""
function compute_solution(t::VecF64, x::OVecF64, α::VecF64, κⱼ::VecF64,
                          κₚ::VecF64, P₀::VecF64, NQ::Int64)
    Nₓ = lastindex(x)
    h = zeros(Nₓ)
    for r = 1:Nₓ
        h[r] = x[r] - x[r-1]
    end
    M = length(t)
    J = zeros(0:Nₓ, 1:M)
    P = zeros(Nₓ, M)
    Ĵ = zeros(ComplexF64, 1:Nₓ-1, 0:NQ)
    P̂ = zeros(ComplexF64, 1:Nₓ, 0:NQ)
    z = zeros(ComplexF64, 0:NQ)
    w = zeros(ComplexF64, 0:NQ)
    A = TridiagC64(zeros(ComplexF64, Nₓ-2), zeros(ComplexF64, Nₓ-1),
                   zeros(ComplexF64, Nₓ-2))
    for m in eachindex(t)
        contour_quadrature_rule!(z, w, t[m])
        for n = 0:NQ
            Ĵₙ = view(Ĵ, 1:Nₓ-1, n)
            P̂ₙ = view(P̂, 1:Nₓ, n)
            compute_transforms!(Ĵₙ, P̂ₙ, z[n], α, κⱼ, κₚ, P₀, h, A)
        end
        Jₘ = view(J, :, m)
        Pₘ = view(P, :, m)
        invert_transforms!(Jₘ, Pₘ, Ĵ, P̂, w)
    end
    return J, P
end

"""
    wobbly_grid(Nₓ, L, wobble)

Compute a quasi-uniform grid `x[k]` over the interval `[0, L]`.  The third
argument must satisfy `0 ≤ wobble < 1/4`.  Setting `wobble = 0` results in a
uniform mesh.
"""
function wobbly_grid(Nₓ::Int64, L::Float64, wobble::Float64)
    x = OVecF64(undef, 0:Nₓ)
    @assert 0 ≤ wobble < 1/4
    x[0] = 0.0
    x[Nₓ] = L
    Δx = L / Nₓ
    for k = 1:Nₓ-1
        shift = wobble * 2 * (rand() - 1)
        x[k] = (k + shift) * Δx
    end
    return x
end

"""
    pcwise_constant_to_pcwise_linear_interp!(f_lin, f_const x)

Use linear interpolation on the midpoint values of a piecewise constant
function to obtain values at the endpoints of each interval.  Useful if
`f_const` holds the values of a piecewise constant approximation to `f`
and if this approximation is superconvergent at midpoints.
"""
function pcwise_constant_to_pcwise_linear_interp!(f_lin::OVecF64,
                                                  f_const::AVecF64,
                                                  x::OVecF64)
    Nₓ = lastindex(x)
    k = 1
    hₖ = x[k] - x[k-1]
    hₖ₊₁ = x[k+1] - x[k]
    grad = 2 * (f_const[k+1] - f_const[k]) / (hₖ₊₁ + hₖ)
    f_lin[0] = f_const[k] - grad * hₖ/2
    hₖ₊₁ = hₖ
    for k = 1:Nₓ-1
        hₖ = hₖ₊₁
        hₖ₊₁ = x[k+1] - x[k]
        grad = 2 * (f_const[k+1] - f_const[k]) / (hₖ₊₁ + hₖ)
        f_lin[k] = f_const[k] + grad * hₖ/2
    end
    k = Nₓ
    hₖ = hₖ₊₁
    f_lin[Nₓ] = f_const[k] + grad * hₖ / 2
end

"""
    pcwise_constant_to_pcwise_linear_interp(f_const, x)

Convenience function that allocates `f_lin` before calling
`pcwise_constant_to_pcwise_linear_interp!`.

"""
function pcwise_constant_to_pcwise_linear_interp(f_const::AVecF64,
                                                 x::OVecF64)
    Nₓ = lastindex(x)
    f_lin = OVecF64(zeros(Nₓ+1), 0:Nₓ)
    pcwise_constant_to_pcwise_linear_interp!(f_lin, f_const, x)
    return f_lin
end

"""
    step_points(P, x, idx)

Returns arrays `x_step` and `P_step` for plotting the density as a 
piecewise constant function.
"""
function step_points(P::AMatF64, x::OVecF64, idx::VecI64)
    Nₓ = lastindex(x)
    x_step = zeros(3Nₓ-1)
    P_step = zeros(3Nₓ-1, length(idx))
    for j = 1:Nₓ-1
        x_step[3j-2] = x[j-1]
        x_step[3j-1] = x[j]
        x_step[3j] = NaN
        for l in eachindex(idx)
            P_step[3j-2,l] = P_step[3j-1,l] = P[j,idx[l]]
            P_step[3j,l] = NaN
        end
    end
    j = Nₓ
    x_step[3j-2] = x[j-1]
    x_step[3j-1] = x[j]
    for l in eachindex(idx)
        P_step[3j-2,l] = P_step[3j-1,l] = P[j,idx[l]]
    end
    return x_step, P_step
end

end # module
