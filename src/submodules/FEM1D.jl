module FEM1D

import ..OVecC64, ..AVecC64, ..VecF64, ..AVecF64, ..OVecF64, 
       ..TridiagC64, ..OMatC64
import LinearAlgebra: lu!, ldiv!

function contour_quadrature_rule!(z::OVecC64, w::OVecC64, t::Float64)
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

function compute_transforms!(ĵ::AVecC64, p̂::AVecC64, z::ComplexF64, α::VecF64,
                             κ::VecF64, P₀::VecF64, h::VecF64, A::TridiagC64)
    subdiag, diag, supdiag = A.dl, A.d, A.du
    Nₓ = length(h)
    # Entries of Mᵩ
    for r = 1:Nₓ-1
        diag[r] = (1/3) * (h[r] + h[r+1])
    end
    for r = 1:Nₓ-2
        subdiag[r] = supdiag[r] = h[r+1]/6
    end
    # Add entries of B̂(z)M⁻¹C and compute RHS B̂(z)P₀
    cᵣ₊₁ = κ[1] * z^(-α[1])
    for r = 1:Nₓ-2
        cᵣ = cᵣ₊₁
        cᵣ₊₁ = κ[r+1] * z^(-α[r+1])
        diag[r] += cᵣ / h[r] + cᵣ₊₁ / h[r+1]
        subdiag[r] = supdiag[r] -= cᵣ₊₁ / h[r+1]
        ĵ[r] = cᵣ * P₀[r] - cᵣ₊₁ * P₀[r+1]
    end
    cᵣ = cᵣ₊₁
    cᵣ₊₁ = κ[Nₓ] * z^(-α[Nₓ])
    diag[Nₓ-1] += cᵣ / h[Nₓ-1] + cᵣ₊₁ / h[Nₓ]
    ĵ[Nₓ-1] = cᵣ * P₀[Nₓ-1] - cᵣ₊₁ * P₀[Nₓ]
    F = lu!(A)
    ldiv!(F, ĵ)
    p̂[1] = ĵ[1] / h[1]
    for r = 2:Nₓ-1
        p̂[r] = (ĵ[r] - ĵ[r-1]) / h[r]
    end
    p̂[Nₓ] = -ĵ[Nₓ-1] / h[Nₓ]
    # Compute p̂
    for r = 1:Nₓ
        p̂[r] = (P₀[r] - p̂[r]) / z
    end
end

function invert_transforms!(j::AVecF64, p::AVecF64,
                            ĵ::OMatC64, p̂::OMatC64, w::OVecC64)
    Nₓ = lastindex(p)
    fill!(p, 0.0)
    fill!(j, 0.0)
    for n in eachindex(w)
        for r = 1:Nₓ-1
            j[r] += imag(w[n] * ĵ[r,n])
        end
        for r = 1:Nₓ
            p[r] += imag(w[n] * p̂[r,n])
        end
    end
end

function compute_solution(t::VecF64, x::OVecF64, α::VecF64, κ::VecF64,
                          P₀::VecF64, NQ::Int64)
    Nₓ = lastindex(x)
    h = zeros(Nₓ)
    for r = 1:Nₓ
        h[r] = x[r] - x[r-1]
    end
    M = length(t)
    j = zeros(0:Nₓ, 1:M)
    p = zeros(Nₓ, M)
    ĵ = zeros(ComplexF64, 1:Nₓ-1, 0:NQ)
    p̂ = zeros(ComplexF64, 1:Nₓ, 0:NQ)
    z = zeros(ComplexF64, 0:NQ)
    w = zeros(ComplexF64, 0:NQ)
    A = TridiagC64(zeros(ComplexF64, Nₓ-2), zeros(ComplexF64, Nₓ-1),
                   zeros(ComplexF64, Nₓ-2))
    for m in eachindex(t)
        contour_quadrature_rule!(z, w, t[m])
        for n = 0:NQ
            ĵₙ = view(ĵ, 1:Nₓ-1, n)
            p̂ₙ = view(p̂, 1:Nₓ, n)
            compute_transforms!(ĵₙ, p̂ₙ, z[n], α, κ, P₀, h, A)
        end
        jₘ = view(j, :, m)
        pₘ = view(p, :, m)
        invert_transforms!(jₘ, pₘ, ĵ, p̂, w)
    end
    return j, p
end

end # module
