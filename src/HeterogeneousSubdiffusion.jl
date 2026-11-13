module HeterogeneousSubdiffusion

import OffsetArrays: OffsetVector, OffsetMatrix
import LinearAlgebra: Tridiagonal

const VecI64 = Vector{Int64}
const MatI64 = Matrix{Int64}
const AMatI64 = AbstractMatrix{Int64}

const VecF64 = Vector{Float64}
const VecC64 = Vector{ComplexF64}
const OVecF64 = OffsetVector{Float64, VecF64}
const OVecC64 = OffsetVector{ComplexF64, VecC64}


const MatF64 = Matrix{Float64}
const MatC64 = Matrix{ComplexF64}
const OMatC64 = OffsetMatrix{ComplexF64, MatC64}
const OMatF64 = OffsetMatrix{Float64, MatF64}

const AVecF64 = AbstractVector{Float64}
const AMatF64 = AbstractMatrix{Float64}
const AVecC64 = AbstractVector{ComplexF64}
const TridiagC64 = Tridiagonal{ComplexF64, Vector{ComplexF64}}

function Gaussian(x, centre, radius)
    dist² = (x[1] - centre[1])^2 + (x[2] - centre[2])^2
    return exp(-dist² / radius^2) / (π * radius^2)
end

function dimple(x::Float64, centre::Float64; minval=0.5, width=0.1)
    t = (x - centre) / width
    return (minval + t^2) / (1 + t^2)
end

function dimple(x::AVecF64, centre::AVecF64; minval=0.5,
                radius=0.1)
    dist² = (x[1] - centre[1])^2 + (x[2] - centre[2])^2
    r = dist² / radius^2
    return (minval + r) / (1 + r)
end

include("submodules/MittagLeffler.jl")
include("submodules/RandomWalk.jl")
include("submodules/FEM1D.jl")
include("submodules/FEM2D.jl")

end # module HeterogeneousSubdiffusion
