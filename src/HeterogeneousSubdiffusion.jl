module HeterogeneousSubdiffusion

import OffsetArrays: OffsetVector, OffsetMatrix
import LinearAlgebra: Tridiagonal

const VecI64 = Vector{Int64}
const MatI64 = Matrix{Int64}
const AMatI64 = AbstractMatrix{Int64}
const VecF64 = Vector{Float64}
const MatF64 = Matrix{Float64}
const OVecF64 = OffsetVector{Float64}
const OMatF64 = OffsetMatrix{Float64}
const AVecF64 = AbstractVector{Float64}
const AMatF64 = AbstractMatrix{Float64}
const OVecC64 = OffsetVector{ComplexF64}
const OMatC64 = OffsetMatrix{ComplexF64}
const AVecC64 = AbstractVector{ComplexF64}
const TridiagC64 = Tridiagonal{ComplexF64, Vector{ComplexF64}}

include("submodules/RandomWalk.jl")
include("submodules/FEM1D.jl")

end # module HeterogeneousSubdiffusion
