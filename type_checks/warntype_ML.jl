import HeterogeneousSubdiffusion.MittagLeffler as ML
import HeterogeneousSubdiffusion.MittagLeffler: QSum, MLQuad, MLQuadPos,
                                                MLQuadNeg

code_warntype(ML.rΓ, (Float64,))

code_warntype(ML.QSumP, (Type{Float64}, Int64))

code_warntype(ML.QSumH, (Type{Float64}, Int64))

code_warntype(ML.MLQuad, (Float64, Float64, Int64,  Symbol, Float64))

code_warntype(ML.mlfunc, (Float64, Float64, ComplexF64, QSum{Float64}, Float64))

code_warntype(ML.f1, (Float64, Float64, ComplexF64, ComplexF64, Float64))

E = MLQuad(0.5, 1.0, 10, :hyperbola)
code_warntype(E, (Float64,))

code_warntype(ML.mlfunc_pos, (Float64, Float64, Float64, QSum{Float64}, Float64))

code_warntype(ML.f_pos, (Float64, Float64, ComplexF64, Float64, Float64))

code_warntype(ML.mlfunc_neg1, 
              (Float64, Float64, Float64, QSum{Float64}, Float64))

code_warntype(ML.mlfunc_neg2, 
              (Float64, Float64, Float64, QSum{Float64}, Float64))

code_warntype(ML.f_neg, (Float64, Float64, ComplexF64, Float64, Float64))

code_warntype(ML.ψ1, (Float64, ComplexF64, Int64))

code_warntype(ML.ψ2, (Float64, ComplexF64, Int64))
