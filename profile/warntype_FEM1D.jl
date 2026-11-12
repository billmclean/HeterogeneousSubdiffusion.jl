import HeterogeneousSubdiffusion.FEM1D as FEM1D
import HeterogeneousSubdiffusion: OVecC64, VecC64, VecF64, TridiagC64, OMatC64,
                                  MatC64
import LinearAlgebra: Tridiagonal

code_warntype(FEM1D.contour_quadrature_rule!, (OVecC64, OVecC64, Float64))

code_warntype(FEM1D.compute_transforms!, (VecC64, VecC64, ComplexF64, VecF64,
                                          VecF64, VecF64, VecF64, VecF64,
                                          TridiagC64))

code_warntype(FEM1D.invert_transforms!, (VecF64, VecF64, 
                                         OMatC64, OMatC64, 
                                         OVecC64))
