import HeterogeneousSubdiffusion.FEM1D as FEM1D
import HeterogeneousSubdiffusion: VecI64, OVecC64, VecC64, VecF64, TridiagC64, 
                                  OVecF64, OMatC64,
                                  MatF64, MatC64
import LinearAlgebra: Tridiagonal

code_warntype(FEM1D.contour_quadrature_rule!, (OVecC64, OVecC64, Float64))

code_warntype(FEM1D.compute_transforms!, (VecC64, VecC64, ComplexF64, VecF64,
                                          VecF64, VecF64, VecF64, VecF64,
                                          TridiagC64))

code_warntype(FEM1D.invert_transforms!, (VecF64, VecF64, 
                                         OMatC64, OMatC64, 
                                         OVecC64))
code_warntype(FEM1D.compute_solution, (VecF64, OVecF64, VecF64, VecF64,
                                       VecF64, VecF64, Int64))

code_warntype(FEM1D.wobbly_grid, (Int64, Float64, Float64))

code_warntype(FEM1D.pcwise_constant_to_pcwise_linear_interp!,
              (OVecF64, VecF64, OVecF64))

code_warntype(FEM1D.pcwise_constant_to_pcwise_linear_interp!,
              (VecF64, OVecF64))

code_warntype(FEM1D.step_points, (MatF64, OVecF64, VecI64))
