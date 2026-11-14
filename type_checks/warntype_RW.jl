import HeterogeneousSubdiffusion.RandomWalk as RW
import HeterogeneousSubdiffusion.RandomWalk: Lattice 
import HeterogeneousSubdiffusion: VecI64, VecF64, AMatI64, MatI64, MatF64
import Random: TaskLocalRNG

code_warntype(RW.Lattice, (NTuple{3,Int}, NTuple{3,Float64}))

code_warntype(RW.walk!, (TaskLocalRNG, MatI64, VecI64, VecF64, Lattice{3},
                         VecF64, VecF64))

code_warntype(RW.walk!, (TaskLocalRNG, MatI64, VecI64, VecF64, Lattice{3},
                         VecF64, VecF64, MatF64))

code_warntype(RW.walk!, (TaskLocalRNG, MatI64, MatI64, 
                         VecI64, VecF64, VecF64, 
                         Lattice{3}, VecF64, VecF64, MatF64))

code_warntype(RW.jump!, (MatI64, MatI64, Float64, VecF64, VecF64, 
                         Int64, Int64, Int64))

code_warntype(RW.realisations, (Int64, VecI64, VecF64,
                                Lattice{3}, VecF64, VecF64))

code_warntype(RW.realisations, (Int64, VecI64, VecF64,
                                VecF64, Lattice{3}, VecF64, VecF64, MatF64))

code_warntype(RW.transit_probabilities, (Vector{Function}, VecF64, Lattice{3}))

code_warntype(RW.expectation, (Matrix{VecI64},))

code_warntype(RW.expectation, (Matrix{VecI64}, Int64, Lattice{3}))

code_warntype(RW.expectation, (Matrix{VecI64}, Int64, VecF64))
