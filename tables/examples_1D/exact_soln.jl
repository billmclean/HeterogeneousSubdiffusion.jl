import HeterogeneousSubdiffusion.MittagLeffler: MLQuad
import SpecialFunctions: erfcx
import OffsetArrays: OffsetVector
using Printf

const L = float(π)
const T = 1.0
const α = 0.5
#const α = 1.0 
const κₚ = 1.0
const κⱼ = 1.0
wobble = 0.0

if α == 1.0
    @printf("Classical diffusion\n")
    p(x, t) = 1 + exp(-t) * cos(x)
    j(x, t) = exp(-t) * sin(x)
else
    @printf("Fractional diffusion with α = %g\n", α)
    if α == 0.5
        p(x, t) = 1 + erfcx(sqrt(t)) * cos(x)
    else
        Eα = MLQuad(α, 1.0, 10, :hyperbola)
        p(x, t) = 1 + Eα(-t^α) * cos(x)
    end
    Eαα = MLQuad(α, α, 10, :hyperbola)
    j(x, t) = t^(α-1) * Eαα(-t^α) * sin(x)
end
p₀(x) = 1 + cos(x)

if wobble == 0.0
    @printf("Using uniform spatial grids\n")
else
    @printf("Using non-uniform spatial grids with wobble = %g\n", wobble)
end
