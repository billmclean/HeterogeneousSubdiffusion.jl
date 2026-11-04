import HeterogeneousSubdiffusion.MittagLeffler: MLQuad
using Ferrite

const L = (float(π), float(π))
lower_left = Ferrite.Vec(0.0, 0.0)
upper_right = Ferrite.Vec(L[1], L[2])
const α = 0.5
const κₚ = 1.0
const κⱼ = 1.0
const λ = 2.0 * κⱼ / κₚ
Eα = MLQuad(α, 1.0, 10, :hyperbola)
Eαα = MLQuad(α, α, 10, :hyperbola)
p(x, t) = 1 + Eα(-λ * t^α) * cos(x[1]) * cos(x[2])
p₀(x) = 1 + cos(x[1]) * cos(x[2])

j₁(x, t) = t^(α-1) * Eαα(-λ * t^α) * sin(x[1]) * cos(x[2])
j₂(x, t) = t^(α-1) * Eαα(-λ * t^α) * cos(x[1]) * sin(x[2])
