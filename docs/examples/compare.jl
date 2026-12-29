# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
using WaveEnvelopes, LinearAlgebra
κ = 2π / 50
p = Zakharov(length=2000, modes=1:79, points=601)
q = Dysthe(length=2000, waves=40, modes=79, points=601)
group_amplitude(x) = (0.06 / κ) * (1 + 0.2cos(κ * x / 10))
a = coefficients(p, x -> group_amplitude(x) * cis(κ * x))
b = coefficients(q, p, a)
@assert envelope(q, b) ≈ group_amplitude.(surface_nodes(q))
@assert surface_elevation(q, b) ≈ surface_elevation(p, a)

t = 70 * 2π / sqrt(p.gravity * κ)
evolve!(a, p, t; rtol=1e-9)
evolve!(b, q, t; rtol=1e-9)
η = surface_elevation(p, a)
gap = norm(surface_elevation(q, b) - η) / norm(η)
println(round(100gap; digits=3), " per cent apart")
