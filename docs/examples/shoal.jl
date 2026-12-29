# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
using WaveEnvelopes
κ = 2π * 20 / 1000
A(x) = 0.8cis(κ * x) * (1 + 0.1cos(2π * x / 1000))
for d in (Inf, 16, 9)
    p = Zakharov(length=1000, modes=10:30, depth=d)
    b = coefficients(p, A)
    evolve!(b, p, 1200)
    high = round(maximum(abs, envelope(p, b)); digits=2)
    equal = interaction(κ, κ, κ; depth=d)
    near = interaction(κ, κ, 0.95κ; depth=d)
    strengths = round.((equal, near) ./ κ^3; digits=2)
    println("κd = ", round(κ * d; digits=2),
            ", strengths ", strengths, ", peak ", high, " m")
end
