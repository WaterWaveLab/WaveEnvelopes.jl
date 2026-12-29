# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
using WaveEnvelopes
κ, width = 2π / 50, 200
period = 2π / sqrt(9.80665 * κ)
bell(x) = exp(-(rem(x, 2000, RoundNearest) / width)^2 / 2)
for (name, order) in (("Schrödinger", 3), ("Dysthe", 4))
    p = Dysthe(; length=2000, waves=40, modes=79,
               order, points=800)
    b = coefficients(p, x -> 0.1 / κ * bell(x))
    evolve!(b, p, 100period; rtol=1e-9)
    a, i = findmax(abs, envelope(p, b))
    x = rem(surface_nodes(p)[i] - 2500, 2000, RoundNearest)
    println(name, " amplitude ", round(a; digits=2),
            " m at ", round(Int, x), " m ahead")
end
