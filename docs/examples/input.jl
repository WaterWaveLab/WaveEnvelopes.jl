# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
using WaveEnvelopes, Random
p = MajdaMcLaughlinTabak(points=63, growth=k -> 2 <= abs(k) <= 5 ? 0.04 : 0,
                        damping=k -> (k/20)^8, noise=k -> abs(k)==3 ? 0.01 : 0)
a = coefficients(p, 0)
@assert budget(p,a).noise.action ≈ 0.0002
evolve!(a, p, 1.0; step=0.01, rng=Xoshiro(1))
for (name, value) in pairs(budget(p,a))
    println(name, " ", value)
end
