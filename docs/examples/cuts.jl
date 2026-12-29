# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
using WaveEnvelopes, Random
p = MajdaMcLaughlinTabak(points=255, λ=1,
                        growth=k -> 6 <= abs(k) <= 9 ? 0.2 : 0,
                        damping=k -> k == 0 ? 0 : 200/abs(k)^8 + (k/100)^8)
a = random_sea(p, k -> 0.05/(1 + abs(k)); rng=Xoshiro(1))
run = evolve!(a, p, 400.0; rtol=1e-6, saveat=200:0.5:400)
r = sum(b -> transfer(p,b), run.samples) / length(run.samples)
function outward(b)
    inside = abs.(p.k) .< b
    return (action = -sum(r[inside]), energy = -sum((p.ω .* r)[inside]))
end
@assert abs(outward(200).action) < 1e-12
@assert outward(5.5).action < 0 < outward(60).action
println(outward(5.5))
println(outward(60))
