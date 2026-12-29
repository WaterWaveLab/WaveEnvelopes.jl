# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
using WaveEnvelopes, Random
band(k) = 2 <= abs(k) <= 3
p = MajdaMcLaughlinTabak(points=31, β=0,
    growth=k -> band(k) ? 0.025 : 0,
    damping=k -> 0.15 + (k/10)^4,
    noise=k -> band(k) ? 0.11 : 0)
a = coefficients(p,0)
println(map(x -> round(x; digits=5), budget(p,a).noise))
run = evolve!(a,p,100; step=1/32, rng=Xoshiro(1), saveat=20:0.25:100)
r = [budget(p,b).action for b in run.samples]
println("Mean net rate ", round(sum(r)/length(r); digits=5))
