# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
using WaveEnvelopes, Random
p = MajdaMcLaughlinTabak(points=127, length=4π)
n(k) = 2 <= abs(k) < 4 ? 0.01 : 0.0
a = random_sea(p, n; rng=Xoshiro(1), gaussian=false)
q = conserved_quantities(p,a)
println(round(q.action; digits=6))
evolve!(a,p,2; rtol=1e-9)
reverse_flow!(a,p)
evolve!(a,p,2; rtol=1e-9)
reverse_flow!(a,p)
b = random_sea(p, n; rng=Xoshiro(1), gaussian=false)
println("Return error below one part per million? ",
        maximum(abs,a-b) < 1e-6 * maximum(abs,b))
