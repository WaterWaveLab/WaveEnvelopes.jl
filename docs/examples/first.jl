# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
using WaveEnvelopes
p = CubicSchroedinger(points=127)
a = coefficients(p, x -> 1 + 0.01cos(x))
println("Growth at K = 1 and 3")
println([sideband_growth(p, 0, K, 1) for K in (1,3)])
run = evolve!(a, p, 8.0; rtol=1e-9, saveat=0:0.05:8)
peak = [maximum(abs, envelope(p,b)) for b in run.samples]
j = argmax(peak)
println("Time ", (j-1)/20, "   peak ", round(peak[j]; digits=5))
