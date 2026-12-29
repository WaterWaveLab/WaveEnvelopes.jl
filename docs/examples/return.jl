# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
using WaveEnvelopes
q = DyachenkoZakharov(length=1000, modes=5:30)
κ = 2π * 10 / 1000
b = coefficients(q, x -> 3cis(κ * x))
η = surface_elevation(q, b)
ψ = surface_potential(q, b)
low, high = round.(extrema(η); digits=2)
println("The crest stands at $high m and the trough at $low m.")
c = coefficients(q, η, ψ)
free = maximum(abs, envelope(q, c))
println("The free wave has the amplitude $(round(free; digits=6)) m.")
