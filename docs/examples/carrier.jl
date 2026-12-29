# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
using WaveEnvelopes
sea = MajdaMcLaughlinTabak(; α=1//2, β=1, λ=1, points=1023)
a = coefficients(sea, x -> 0.1cis(20x) * (1 + 0.1cos(x)))
run = evolve!(a, sea, 50.0; rtol=1e-8)
ψ = envelope(sea, a)
@assert length(ψ) == length(surface_nodes(sea)) == 1023
for (name, value) in pairs(conserved_quantities(sea, a))
    println(name, " ", value)
end
