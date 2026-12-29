# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
using WaveEnvelopes, Random
γ(k) = k == 0 ? 1000.0 : 196.61/abs(k)^8 + 5.39e-48*(1024k/255)^16
p = MajdaMcLaughlinTabak(points=511, β=0, λ=1, damping=γ,
    growth=k -> 6 <= abs(k) <= 9 ? 0.2 : 0)
a = random_sea(p, 0.0025/511; rng=Xoshiro(1))
run = evolve!(a, p, 400; rtol=1e-6, saveat=200.25:0.25:400)
spectrum = sum(b -> abs2.(b), run.samples)/length(run.samples)
J = length(p.k) ÷ 2
pair = (spectrum[2:J+1] .+ spectrum[end:-1:J+2]) ./ 2
function slope(lo, hi)
    x, y = log.(lo:hi), log.(pair[lo:hi])
    dx = x .- sum(x)/length(x)
    sum(dx .* (y .- sum(y)/length(y))) / sum(abs2, dx)
end
r = sum(b -> transfer(p, b), run.samples)/length(run.samples)
out(b) = -sum(r[abs.(p.k) .< b])
s1, s2 = slope(15, 90), slope(30, 100)
println("Slopes on 15:90 and 30:100 ", round.((s1, s2); digits=3))
println("Outward at two cuts ", round.(out.([5.5, 50.5]); digits=4))
