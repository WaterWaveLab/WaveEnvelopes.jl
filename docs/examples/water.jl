# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
using WaveEnvelopes, Printf
κ = 2π/100
ω = sqrt(9.80665κ)
ε = 1/(24sqrt(2))
a0, cg = ε/κ, ω/(2κ)
L, T0 = 1/(sqrt(2)*ε*κ), 2/(ω*ε^2)
p = CubicSchroedinger(points=127)
a = coefficients(p, x -> 1 + 0.01cos(x))
times = 0:0.05:8
run = evolve!(copy(a), p, 8.0; rtol=1e-9, saveat=times)
j = argmax([maximum(abs, envelope(p, b)) for b in run.samples])
Tf, af = times[j]*T0, run.samples[j]
Z = range(-π*L, π*L; length=4801)[1:end-1]
function elevation(c, T)
    X = cg*T .+ Z
    x = mod.((X .- cg*T) ./ L, 2π)
    ψ = exp.(im .* (x * p.k')) * c
    X, abs.(ψ), a0 .* real.(conj.(ψ) .* exp.(im .* (κ .* X .- ω*T)))
end
_, _, η0 = elevation(a, 0.0)
Xf, modf, ηf = elevation(af, Tf)
ic = argmax(ηf)
rms = sqrt(sum(abs2.(p.k .* af))/sum(abs2, af))/(κ*L)
@printf("a = %.4f m   c_g = %.3f m/s   period = %.0f m   e-fold = %.1f s\n",
        a0, cg, 2π*L, T0/sideband_growth(p, 0, 1, 1))
@printf("Height before focus = %.2f m   at focus = %.2f m   T = %.2f h\n",
        maximum(η0) - minimum(η0), maximum(ηf) - minimum(ηf), Tf/3600)
@printf("Highest crest = %.2f m at Z = %.0f m (X = %.2f km, group %.2f km)\n",
        ηf[ic], Z[ic], Xf[ic]/1000, cg*Tf/1000)
@printf("Peak steepness = %.4f   rms relative offset = %.4f\n",
        ε*maximum(modf), rms)
