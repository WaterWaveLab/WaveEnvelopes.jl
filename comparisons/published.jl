# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
#
# Reproduce the two seas of Zakharov, Guyenne, Pushkarev and Dias (2001, Physica D 152–153, 573–619, Section 12 and Table 2):
#
#     i ψ_t = |∂ₓ|^½ ψ + λ|ψ|²ψ + i(F + D)ψ,   F = 0.2 for 6 ⩽ |k| ⩽ 9,   D = −196.61 |k|⁻⁸ − ν |k|¹⁶,
#
# from noise to t = 10000 on 2047 modes, with averages over the second half. The equations are 2.3 to 2.5 and 12.1 to 12.5 of
# the paper. Its text gives the forced band as [6, 9] without saying whether the negative wavenumbers belong to it. They do
# here. Give the sign λ, and if wanted a seed, the relative tolerance and the final time. A run
# takes about twenty minutes.
using WaveEnvelopes, Random, Printf

λ, seed = parse(Int, ARGS[1]), parse(Int, get(ARGS, 2, "1"))
rtol, T = parse(Float64, get(ARGS, 3, "1e-5")), parse(Float64, get(ARGS, 4, "10000"))
ν = λ > 0 ? 5.39e-48 : 2.1e-47
low(k) = iszero(k) ? 0.0 : 196.61 / abs(k)^8
high(k) = ν * abs(k)^16
# The paper leaves the mean open, where its damping is singular. A strong damping removes the mean here.
p = MajdaMcLaughlinTabak(; α=1//2, β=0, λ, points=2047, growth=k -> 6 <= abs(k) <= 9 ? 0.2 : 0,
                         damping=k -> iszero(k) ? 1e3 : low(k) + high(k))
a = random_sea(p, 0.0025/2047; rng=Xoshiro(seed))

names = ("action", "energy", "low Q", "high Q", "low P", "high P", "quartic")
published = λ > 0 ? (3, 19, 0.1957, 0.0090, 0.276, 0.258) : (1, 9, 0.0098, 0.0478, 0.014, 1.430)
sums, spectrum, last = zeros(7), zero(p.k), Ref(T/2)
# For the split at the forcing wavenumber on p. 608 we use the midpoint of the band and count both signs of k.
lows, highs = 2low.(p.k) .* (abs.(p.k) .< 7.5), 2high.(p.k) .* (abs.(p.k) .> 7.5)
function average(b, t)
    t > T/2 || return nothing
    n = abs2.(b)
    q = conserved_quantities(p, b)
    E = sum(p.ω .* n)
    sums .+= (t - last[]) .* (q.action, E, sum(lows .* n), sum(highs .* n), sum(lows .* p.ω .* n), sum(highs .* p.ω .* n), abs(q.energy - E))
    spectrum .+= (t - last[]) .* n
    last[] = t
    return nothing
end
seconds = @elapsed run = evolve!(a, p, T; rtol, observe=average)
sums ./= T/2
@printf("λ = %+d, seed %d, rtol %.0e, %d steps, %.0f s\n", λ, seed, rtol, run.accepted, seconds)
for (name, ours, theirs) in zip(names, sums, published)
    @printf("%-8s %9.5f   published %7.4f\n", name, ours, theirs)
end
band = findall(k -> 40 <= k <= 400, p.k)
x, y = log.(p.k[band]), log.((spectrum[band] .+ spectrum[length(p.k) + 2 .- band]) ./ T)
x .-= sum(x)/length(x)
@printf("mean |quartic part| / mean quadratic part %.3f, slope of the spectrum for k from 40 to 400 %.3f\n", sums[7]/sums[2], sum(x .* y)/sum(abs2, x))
