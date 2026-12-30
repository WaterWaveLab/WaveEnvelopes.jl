# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
using WaveEnvelopes, Random
using LinearAlgebra: norm

# Act 1. Count the four waves before letting them interact.
tut5_box = (points=31, length=2π, α=1/2, β=0)
tut5_band(k) = abs(k) in (2, 3)
tut5_n(k) = tut5_band(k) ? 0.01 : 0.0
tut5_free = MajdaMcLaughlinTabak(; tut5_box..., λ=1)
function tut5_return(p)
    draw(g) = random_sea(p, tut5_n; rng=Xoshiro(2), gaussian=g)
    a = draw(false)
    q = conserved_quantities(p, a)
    @assert abs2.(a) ≈ tut5_n.(p.k)
    @assert q.action ≈ 4 * 0.01
    @assert abs(q.momentum) < 1e-14
    gaussian = sum(abs2, draw(true))
    @assert 0 < gaussian && !isapprox(gaussian, q.action)
    b = copy(a)
    for leg in 1:2
        evolve!(b, p, 2; rtol=1e-10)
        r = conserved_quantities(p, b)
        @assert abs(r.action - q.action) < 1e-10
        @assert abs(r.momentum) < 1e-10
        @assert abs(r.energy - q.energy) < 1e-10
        if leg == 1
            @assert norm(b - a) > norm(a)
        end
        reverse_flow!(b, p)
    end
    err = norm(b - a) / norm(a)
    @assert err < 1e-8
    println("Fixed and Gaussian actions ",
            (q.action, round(gaussian; digits=5)))
    println("Relative return error ", round(err; sigdigits=3))
end
tut5_return(tut5_free)
##
# Act 2. Start from rest. Noise supplies action even at zero amplitude.
tut5_sea(λ, σ) = MajdaMcLaughlinTabak(; tut5_box..., λ,
    growth=k -> tut5_band(k) ? 0.025 : 0,
    damping=k -> 0.25 + (k/13)^4,
    noise=k -> tut5_band(k) ? σ : 0)
tut5_p = tut5_sea(1, 0.06)
tut5_input = budget(tut5_p, coefficients(tut5_p, 0)).noise
@assert tut5_input.action ≈ 4 * 0.06^2 ≈ sum(abs2, tut5_p.noise)
@assert tut5_input.energy ≈ 2 * (sqrt(2) + sqrt(3)) * 0.06^2

function tut5_path(p, seed, h, times)
    a = coefficients(p, 0)
    # The noisy default is LawsonDP54 with two random increments per step.
    run = evolve!(a, p, last(times); step=h, rng=Xoshiro(seed), saveat=times)
    @assert run.accepted == last(times)/h && run.sample_times ≈ times
    run.samples
end
function tut5_rates(p, a)
    b = budget(p, a)
    loss(j) = 2 * p.damping[j] * abs2(a[j])
    outer = sum(loss(j) for j in eachindex(a) if !tut5_band(p.k[j]))
    (; input=b.noise.action + b.growth.action, total=b.damping.action,
       outer, action=sum(abs2, a))
end
tut5_clock = 0:1/4:180
tut5_fill = tut5_path(tut5_p, 2, 1/4, tut5_clock)
tut5_sink = abs.(tut5_p.k) .>= 13
@assert all(iszero, tut5_p.noise[tut5_sink])
@assert sum(abs2, last(tut5_fill)[tut5_sink]) > 0
tut5_flux = [sum(transfer(tut5_p, a)[tut5_sink])
             for a in tut5_fill[tut5_clock .>= 20]]
@assert sum(tut5_flux) > 0
println("Inputs at rest ", map(x -> round(x; digits=6), tut5_input))
println("Mean action transfer to the short waves ",
        round(sum(tut5_flux) / length(tut5_flux); sigdigits=3))
##
# Act 3. Keep the same observation times at every step size.
tut5_mean(x) = sum(x) / length(x)
function tut5_trial(h, seed)
    t = 0:4:180
    a = tut5_path(tut5_p, seed, h, t)
    r = tut5_rates.(Ref(tut5_p), a)
    function avg(key, lo, hi)
        i = searchsortedfirst(t, lo)
        j = searchsortedfirst(t, hi)
        y = getproperty.(r[i:j], key)
        (sum(y) - (first(y) + last(y))/2) / (j-i)
    end
    action(u) = r[searchsortedfirst(t, u)].action
    function residual(lo, hi)
        slope = (action(hi) - action(lo)) / (hi - lo)
        slope - avg(:input, lo, hi) + avg(:total, lo, hi)
    end
    (input=avg(:input, 20, 180), total=avg(:total, 20, 180),
     early=avg(:outer, 0, 4), first=avg(:outer, 20, 100),
     second=avg(:outer, 100, 180), e1=residual(20, 100), e2=residual(100, 180))
end
function tut5_study(h)
    paths = [tut5_trial(h, seed) for seed in 1:64]
    avg(key) = tut5_mean(getproperty.(paths, key))
    losses = [(r.first + r.second)/2 for r in paths]
    outer = tut5_mean(losses)
    m = length(paths)
    se = norm(losses .- outer) / sqrt(m * (m-1))
    (; input=avg(:input), total=avg(:total), e1=avg(:e1), e2=avg(:e2),
       first=avg(:first), second=avg(:second), early=avg(:early), outer, se)
end
tut5_coarse, tut5_half = tut5_study.((4, 2))
tut5_gap(r) = abs(r.input - r.total) / r.input
@assert tut5_gap(tut5_coarse) < 0.05
@assert tut5_coarse.outer < 0.75 * tut5_half.outer
@assert tut5_half.early < 0.25 * tut5_half.outer
println("Imbalance at step four ", round(tut5_gap(tut5_coarse); digits=4))
println("Outer loss at steps four and two ",
        round.((tut5_coarse.outer, tut5_half.outer); sigdigits=3))
println("Early loss at step two ", round(tut5_half.early; sigdigits=3))
##
# Act 4. Halve again and compare two disjoint late windows.
tut5_one, tut5_mid, tut5_fine = tut5_study.((1, 1/2, 1/4))
for r in (tut5_mid, tut5_fine)
    errors = (r.e1, r.e2) ./ r.input
    @assert tut5_gap(r) < 0.05 && maximum(abs, errors) < 0.05
    @assert abs(r.first - r.second) < 0.2 * r.outer
    @assert r.se < 0.08 * r.outer
    println("Late outer losses ", round.((r.first, r.second); sigdigits=3))
    println("Residuals over input ", round.(errors; digits=4))
end
@assert abs(tut5_mid.outer / tut5_fine.outer - 1) < 0.15
@assert tut5_coarse.outer < 0.7 * tut5_fine.outer
@assert tut5_fine.outer - tut5_coarse.outer > 3(tut5_fine.se + tut5_coarse.se)
println("Fine loss and standard error ",
        round.((tut5_fine.outer, tut5_fine.se); sigdigits=3))

# Each independent linear mode starts at rest with the same variance law.
function tut5_linear(ν, σ, t)
    p = MajdaMcLaughlinTabak(points=8191, β=0, λ=0, damping=ν, noise=σ)
    a = last(tut5_path(p, 7, 1/4, 0:1/4:t))
    exact = -σ^2 * expm1(-2ν*t) / (2ν)
    measured = sum(abs2, a) / length(a)
    @assert abs(measured - exact) < 4 * exact / sqrt(length(a))
    println("Exact and measured power ", round.((exact, measured); digits=5))
end
tut5_linear(0.4, 0.4, 2)
##
# Act 5. Increase the noise equally for both signs and use the same draws.
tut5_times = 0:1/16:60
tut5_late = findall(>=(20), tut5_times)
tut5_x = range(0, 2π; length=4 * tut5_box.points + 1)
function tut5_sign(λ)
    p = tut5_sea(λ, 0.2)
    a = tut5_path(p, 2, 1/16, tut5_times)
    # Evaluate the same Fourier sum on a finer grid to locate narrow peaks.
    u = abs.(cis.(tut5_x .* p.k') * stack(a))
    @assert u[1:4:end-1, end] ≈ abs.(envelope(p, last(a)))
    function shape(j)
        v = u[1:end-1, j]
        power = tut5_mean(abs2.(v))
        (; peak=maximum(v), ratio=maximum(v)/sqrt(power),
           fourth=tut5_mean(v.^4)/power^2)
    end
    stats = shape.(tut5_late)
    (; a, u, stats, fourth=tut5_mean(getproperty.(stats, :fourth)))
end
tut5_plus, tut5_minus = tut5_sign.((1, -1))
tut5_event = argmax(getproperty.(tut5_minus.stats, :peak))
tut5_j = tut5_late[tut5_event]
tut5_f = tut5_minus.stats[tut5_event]
tut5_d = tut5_plus.stats[tut5_event]
@assert tut5_minus.fourth > tut5_plus.fourth
@assert tut5_f.ratio > tut5_d.ratio
println("Time of the largest late focusing peak ", tut5_times[tut5_j])
println("Peak over rms, focusing first ",
        round.((tut5_f.ratio, tut5_d.ratio); digits=2))
println("Mean fourth moments, focusing first ",
        round.((tut5_minus.fourth, tut5_plus.fourth); digits=2))
