# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

using JLArrays

JLArrays.allowscalar(false)
equations(; more...) = (DyachenkoZakharov(; length=1000, modes=12:28, more...), Zakharov(; length=1000, modes=12:28, depth=25, more...),
                        Dysthe(; length=1000, waves=20, modes=11, more...), Dysthe(; length=1000, waves=20, modes=11, form=:elevation, more...))
rates = (; growth=k -> 0.10 < k < 0.13 ? 2e-3 : 0.0, damping=k -> 0.02k^2)
start(p, s=1) = 0.4 .* randn(Xoshiro(s), ComplexF64, length(p.k)) ./ WaveEnvelopes.metres.(Ref(p), p.k) ./ sqrt(length(p.k))

@testset "Gains and losses" for (p, q) in zip(equations(; rates...), equations(; rates..., noise=k -> 0.01/k))
    a = start(p)
    r = budget(p, a)
    after(t) = (b = copy(a); evolve!(b, p, t; step=abs(t)); conserved_quantities(p, b))
    h = 1e-2
    for name in keys(conserved_quantities(p, a))
        name == :momentum && continue
        slope = (8(after(h)[name] - after(-h)[name]) - after(2h)[name] + after(-2h)[name])/12h
        @test slope ≈ r[name] rtol=1e-6
        @test r[name] ≈ r.growth[name] - r.damping[name]
    end
    @test !BaseW.capabilities(p).conserves_energy && !BaseW.capabilities(p).time_reversible
    s = budget(q, a)
    @test s.noise.action ≈ sum(abs2, q.noise) && s.action ≈ r.action + s.noise.action
    haskey(s, :energy) || continue
    # The mean rate is a quarter of the two real second derivatives for each wave. The energy is a quartic polynomial.
    function trace_term(h)
        return sum(eachindex(a)) do j
            b = zero(a)
            b[j] = h*q.noise[j]
            (BaseW.energy(q, a+b) + BaseW.energy(q, a-b) + BaseW.energy(q, a+im*b) + BaseW.energy(q, a-im*b) - 4BaseW.energy(q, a))/4h^2
        end
    end
    @test s.noise.energy ≈ (4trace_term(5.0) - trace_term(10.0))/3 rtol=1e-8
end

@testset "What the waves give each other" for p in equations()
    a = start(p, 3)
    r = transfer(p, a)
    after(t) = (b = copy(a); evolve!(b, p, t; rtol=1e-13); abs2.(b))
    slope(h) = (after(h) .- after(-h)) ./ 2h
    h = 0.4
    @test r ≈ (4slope(h/2) .- slope(h)) ./ 3 rtol=1e-5
    @test abs(sum(r)) < 1e-12norm(r)
    BaseW.capabilities(p).conserves_momentum && @test abs(sum(p.k .* r)) < 1e-12norm(r)
end

@testset "Noise" begin
    p = Zakharov(length=1000, modes=18:22, noise=0.1, gravity=9.81)
    action = [sum(abs2, evolve!(zeros(ComplexF64, 5), p, 1.0; step=0.25, rng=Xoshiro(s), saveat=[1.0]).samples[1]) for s in 1:400]
    @test abs(sum(action)/400 - 5*0.1^2) < 5*0.1^2*sqrt(5)/sqrt(400)
    @test_throws ArgumentError evolve!(zeros(ComplexF64, 5), p, 1.0)
    @test_throws ArgumentError reverse_flow!(zeros(ComplexF64, 5), p)
end

@testset "The limits of gentle waves" begin
    p, Regime = Zakharov(length=1000, modes=12:28), BaseW.RegimeValidityError
    κ = p.k[9]
    wave(p, ε) = coefficients(p, x -> ε/κ*cis(κ*x))
    @test steepness(p, wave(p, 0.2)) ≈ 0.2
    @test_logs evolve!(wave(p, 0.34), p, 0.1)
    @test_throws Regime evolve!(wave(p, 0.36), p, 0.1)
    @test_throws "full equations of water" evolve!(wave(p, 0.36), p, 0.1)
    @test_logs (:warn, r"steepness is 0\.36") evolve!(wave(p, 0.36), Zakharov(length=1000, modes=12:28, regime_check=:warn), 0.1)
    @test_logs evolve!(wave(p, 0.36), Zakharov(length=1000, modes=12:28, regime_check=:off), 0.1)
    # A group that focuses passes the limit on its way.
    group(p) = coefficients(p, x -> 0.27/κ*cis(κ*x)*(1 + 0.25cos(2π*3x/1000)))
    @test_logs (:warn, r"reached 0\.\d+ at t") match_mode=:any evolve!(group(p), p, 150)
    # Long waves of some height have large bound waves.
    q = Dysthe(length=1000, waves=20, modes=9, depth=4.5, regime_check=:off)
    a = coefficients(q, 0.4)
    @test WaveEnvelopes.bound_share(q, a) ≈ κ*0.4*(3 - tanh(κ*4.5)^2)/4tanh(κ*4.5)^3 rtol=1e-6
    strict = Zakharov(length=1000, modes=12:28, depth=5)
    @test_throws "too shallow for waves of this height" evolve!(coefficients(strict, x -> 0.6cis(κ*x)), strict, 0.1)
    @test_logs evolve!(coefficients(strict, x -> 0.1cis(κ*x)), strict, 0.1)
    # The ratio stays of order one as d goes to zero when the wave height scales as d³.
    for d in (1f-4, 1e-8)
        T = typeof(d)
        shallow = Zakharov(length=2T(π), modes=1, gravity=T(10), depth=d)
        for scale in (T(0.1), T(0.35))
            height = scale*d^3
            b = Complex{T}[height*sqrt(shallow.gravity/2only(shallow.ω))]
            share = height*(3 - tanh(d)^2)/4tanh(d)^3
            @test WaveEnvelopes.bound_share(shallow, b) ≈ share rtol=32eps(T)
            @test isfinite(frequency(shallow, one(T), height))
            if share > 0.175
                saved = copy(b)
                @test_throws Regime evolve!(b, shallow, one(T))
                @test b == saved
            else
                @test_logs evolve!(b, shallow, one(T))
                @test all(isfinite, b)
            end
        end
    end
    # The observer of a caller is served as well.
    seen = Float64[]
    evolve!(wave(p, 0.1), p, 1.0; step=0.25, observe=(b, t) -> push!(seen, t))
    @test seen == [0, 0.25, 0.5, 0.75, 1]
end

@testset "Other arrays" for p in equations()
    a = start(p)
    b = JLArray(a)
    @test envelope(p, b) == envelope(p, a) && surface_elevation(p, b) == surface_elevation(p, a)
    @test budget(p, b) == budget(p, a) && steepness(p, b) == steepness(p, a)
    evolve!(a, p, 5; step=0.5)
    run = evolve!(b, p, 5; step=0.5, saveat=[2.5])
    @test only(run.samples) isa JLArray
    @test norm(Array(b) - a) <= 64eps()*norm(a)
    @test Array(reverse_flow!(b, p)) ≈ conj.(a)
end
