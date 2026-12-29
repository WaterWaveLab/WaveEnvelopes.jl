# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

using GenericFFT

# An independent route to the strength of four waves: insert the free waves into the cubic and quartic energy of the water and remove
# the cubic terms by second order perturbation theory, one intermediate wave at a time. A leg (k, s) is the amplitude of the wave k for
# s = 1 and its conjugate for s = −1.
module Elimination
    G(κ, d) = iszero(κ) ? zero(κ) : abs(κ)*tanh(abs(κ)*d)
    ω(k, d) = sqrt(G(k, d))                          # gravity is one
    κ((k, s)) = s*k
    η((k, s), d) = sqrt(ω(k, d)/2)
    Ψ((k, s), d) = -im*s*sqrt(1/2ω(k, d))
    function cubic(a, b, c, d)
        term(e, p, q) = η(e, d)*Ψ(p, d)*Ψ(q, d)*(-κ(p)*κ(q) - G(κ(p), d)*G(κ(q), d))
        return term(a, b, c) + term(b, a, c) + term(c, a, b)
    end
    function quartic(legs, d)
        total = zero(complex(d))
        for i in 1:4, j in 1:4
            i == j && continue
            m, n = filter(l -> l != i && l != j, 1:4)
            for (m, n) in ((m, n), (n, m))
                a, b, c, e = legs[i], legs[m], legs[n], legs[j]
                symbol = -(κ(a)^2*G(κ(e), d) + G(κ(a), d)*κ(e)^2)/2 + G(κ(a), d)*G(κ(c) + κ(e), d)*G(κ(e), d)
                total += symbol*Ψ(a, d)*Ψ(e, d)*η(b, d)*η(c, d)
            end
        end
        return total/2
    end
    function through(A, B, d)
        q = -κ(A[1]) - κ(A[2])
        w = ω(q, d)
        iszero(w) && return zero(complex(d))
        Ω = sum(((k, s),) -> s*ω(k, d), B)
        return cubic(A..., (q, 1), d)*cubic(B..., (q, -1), d)/(Ω - w) - cubic(A..., (-q, -1), d)*cubic(B..., (-q, 1), d)/(Ω + w)
    end
    function strength(k, k₁, k₂, k₃, d)
        a, b, c, e = (k, -1), (k₁, -1), (k₂, 1), (k₃, 1)
        exchanges = sum((((a, b), (c, e)), ((a, c), (b, e)), ((a, e), (b, c)))) do (A, B)
            (through(A, B, d) + through(B, A, d))/2
        end
        return real(quartic((a, b, c, e), d) + exchanges)/2
    end
end

@testset "The strength of the water" begin
    for d in (big"0.3", big"1.0", big"4.0", BigFloat(Inf)), (a, b, c) in ((1, 2, 3//2), (1, 1, 3//4), (5, 1//10, 3), (1, -1//2, 1//4),
                                                               (2, -3, -1//3), (1, 3, 1), (1, 1, 1), (1, -2, 1), (20, 1//5, 19))
        k, k₁, k₂ = BigFloat.((a, b, c))
        expected = Elimination.strength(k, k₁, k₂, k + k₁ - k₂, d)
        scale = maximum(abs, (k, k₁, k₂))^3
        @test abs(interaction(k, k₁, k₂; depth=d, gravity=1) - expected) < 1e-70scale
        # A long wave that nearly runs with the pair costs up to three digits in shallow water.
        @test abs(interaction(Float64(k), Float64(k₁), Float64(k₂); depth=Float64(d), gravity=1) - expected) < 2e-13max(scale, abs(expected))
        @test abs(interaction(k, k₁, k₂; depth=d, gravity=9) - expected) < 1e-70scale         # gravity drops out
    end
    # Zakharov's closed form for waves that run one way on deep water, and the shift by an opposite wave, which has the other sign
    for (k, k₁, k₂) in ((2.0, 1.0, 1.5), (0.1, 7.0, 3.0), (4.0, 4.0, 1.0))
        k₃ = k + k₁ - k₂
        @test interaction(k, k₁, k₂) ≈ min(k, k₁, k₂, k₃)*(k*k₁*k₂*k₃)^(1/4)*(sqrt(k*k₁) + sqrt(k₂*k₃))/2
        @test interaction(k, k₁, k) ≈ k*k₁*min(k, k₁)
        @test interaction(k, -k₁, k) ≈ -k*k₁*min(k, k₁)
    end
    # Dyachenko and Zakharov (1994): four waves that resonate and do not all run one way do not interact on deep water.
    for ζ in (big"0.3", big"1.0", big"2.5")
        k, k₁, k₂, k₃ = (1+ζ)^2, ζ^2*(1+ζ)^2, -ζ^2, (1+ζ+ζ^2)^2
        @test abs(k + k₁ - k₂ - k₃) < 1e-70k₃ && abs(sqrt(k) + sqrt(k₁) - sqrt(-k₂) - sqrt(k₃)) < 1e-70k₃
        @test abs(interaction(k, k₁, k₂)) < 1e-65k₃^3
        @test abs(interaction(k, k₁, k₂; depth=1)) > 1e-3
    end
    # Exchange, reflection, dilation and rotation in the plane
    k, k₁, k₂, d = [1.0, 0.2], [0.8, -0.3], [1.1, 0.1], 1.5
    Λ = interaction(k, k₁, k₂; depth=d)
    R = [cos(0.7) -sin(0.7); sin(0.7) cos(0.7)]
    @test Λ ≈ interaction(k₁, k, k₂; depth=d) ≈ interaction(k₂, k + k₁ - k₂, k; depth=d) ≈ interaction(-k, -k₁, -k₂; depth=d)
    @test Λ ≈ interaction(R*k, R*k₁, R*k₂; depth=d) ≈ interaction(2k, 2k₁, 2k₂; depth=d/2)/8
    @test interaction([2.0, 0], [1.0, 0], [1.5, 0]; depth=d) ≈ interaction(2.0, 1.0, 1.5; depth=d)
    @test interaction(0, 1, 0.5; depth=d) == 0
    @test_throws "positive depth" interaction(1, 1, 1; depth=-1)
    @test_throws "positive gravity" interaction(1, 1, 1; gravity=0)
    @test_throws "positive gravity" interaction(1, 1, 1; gravity=Inf)
end

# Zero mean level and current: Stokes' wave. A long group with its own current and level: Hasimoto and Ono (1972), Eq. (4.7), whose
# coefficient relative to deep water is R in the book.
stokes(κ, σ) = κ^3*(9σ^4 - 10σ^2 + 9)/8σ^3

@testset "A nonzero difference drives a long wave" for T in (Float32, Float64, BigFloat)
    k, g = one(T), T(10)
    p = Zakharov(length=2T(π), modes=1, depth=k, gravity=g)
    @test interaction(p, k, k, k) ≈ stokes(k, tanh(k)) > 0
    for h in (4eps(T), 32eps(T), sqrt(eps(T)))
        z = k - h
        expected = setprecision(BigFloat, 3precision(T) + 64) do
            a, b = BigFloat(k), BigFloat(z)
            Elimination.strength(a, a, b, 2a - b, a)
        end
        @test expected < 0
        @test interaction(k, k, z; depth=k, gravity=g) ≈ expected rtol=16eps(T)
        @test interaction(p, k, k, z) ≈ expected rtol=16eps(T)
        u, v = T[k, 0], T[z, 0]
        @test interaction(u, u, v; depth=k, gravity=g) ≈ expected rtol=16eps(T)
    end
end

@testset "Four waves over a shallow bed" for d in (1f-4, 1e-8)
    T = typeof(d)
    x, y, z = T(1), T(2), T(1.25)
    expected = Elimination.strength(BigFloat.((x, y, z, x + y - z, d))...)
    @test interaction(x, y, z; depth=d) ≈ expected rtol=16eps(T)
    @test interaction(x, x, x; depth=d) ≈ stokes(x, tanh(d)) rtol=16eps(T)
end

function hasimoto_ono(q)
    σ = tanh(q)
    p = 1 - σ^2
    s = σ + p*q
    return ((9 - 10σ^2 + 9σ^4)/2σ^2 - (4σ + 2p*s + p^2*q)/(q - s^2/4σ))/(4σ*sqrt(σ))
end
@testset "A wave that runs back" begin
    ω(k, d) = WaveEnvelopes.free_frequency(k, d, 1.0)
    function partner(k, k₁, d)                            # ω(k + k₁ + m) + ω(m) = ω(k) + ω(k₁)
        low, high = 0.0, min(k, k₁)
        for _ in 1:80
            m = (low + high)/2
            ω(k + k₁ + m, d) + ω(m, d) < ω(k, d) + ω(k₁, d) ? (low = m) : (high = m)
        end
        return low
    end
    back(k, k₁, d) = (m = partner(k, k₁, d); interaction(k + k₁ + m, -m, k; depth=d, gravity=1.0))
    share(x) = back(1.0, 1.0, x)/interaction(1.0, 1.0, 1.0; depth=x, gravity=1.0)
    @test partner(4.0, 4.0, 0.23788709174924244) ≈ 1
    @test back(4.0, 4.0, 0.23788709174924244) ≈ -20.89915719298178
    @test partner(1.0, 1.0, Inf) ≈ 1/4
    @test abs(back(1.0, 1.0, Inf)) < 1e-12 && abs(back(1.0, 2.0, Inf)) < 1e-12
    @test -0.176 < minimum(share, 0.3:0.01:2) < -0.174
    @test maximum(abs ∘ share, 2:0.02:12) < 0.03
end

@testset "Narrow bands at depth $d" for d in (0.8, 1.363, 2.0, 5.0, Inf)
    κ, L = 1.0, 2π*10^4
    σ = tanh(κ*d)
    @test interaction(κ, κ, κ; depth=d) ≈ stokes(κ, σ)
    n = 10^4
    p = Dysthe(length=L, waves=n, modes=2001, depth=d, regime_check=:off)
    κ = p.k[1001]
    @test interaction(p, κ, κ, κ) ≈ stokes(κ, σ)
    K = 1e-3κ
    @test interaction(p, κ+K, κ-K, κ) ≈ (isinf(d) ? 1 : hasimoto_ono(κ*d)*sqrt(σ))*κ^3 rtol=5e-3
    # The error of the narrow form falls with the square of the band.
    error(h) = maximum(((1, 0, 2), (1, -1, 0), (2, -1, -2), (3, -2, 1))) do (a, b, c)
        x = κ .+ h .* (a, b, c)
        abs(interaction(p, x...) - interaction(x...; depth=d))
    end
    @test 3.6 < error(2e-2κ)/error(1e-2κ) < 4.4
    if isinf(d)
        q = Dysthe(length=L, waves=n, modes=2n-1, order=3)
        @test interaction(q, κ+3K, κ-K, κ) == interaction(q, κ, κ, κ) ≈ κ^3
    end
end

equations(T) = (DyachenkoZakharov(length=T(100), modes=12), DyachenkoZakharov(length=T(100), modes=3:19, form=:compact),
                Zakharov(length=T(100), modes=2:15), Zakharov(length=T(100), modes=2:15, depth=8), DyachenkoZakharov(length=T(100), modes=5:5),
                Zakharov(length=T(100), modes=4:4, depth=9),
                Dysthe(length=T(1000), waves=20, modes=13), Dysthe(length=T(1000), waves=20, modes=13, form=:elevation),
                Dysthe(length=T(1000), waves=20, modes=13, depth=12), Dysthe(length=T(1000), waves=20, modes=13, depth=12, order=3))
@testset "Fast sums, $T" for T in (Float32, Float64, BigFloat)
    for p in equations(T)
        K = length(p.k)
        a = Complex{T}.(randn(Xoshiro(1), ComplexF64, K))
        expected = zero(a)
        for j in 1:K, l in 1:K, m in 1:K
            n = j + l - m
            1 <= n <= K && (expected[j] -= im*interaction(p, p.k[j], p.k[l], p.k[m])*conj(a[l])*a[m]*a[n])
        end
        N = similar(a)
        WaveEnvelopes.problem(p).nonlinear!(N, a, 0)
        @test norm(N - expected) < 60eps(T)*norm(expected)
        p.strength isa WaveEnvelopes.Narrow && p.strength.elevation && continue
        # The rate of each amplitude is −i times the derivative of the energy.
        q = conserved_quantities(p, a)
        @test q.energy ≈ sum(p.ω .* abs2.(a)) + real(im*dot(a, expected))/2
        @test BaseW.energy(p, a) == q.energy && BaseW.momentum(p, a) == q.momentum ≈ sum(p.k .* abs2.(a))
        T == Float64 || continue
        b = randn(Xoshiro(2), ComplexF64, K)
        h = 1e-3
        E(t) = BaseW.energy(p, a + t*b)
        slope = (8(E(h) - E(-h)) - (E(2h) - E(-2h)))/12h
        @test slope ≈ 2real(dot(b, p.ω .* a + im*expected)) rtol=1e-9
    end
end

@testset "Definitions and their messages" begin
    for (make, key, value, text) in ((Zakharov, :length, 0, "positive period length"), (Zakharov, :length, NaN, "positive period length"),
            (Zakharov, :modes, 0, "positive integer or a range"), (Zakharov, :modes, 1:2:9, "positive integer or a range"),
            (Zakharov, :modes, 0:4, "positive integer or a range"), (Zakharov, :depth, -2, "positive depth"), (Zakharov, :gravity, -1, "positive gravity"),
            (Zakharov, :points, 10, "at least 55 points"), (Zakharov, :damping, -1, "nonnegative damping"), (Zakharov, :noise, ones(3), "give 9 in grid order"),
            (Zakharov, :regime_check, :maybe, ":strict, :warn or :off"), (DyachenkoZakharov, :form, :tiny, ":supercompact or :compact"),
            (Dysthe, :waves, 0, "carrier waves"), (Dysthe, :modes, 8, "odd number of modes"), (Dysthe, :modes, 41, "from 3 to 39"),
            (Dysthe, :order, 5, "order = 3 or 4"), (Dysthe, :form, :other, ":hamiltonian or :elevation"), (Dysthe, :dispersion, 1, "integer from 2 to 20"),
            (Dysthe, :depth, 0, "positive depth"))
        given = make == Dysthe ? (length=1000, waves=20, modes=9) : (length=1000, modes=9)
        @test_throws text make(; merge(given, NamedTuple{(key,)}((value,)))...)
    end
    @test_throws "holds on deep water" Dysthe(length=1000, waves=20, modes=9, depth=30, form=:elevation)
    @test_throws BaseW.RegimeValidityError Dysthe(length=1000, waves=20, modes=9, depth=3)
    @test_logs (:warn, r"very gentle waves") Dysthe(length=1000, waves=20, modes=9, depth=6)
    @test_logs (:warn, r"no longer small") Dysthe(length=1000, waves=20, modes=9, depth=3, regime_check=:warn)
    @test_logs Dysthe(length=1000, waves=20, modes=9, depth=3, regime_check=:off)
    wide = Dysthe(length=1000, waves=20, modes=9, depth=12)
    @test_throws "too wide" interaction(wide, 9wide.k[5], wide.k[5], wide.k[5])
    opts = (; length=2000, waves=40, modes=79, regime_check=:off)
    @test_throws "too wide" Dysthe(; opts..., depth=6)
    @test_throws "nonpositive frequency" Dysthe(; opts..., depth=16, dispersion=4)
    @test all(>(0), Dysthe(; opts..., depth=16).ω)
    @test all(>(0), Dysthe(; opts..., depth=6, order=3, dispersion=:exact).ω)
    @test all(>(0), Dysthe(; opts..., depth=6, modes=21).ω)
    p = Zakharov(length=1000, modes=9, depth=30)
    @test p == Zakharov(length=1000, modes=1:9, depth=30) && hash(p) == hash(Zakharov(length=1000, modes=1:9, depth=30))
    @test p != Zakharov(length=1000, modes=9, depth=31) && p != Zakharov(length=1000, modes=9)
    @test sprint(show, p) == "Zakharov equation for the waves 1 to 9 in 1000.0 m on a depth of 30.0 m"
    @test BaseW.domain(p).sizes == (length(surface_nodes(p)),) && BaseW.domain(p).depth == 30
    @test BaseW.surface_representation(p) isa BaseW.EnvelopeSurface
    capable = BaseW.capabilities(p)
    @test capable.conserves_energy && capable.time_reversible && capable.arbitrary_precision
    classical = BaseW.capabilities(Dysthe(length=1000, waves=20, modes=9, form=:elevation))
    @test !classical.conserves_energy && !classical.conserves_momentum && classical.time_reversible
    # The dispersion is a polynomial about the carrier when it is asked for.
    for d in (Inf, 12.0), n in 2:6
        q, r = Dysthe(length=1000, waves=50, modes=5, depth=d, dispersion=n), Dysthe(length=1000, waves=50, modes=5, depth=d)
        s, t = Dysthe(length=1000, waves=50, modes=9, depth=d, dispersion=n), Dysthe(length=1000, waves=50, modes=9, depth=d)
        @test q.ω[3] ≈ r.ω[3]
        @test log2(abs((s.ω[9] - t.ω[9])/(q.ω[5] - r.ω[5]))) ≈ n + 1 atol=0.15
    end
end
