# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

using FFTW

# Energy of the water per unit length and density, with the terms of the second, third and fourth order in the height of the waves
function water_energy(p, η, ψ)
    n = length(η)
    k = (2π/p.length) .* [j <= n÷2 ? j : j - n for j in 0:n-1]
    G = [iszero(q) ? 0.0 : abs(q)*tanh(abs(q)*p.depth) for q in k]
    apply(symbol, f) = real(ifft(symbol .* fft(f)))
    w = apply(G, ψ)
    slope, curve = apply(im .* k, ψ), apply(-k.^2, ψ)
    cubic = η .* (slope.^2 .- w.^2)
    quartic = η.^2 .* w .* curve .+ (η .* w) .* apply(G, η .* w)
    return sum(ψ .* w .+ p.gravity .* η.^2 .+ cubic .+ quartic)/2n
end

# The change of variables is canonical, so that the energy of the water at the surface is that of the equation. The waves 2 and 3 have no
# other term up to the fourth order. The first one beyond turns with 3φ₂ − 2φ₃, and the mean over two phases φ₃ that differ by π/2 removes it.
@testset "Energy of the water at depth $d" for d in (Inf, 20.0, 8.0)
    function difference(ε)
        p = Zakharov(length=100, modes=2:3, depth=d, gravity=9.81, points=48, regime_check=:off)
        mean(φ) = (a = ε .* [cis(0.3), 0.6cis(φ)] ./ WaveEnvelopes.metres.(Ref(p), p.k) ./ p.k;
                   water_energy(p, surface_elevation(p, a), surface_potential(p, a)) - BaseW.energy(p, a))
        return (mean(1.1) + mean(1.1 + π/2))/2
    end
    @test abs(difference(0.02)) < 2e-3*0.02^4*9.81/0.12^2
    @test 5.7 < log2(abs(difference(0.04)/difference(0.02))) < 6.3
end

harmonic(η, m) = 2real(sum(η .* cis.(-2π*m .* (0:length(η)-1) ./ length(η))))/length(η)
@testset "One wave of Stokes" begin
    # The first three harmonics have the ratios ½ε and ⅜ε² on deep water, and the second has (3 − σ²)/(4σ³) ε at the depth d.
    p = Zakharov(length=2π, modes=1, gravity=1)
    for ε in (0.01, 0.02)
        η = surface_elevation(p, coefficients(p, x -> ε*cis(x)))
        first, second, third = harmonic.(Ref(η), 1:3)
        @test second/first^2 ≈ 1/2 rtol=ε^2
        @test third/first^3 ≈ 3/8 rtol=3ε^2
        # Bessel functions give the closed form of the sum over all orders.
        J(m, z) = sum(cos(m*t - z*sin(t)) for t in range(0, 2π; length=65)[1:64])/64
        @test all(m -> harmonic(η, m) ≈ 2J(m, m*ε)/m, 1:3)
    end
    for d in (0.8, 1.5, 3.0), ε in (0.005, 0.01)
        q = Zakharov(; length=2π, modes=1, gravity=1, depth=d)
        η = surface_elevation(q, coefficients(q, x -> ε*cis(x)))
        σ = tanh(d)
        @test harmonic(η, 2)/harmonic(η, 1)^2 ≈ (3 - σ^2)/4σ^3 rtol=30ε^2
        @test abs(sum(η)) < 1e-15length(η)
    end
end

# The flow driven by all pairs of waves becomes Burgers' equation on deep water, which the characteristics solve in closed form.
let W = WaveEnvelopes, p = DyachenkoZakharov(length=100.0, modes=6, points=161)
    a = coefficients(p, x -> 0.6cis(2π*x/100) + 0.2cis(2π*5x/100 + 1))
    M = W.bandwidth(p)
    c = W.bind!(W.place!(zeros(ComplexF64, 2M), p, a), p, 1)
    k = 2π/100 .* (1:M)
    right, left = c[1:M], conj.(c[M+1:2M])
    @test W.real_field(p, W.elevation_part.(Ref(p), k) .* (right .+ left)) ≈ surface_elevation(p, a) rtol=1e-10
    @test W.real_field(p, -im .* W.potential_part.(Ref(p), k) .* (right .- left)) ≈ surface_potential(p, a) rtol=1e-10
end

@testset "What the band cannot hold" begin
    p = Zakharov(length=100, modes=2:9)
    x = surface_nodes(p)
    k = 2π/100
    Regime = BaseW.RegimeValidityError
    @test_logs coefficients(p, x -> cis(3k*x))
    @test_logs (:warn, r"3\.8 per cent of the field") coefficients(p, x -> cis(3k*x) + 0.2cis(-3k*x))
    @test_throws Regime coefficients(p, x -> cis(3k*x) + cis(-3k*x))
    @test_throws "Give more modes" coefficients(p, x -> cis(12k*x))
    @test coefficients(p, x -> cos(3k*x)) ≈ coefficients(p, x -> cis(3k*x))                 # a real signal is the elevation itself
    loose = Zakharov(length=100, modes=2:9, regime_check=:off)
    @test_logs coefficients(loose, x -> cis(3k*x) + cis(-3k*x))
    a = coefficients(p, x -> 0.5cis(3k*x))
    η, ψ = surface_elevation(p, a), surface_potential(p, a)
    @test_throws Regime coefficients(p, η, -ψ)                                              # all waves turned to the left
    @test_throws "mean level" coefficients(p, η .+ 1, ψ)
    @test_throws "finite real values of η" coefficients(p, η .* im, ψ)
    @test_throws "finite real values of ψ" coefficients(p, η, fill(NaN, length(η)))
    @test_throws DimensionMismatch coefficients(p, η[1:5], ψ)
    @test_throws "finite complex values" coefficients(p, x -> Inf)
    @test_throws "too steep" coefficients(p, x -> 9cos(3k*x), x -> 0.0)
end

@testset "Seas in metres" begin
    F(k) = 0.02k^(-3)*(k > 0.05)
    for p in (Zakharov(length=20000, modes=100:700), Dysthe(length=20000, waves=300, modes=401, depth=40))
        variance(a) = sum(abs2, envelope(p, a))/2length(surface_nodes(p))
        expected = sum(F, p.k)*2π/20000
        @test variance(random_sea(p, F; rng=Xoshiro(1), gaussian=false)) ≈ expected
        draws = [variance(random_sea(p, F; rng=Xoshiro(s))) for s in 1:200]
        @test abs(sum(draws)/200 - expected) < 5sqrt(sum(abs2, F.(p.k) .* 2π/20000)/200)
    end
end

# The flow beneath a group turns its crests by the angle θ with θ_x = P_c (|B|² − ⟨|B|²⟩). The sum over all pairs of waves knows it.
@testset "The slow phase of the crests" begin
    function phases(waves)                                # the angle at the nodes and its formula, for a group in a box of this many waves
        κ, L, d = 2π/50, 50.0waves, 50/π
        p = Zakharov(length=L, modes=waves-12:waves+12, depth=d)
        b = coefficients(p, x -> 0.1cis(κ*x)*exp(-(rem(x, L, RoundNearest)/(L/10))^2/2))
        x, η = surface_nodes(p), surface_elevation(p, b)
        k = 2π/L .* (waves-18:waves+18)
        A = cis.(x .* transpose(k .- κ))*(cis.(-k .* transpose(x))*η) .* 2/length(x)
        carried = cis.(x .* transpose(p.k .- κ))
        free, N = carried*(sqrt.(2p.ω ./ p.gravity) .* b), abs2.(carried*b)
        ω, c = WaveEnvelopes.dispersion_series(κ, d, p.gravity, 1)
        ω_d = p.gravity*κ^2*(1 - tanh(κ*d)^2)/2ω
        P_c = -(c*κ + d*ω_d)*(p.gravity*κ + c*ω_d)/(p.gravity*d - c^2)^2
        slope = P_c .* (N .- sum(N)/length(N))
        θ = cumsum(slope) .- slope ./ 2
        inside = abs.(free) .> 0.02
        return (angle.(A ./ free))[inside], ((θ .- sum(θ)/length(θ)) .* L/length(x))[inside]
    end
    error(n) = ((measured, formula) = phases(n); norm(measured .- formula)/norm(formula))
    @test error(80) < 0.03
    @test error(40)/error(80) > 2.5
end
