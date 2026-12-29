# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

# Eleven equations in metres with room for a wave of 50 m and its neighbours
const L = 1000.0
const everything = [
    DyachenkoZakharov(length=L, modes=8:36), DyachenkoZakharov(length=L, modes=8:36, form=:compact),
    Zakharov(length=L, modes=8:36), Zakharov(length=L, modes=8:36, depth=25),
    Dysthe(length=L, waves=20, modes=21), Dysthe(length=L, waves=20, modes=21, order=3),
    Dysthe(length=L, waves=20, modes=21, form=:elevation), Dysthe(length=L, waves=20, modes=21, dispersion=4),
    Dysthe(length=L, waves=20, modes=21, depth=25), Dysthe(length=L, waves=20, modes=21, depth=25, order=3),
    Dysthe(length=L, waves=20, modes=21, depth=25, dispersion=2, order=3)]
const κ = 2π*20/L
const period = 2π/sqrt(9.80665κ)
index(p, j) = findfirst(==(j), p.modes)

@testset "Very close neighbours of a deep-water carrier" for order in (3, 4)
    p = Dysthe(length=2000, waves=40, modes=7, order=order)
    k = p.k[4]
    A = 1/(10k)
    # Equations (8.10) and (8.11) give the same leading term for small h/k.
    for h in (k*1e-30, k*1e-100)
        @test sideband_growth(p, k, h, A) ≈ p.ω[4]*A*h/sqrt(8) rtol=8eps()
    end
    @test iszero(sideband_growth(p, k, 0, A))
end

@testset "A uniform wave turns at its own rate" for p in everything
    a = zeros(ComplexF64, length(p.k))
    a[index(p, 20)] = 0.8cis(0.4)/WaveEnvelopes.metres(p, κ)
    exact = a .* cis(-frequency(p, κ, 0.8)*20period)
    evolve!(a, p, 20period; rtol=1e-11)
    @test norm(a - exact) < 1e-9norm(exact)
    # Stokes (1847): the frequency exceeds that of a gentle wave by ½(kA)² on deep water
    isinf(p.depth) && @test frequency(p, κ, 0.8)/frequency(p, κ, 0) ≈ 1 + (0.8κ)^2/2
end

# The rate of growth of two neighbours from the linearized motion, without its formula
function measured_growth(p, K, A, t)
    m = index(p, 20)
    scale = WaveEnvelopes.metres.(Ref(p), p.k)
    function column(j)
        a = zeros(ComplexF64, length(p.k))
        a[m] = A/scale[m]
        a[j] = ε = 1e-7A
        evolve!(a, p, t; rtol=1e-13, atol=1e-15A)
        phase = conj(a[m])/abs(a[m])
        return [a[m+K]*phase, conj(a[m-K]*phase)] ./ ε
    end
    return log(maximum(abs, eigvals(hcat(column(m+K), column(m-K)))))/t
end
@testset "Neighbours of a uniform wave" for p in everything
    for (K, A) in ((3, 0.8), (4, 1.0), (10, 0.8))
        rate = sideband_growth(p, κ, 2π*K/L, A)
        actual = measured_growth(p, K, A, 5period)
        @test rate ≈ actual atol=3e-8
    end
    @test sideband_growth(p, κ, 2π*3/L, 0.8) > 1e-3
    @test sideband_growth(p, κ, 0, 1) == sideband_growth(p, κ, 0.01, 0) == sideband_growth(p, κ, 2κ, 1) == 0
end

@testset "Packets of constant form" for p in everything
    p.strength isa WaveEnvelopes.Narrow && p.strength.elevation && continue
    b = breather(p; wavenumber=κ, steepness=0.15)
    a = copy(b.a)
    evolve!(a, p, 20period; rtol=1e-11)
    @test norm(a - b.a .* cis.(-(b.frequency .+ b.velocity .* p.k) .* 20period)) < 1e-8norm(a)
    @test 0.12 < steepness(p, b.a) < 0.24
    @test b.velocity ≈ sum([1, -8, 8, -1] .* [WaveEnvelopes.free(p, κ + j*1e-3κ) for j in (-2, -1, 1, 2)])/12e-3κ rtol=1e-9
end
let p = everything[1]
    @test_throws "between" breather(p; wavenumber=2π, steepness=0.1)
    @test_throws "steepness between 0" breather(p; wavenumber=κ, steepness=0.5)
    @test_throws "conserves the action alone" breather(everything[7]; steepness=0.1)
    # Waves on shallower water defocus and carry no such packet.
    @test_throws "no packet was found" breather(Zakharov(length=L, modes=8:36, depth=8.5, regime_check=:off); wavenumber=κ, steepness=0.1)
end

@testset "A uniform train is not a packet" begin
    for T in (Float32, Float64), order in (3, 4)
        model(kd) = Dysthe(length=T(2000), waves=40, modes=35, depth=T(kd/κ), order=order)
        @test_throws "uniform train" breather(model(1.35); steepness=0.1)
        p = model(1.40)
        b = breather(p; steepness=0.1)
        low, high = extrema(abs, envelope(p, b.a))
        @test low < high/2
    end
    # Even in deep water a packet may be much longer than the period.
    p = Dysthe(length=2000, waves=40, modes=35)
    @test_throws "uniform train" breather(p; steepness=1e-4)
end

# Two routes to the same water: the classical and the Hamiltonian form of Dysthe's equation differ by the square of the band.
@testset "Two forms of Dysthe's equation" begin
    # For a wave displaced from the expansion point by u, the coefficient of u/κ
    # in the elevation equation is 3 from the cubic strength and −1/2 from the
    # conversion to metres. The two couplings are B + Δ and B − Δ.
    a = 0.1/κ
    for form in (:hamiltonian, :elevation)
        p = Dysthe(length=L, waves=20, modes=21, form=form)
        ω = sqrt(p.gravity*κ)
        offsets = form == :elevation ? (-0.05κ, 0.0, 0.05κ) : (0.0,)
        for u in offsets, h in (0.1κ, 0.2κ)
            k = κ + u
            E = sqrt(p.gravity*k) - (sqrt(p.gravity*(k+h)) + sqrt(p.gravity*(k-h)))/2
            B = ω*κ^2*a^2/2 * (1 + 5u/(2κ) - h/κ)
            Δ = form == :elevation ? ω*κ*h*a^2/4 : 0.0
            @test sideband_growth(p, k, h, a) ≈ sqrt(E*(2B-E) - Δ^2) rtol=2e-11
        end
    end
    function gap(n)
        ends = map((:hamiltonian, :elevation)) do form
            p = Dysthe(length=50n, waves=n, modes=15, form=form)
            a = coefficients(p, x -> 1 + 0.2cos(2π*x/50n) + 0.1im*sin(2π*2x/50n))
            evolve!(a, p, 30period; rtol=1e-12)
            envelope(p, a)
        end
        return maximum(abs, ends[1] - ends[2])
    end
    @test 3.5 < gap(40)/gap(80) < 4.5
end

# The strength of a wave with itself and that of the flow with the wavenumber m, for a carrier κ on the depth d
function narrow_numbers(κ, m, d; g=9.80665)
    isinf(d) && return κ^3, -κ^2*abs(m)/2
    σ = tanh(κ*d)
    ω = sqrt(g*κ*σ)
    c, ω_d = ω/2κ*(1 + κ*d*(1-σ^2)/σ), g*κ^2*(1-σ^2)/2ω
    D = iszero(m) ? d : tanh(abs(m)*d)/abs(m)
    return κ^3*(9 - 10σ^2 + 9σ^4)/8σ^3, iszero(m) ? 0.0 : -(g*κ^2 + 2c*κ*ω_d + D*ω_d^2)/2(g*D - c^2)
end

# For order three the zero difference stays zero even when the limit through nonzero differences is finite.
@testset "The phase of a periodic long group at depth $d" for d in (12.0, 25.0, Inf)
    p = Dysthe(length=L, waves=20, modes=13, depth=d, order=3)
    g, σ = p.gravity, tanh(κ*d)
    S = κ^3*(9 - 10σ^2 + 9σ^4)/(8σ^3)
    P = if isinf(d)
        0.0
    else
        ω = sqrt(g*κ*σ)
        c = g*(σ + κ*d*(1-σ^2))/(2ω)
        ωd = g*κ^2*(1-σ^2)/(2ω)
        -(g*κ^2 + 2c*κ*ωd + d*ωd^2)/(2*(g*d - c^2))
    end
    # The largest possible offset in the quartic mean is 24, so the 32-point sum is exact.
    V = [cis(2π*m*j/32) for j in 0:31, m in -6:6]
    b = randn(Xoshiro(5), ComplexF64, 13)
    B = V*b
    N = abs2.(B)
    meanN = sum(N)/32
    expected = V' * (((S + 2P)*N .- 2P*meanN) .* B)/32
    rate = similar(b)
    WaveEnvelopes.problem(p).nonlinear!(rate, b, 0)
    @test rate ≈ -im * expected rtol=1e-12
    energy = (S + 2P)*sum(abs2, N)/64 - P*meanN^2
    @test conserved_quantities(p, b).energy - sum(p.ω .* abs2.(b)) ≈ energy rtol=1e-11
end

# The library sums over the waves. The book writes the same equation and its energy for the envelope B(x).
@testset "The envelope on the line at depth $d" for d in (Inf, 12.0)
    p = Dysthe(length=1000, waves=20, modes=13, depth=d)
    κ, n = p.k[7], 64
    x, m = 1000/n .* (0:n-1), 2π/1000 .* (-n÷2:n÷2-1)
    waves = cis.(x .* transpose(m))
    apply(symbol, f) = waves*(symbol .* (waves'*f) ./ n)
    band = n÷2 + 1 .+ (-6:6)
    b = randn(Xoshiro(3), ComplexF64, 13)
    B, B_x = waves[:,band]*b, waves[:,band]*(im .* m[band] .* b)
    N, J = abs2.(B), imag.(conj.(B) .* B_x)
    h = 1e-4κ
    S, S′ = narrow_numbers(κ, 0, d)[1], (narrow_numbers(κ+h, 0, d)[1] - narrow_numbers(κ-h, 0, d)[1])/2h
    P = [narrow_numbers(κ, y, d)[2] for y in m]
    P′ = isinf(d) ? zero(P) : [(narrow_numbers(κ+h, y, d)[2] - narrow_numbers(κ-h, y, d)[2])/2h for y in m]
    motion = S .* N .* B .+ 2B .* apply(P, N) .- im .* (S′ .* N .* B_x .+ B_x .* apply(P′, N) .+ B .* apply(P′, conj.(B) .* B_x))
    rate = similar(b)
    WaveEnvelopes.problem(p).nonlinear!(rate, b, 0)
    @test rate ≈ -im .* (waves'*motion)[band] ./ n rtol=1e-6
    energy = real(sum(S .* N.^2 .+ 2N .* apply(P, N) .+ S′ .* N .* J .+ 2J .* apply(P′, N)))/2n
    @test conserved_quantities(p, b).energy - sum(p.ω .* abs2.(b)) ≈ energy rtol=1e-6
end

# The coefficients of the equation for the first harmonic of the surface, Gandzha, Sedletsky and Dutykh (2014), p. 1205, Eqs. (4.2e) to
# (4.2g). The correction Δ of p. 1212, Eq. (A1), enters with the factors 1/2 and −1/2, as the book shows.
function printed_coefficients(q)
    s = tanh(q)
    m = s^2 - 1
    ν = m^2*q^2 - 2s*(s^2 + 1)*q + s^2
    q₃ = -(m^2*(9s^4 - 10s^2 + 9)*q^2 + 2s*(3s^6 - 23s^4 + 13s^2 - 9)*q - s^2*(7s^4 - 38s^2 - 9))/(16s^4*ν)
    Q₄₁ = (m^5*(3s^6 - 20s^4 - 21s^2 + 54)*q^5 - s*m^3*(11s^8 - 99s^6 - 61s^4 + 7s^2 + 270)*q^4 +
           2s^2*m*(7s^10 - 58s^8 + 38s^6 + 52s^4 - 181s^2 + 270)*q^3 - 2s^3*(3s^10 + 18s^8 - 146s^6 - 172s^4 + 183s^2 - 270)*q^2 -
           s^4*(s^8 - 109s^6 + 517s^4 + 217s^2 + 270)*q + s^5*(s^6 - 40s^4 + 193s^2 + 54))/(32s^5*ν^2)
    Q₄₂ = (-m^5*(3s^6 + 7s^4 - 11s^2 + 9)*q^5 + s*m^3*(11s^8 - 48s^6 + 66s^4 + 8s^2 + 27)*q^4 -
           2s^2*m*(7s^10 - 79s^8 + 282s^6 - 154s^4 - s^2 + 9)*q^3 + 2s^3*(3s^10 - 63s^8 + 314s^6 - 218s^4 + 19s^2 + 9)*q^2 +
           s^4*(s^8 + 20s^6 - 158s^4 - 28s^2 - 27)*q - s^5*(s^6 - 7s^4 + 7s^2 - 9))/(32s^5*ν^2)
    Δ = -(m^4*(3s^2 + 1)*q^3 - s*m^2*(5s^4 - 18s^2 - 3)*q^2 + s^2*m^2*(s^2 - 9)*q + s^3*m*(s^2 - 5))/(16s^3*ν)
    return q₃, Q₄₁ + Δ/2, Q₄₂ - Δ/2
end
@testset "The first harmonic of a long group at depth $q" for q in (0.8, 1.0, 1.363, 2.0, 4.0)
    n = 10^4
    p = Dysthe(length=2π*n, waves=n, modes=401, depth=q, gravity=1, regime_check=:off)        # the carrier has the wavenumber one
    near(K) = interaction(p, K + 1e-3, K - 1e-3, K)                                           # S₀ for the mean K, a linear function
    S₀, S₀′ = near(1.0), (near(1.01) - near(0.99))/0.02
    ω, c, half = WaveEnvelopes.dispersion_series(1.0, q, 1.0, 2)
    σ = tanh(q)
    ω_d = (1 - σ^2)/2ω
    turning = 2half*(c + q*ω_d)*(1 + c*ω_d)/(q - c^2)^2                                       # −c′P_c
    @test all(isapprox.((-S₀, S₀′ + turning, S₀*c/ω + turning) ./ 2σ, printed_coefficients(q); atol=2e-5, rtol=2e-5))
end

@testset "Time reversal of a one-way elevation" begin
    p = Dysthe(length=1000, waves=20, modes=9, form=:elevation)
    a = coefficients(p, x -> 0.4 + 0.1im*cis(2π*x/1000))
    b = copy(a)
    evolve!(b, p, 10; rtol=1e-10)
    expected = conj.(b)
    @test reverse_flow!(b, p) == expected
    evolve!(b, p, 10; rtol=1e-10)
    @test reverse_flow!(b, p) ≈ a rtol=1e-8
end
