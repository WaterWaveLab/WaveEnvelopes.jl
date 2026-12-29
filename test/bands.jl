# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

# Measure the spectral radius of the linearized evolution, without using D or B.
function measured_growth(p,k,h,A,t)
    function column(mode)
        a = zeros(ComplexF64,length(p.k))
        index(j) = mod(j,length(a))+1
        a[index(k)] = A
        a[index(mode)] = ε = 1e-6
        evolve!(a,p,t; step=t/256)
        phase = conj(a[index(k)])/abs(a[index(k)])
        return [a[index(k+h)]*phase,conj(a[index(k-h)]*phase)] / ε
    end
    M = hcat(column(k+h),column(k-h))
    return log(maximum(abs,eigvals(M)))/t
end
let n = 31, errors = Float64[], growing = 0
    for α in (0.5,2.0), β in (0,1), λ in (-1,1)
        p = MajdaMcLaughlinTabak(; points=n,α,β,λ,c=α==2 ? 0.5 : 1)
        A = α == 2 ? 1.25 : 0.4
        rate = sideband_growth(p,4,1,A)
        actual = measured_growth(p,4,1,A,0.5)
        println((;α,β,λ,rate,actual))
        growing += rate > 0
        push!(errors,abs(actual-rate))
        @test rate ≈ actual atol=2e-7
        @test sideband_growth(p,-4,1,A) == rate
        @test sideband_growth(p,4,0,A) == 0
    end
    @test growing == 4
    p = CubicSchroedinger(points=n)
    @test measured_growth(p,0,1,1.0,1.0) ≈ sqrt(3)/2 atol=2e-7
    @test sideband_growth(p,0,2,1) == sideband_growth(p,0,3,1) == 0
    @test sideband_growth(p,0,1e-10,1) ≈ 1e-10
    println("Largest discrepancy in sideband growth ",maximum(errors))
end

# Hand calculations: the lower sideband is the mean, which takes no part, a negative β, and a wave without interaction.
@test sideband_growth(MajdaMcLaughlinTabak(points=5),1,1,1) == 0
@test sideband_growth(MajdaMcLaughlinTabak(points=11,α=3,β=-2,λ=-1),4,1,2) ≈ sqrt(1136)
@test frequency(CubicSchroedinger(points=5),2,1) == 1

# Dispersion and interaction nearly balance. With α = 4, β = −4, c = ½ and λ = −1 the factors are ½ and ½ + 2k² − 2k⁴, and with
# α = 1, β = −1 the pair is stable by a hair. The last rate has a square beyond the largest number.
for T in (Float32,Float64)
    p = MajdaMcLaughlinTabak(points=3003,length=2T(π),α=4,β=-4,c=1//2,λ=-1)
    @test sideband_growth(p,1500,1,1) ≈ sqrt(1500.0^4-1500.0^2-1/4)
    @test sideband_growth(p,1e8,1,1) ≈ 1e16
    @test sideband_growth(MajdaMcLaughlinTabak(points=1003,length=2T(π),α=1,β=-1),500,1,1) == 0
end
@test sideband_growth(CubicSchroedinger(points=5),0,1e80,1e80) ≈ sqrt(3)/2*1e160
# Steep waves with very long modulations, and a fractional power close to zero.
for (T,e) in ((Float32,42),(Float64,72),(BigFloat,560),(BigFloat,100000))
    K = ldexp(one(T),-e)
    p = CubicSchroedinger(points=5,length=2T(π)/K)
    @test sideband_growth(p,0,K,inv(K)) ≈ 1
    @test sideband_growth(p,K,K,1) ≈ K
    @test precision(sideband_growth(p,0,K,inv(K))) == precision(T)
end
let K = 2.0^(-72), p = MajdaMcLaughlinTabak(points=5,α=K^2,β=0)
    # The dispersion of the pair is α log(3/4)/2 to first order in α, and the interaction is twice λA² = 1.
    @test sideband_growth(p,1,0.5,1) ≈ K*sqrt(-log(0.75)) rtol=1e-14
end
@test sideband_growth(CubicSchroedinger(points=5),1e150,1e-150,1) ≈ 1e-150

# Exact edges of the band: the pair at K = 2A in the Schrödinger equation, also on a moving carrier, and the exact balance
# cK² = −3λA²K² of the dispersion with an interaction of the same degree.
for K in (0.5,1.0,3.0), k in (0.0,0.7,-5.0)
    p = CubicSchroedinger(points=5)
    @test sideband_growth(p,k,K,K/2) == 0 < sideband_growth(p,k,K,K/2*(1+1e-15))
end
@test sideband_growth(MajdaMcLaughlinTabak(points=5,α=2,β=-4,c=3,λ=-1),1,0.25,1) == 0

# Small differences of large terms, against the determinant with 16384 bits: a sideband beside the origin, a weak balance on a
# very long carrier, an interaction of fourth degree in a steep wave with a long modulation, and random pairs.
function growth_from_determinant(p, k, K, A)
    setprecision(BigFloat, 16384) do
        α, β, c, λ, q, h, a = BigFloat.((p.α, p.β, p.c, p.λ, k, K, A))
        s(x) = iszero(β) ? one(x) : iszero(x) ? zero(x) : abs(x)^(-β/4)
        Ω = c*abs(q)^α + λ*s(q)^4*a^2
        D(x) = c*abs(x)^α - Ω + 2λ*s(q)^2*s(x)^2*a^2
        B = λ*s(q)^2*s(q+h)*s(q-h)*a^2
        return typeof(p.α)(sqrt(max(zero(B), B^2 - ((D(q+h) + D(q-h))/2)^2)))
    end
end
let sea(T,α,β,c,λ) = MajdaMcLaughlinTabak(; points=5,length=2T(π),α,β,c,λ), beside = sea(Float64,6,0,1//32,-1)
    for K in (prevfloat(1.0),1.0,nextfloat(1.0)), A in (1.0,1024.0)
        @test sideband_growth(beside,1.0,K,A) ≈ growth_from_determinant(beside,1.0,K,A) > 0.9
    end
    @test sideband_growth(sea(Float64,4,-4,1//2,-1),2.0^90,1.0,1.0) ≈ 2.0^180
    @test sideband_growth(sea(Float64,2,-1,1,-1),1.0,2.0^-80,2.0^85) == 0
    rng = Xoshiro(3)
    for T in (Float32,Float64), _ in 1:100
        p = sea(T,rand(rng,(0.5,1,2,3,6,3rand(rng))),rand(rng,(0,1,-1,3,-4,4rand(rng)-2)),rand(rng,(1,1//32)),rand(rng,(-1,1)))
        k = T(2.0^rand(rng,-20:20))
        K = k*T(rand(rng,(2.0^-rand(rng,0:60),1-2.0^-rand(rng,1:22),1+2.0^-rand(rng,1:22),2.0^rand(rng,0:30),2rand(rng))))
        A = T(rand(rng,(1.0,2rand(rng)*Float64(k)^((p.α+p.β)/2)*min(K/k,k/K))))
        @test sideband_growth(p,k,K,A) ≈ growth_from_determinant(p,k,K,A) rtol=8eps(T)
    end
end

# At close spacing the direct subtraction loses all significant digits in Float64.
for β in (0,1)
    p = MajdaMcLaughlinTabak(points=15, β=β)
    k, h, A = big"4.0", big"1e-10", big"0.4"
    s(x) = x^(-BigFloat(β)/4)
    Ω = sqrt(k)+s(k)^4*A^2
    D(x) = sqrt(x)-Ω+2s(k)^2*s(x)^2*A^2
    B = s(k)^2*s(k+h)*s(k-h)*A^2
    expected = sqrt(B^2-((D(k+h)+D(k-h))/2)^2)
    @test sideband_growth(p,4,1e-10,0.4) ≈ Float64(expected) rtol=1e-13
end

@testset "Small pair couplings" begin
    # The pair at 3 and −1 has B = 1, D = (√3−1)/2 + 3⁻⁶⁰.
    p = MajdaMcLaughlinTabak(points=7, β=240)
    @test sideband_growth(p,1,2,3^30) ≈ sqrt(sqrt(3)/2) rtol=2eps(Float64)
    # At c = 0 and this separation, B = A²3^(−β/4) and D = B 3^(−β/4).
    for T in (Float32, Float64)
        β = nextfloat(zero(T))
        A = ldexp(one(T), T === Float32 ? 37 : 268)
        p = MajdaMcLaughlinTabak(points=7, length=2T(π), c=0, β=β)
        s = -BigFloat(β)*log(big(3))/2
        exact = T(BigFloat(A)^2*exp(s/2)*sqrt(-expm1(s)))
        @test sideband_growth(p,1,2,A) ≈ exact rtol=2eps(T)
    end
end

# The table of the depths against the formulas of Hasimoto and Ono (1972), p. 807, in their own
# notation, with 256 bits and the units g = k₀ = 1. Their Eq. (4.5) reads iψ_τ + μψ_ξξ = −ν|ψ|²ψ.
@testset "depth" begin
    function published(q)
        σ = tanh(q)
        ω0 = c0 = sqrt(σ)
        V = c0/2*(1 + (1 - σ^2)*q/σ)
        μ = -((σ - q*(1 - σ^2))^2 + 4q^2*σ^2*(1 - σ^2))/(8σ*ω0)
        ν = -((4c0^2 + 4(1 - σ^2)*c0*V + q*(1 - σ^2)^2)/(V^2 - q) +
              (9 - 10σ^2 + 9σ^4)/(2σ^2))/(2ω0)
        # The growth of a sideband from their Eq. (6.5), p. 808. For the elevation cos(k₀x) their potential has
        # the amplitude 1/(2ω0). The units of the manual are L₀ = 1/√2 and T₀ = 2 here.
        if q == 2 || q == 5
            row = only(r for r in rows if first(r) == q)
            problem = CubicSchroedinger(points=127, length=4π, dispersion=row[3]/2, λ=-row[4])
            for K in (0.5, 1.0)
                k² = 2K^2
                @test sideband_growth(problem, 0, K, 1) ≈ 2sqrt(max(0, μ*k²*(2ν/(4ω0^2) - μ*k²))) atol=1e-14
            end
        end
        (sqrt(σ), -8μ, -ν/2σ)
    end
    path = joinpath(pkgdir(WaveEnvelopes), "docs", "data", "depth.csv")
    rows = [parse.(Float64, split(l, ',')) for l in readlines(path)[3:end]]
    for (q, speed, dispersion, focusing) in rows
        @test all(isapprox.((speed, dispersion, focusing), published(big(q)); atol=1e-12))
        q >= 2 && @test abs(focusing - 1 + 1/(q - 1/4)) < 0.006
        q >= 10 && @test abs(focusing - 1 + 1/(q - 1/4)) < 1e-6
    end
    focus(q) = last(published(q))
    lo, hi = big"1.3", big"1.4"
    while hi - lo > big"1e-30"
        mid = (lo + hi)/2
        focus(mid) < 0 ? (lo = mid) : (hi = mid)
    end
    @test abs(lo - big"1.36278275672642") < big"1e-14"
    @test focus(big"1.3627") < 0 < focus(big"1.3629")
end
