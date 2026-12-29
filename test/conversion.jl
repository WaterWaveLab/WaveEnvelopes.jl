# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

using GenericFFT

@testset "One physical wave in different equations, $T" for T in (Float32, Float64, BigFloat)
    L = T(500)
    k = 2T(π)/L
    source = Zakharov(length=L, modes=8:12, points=101)
    a = Complex{T}[1+im, 0, -im, 2, 1-im] ./ 20
    initial = copy(a)
    # Compute the free elevation without an FFT or any conversion routine.
    A = sqrt.(2 .* sqrt.(source.gravity .* (k .* (8:12))) ./ source.gravity) .* a
    wave(x) = sum(A .* cis.(k .* (8:12) .* x))
    for q in (Dysthe(length=L, waves=11, modes=9, points=127),
              Dysthe(length=L, waves=11, modes=9, points=127, form=:elevation, order=3),
              DyachenkoZakharov(length=L, modes=4:16))
        b = coefficients(q, source, a)
        @test eltype(b) == Complex{T}
        @test all(iszero, b[findall(m -> m ∉ source.modes, q.modes)])
        x = surface_nodes(q)
        @test envelope(q, b) .* cis.(q.waves*k .* x) ≈ wave.(x)
        @test coefficients(source, q, b) ≈ a
    end
    @test a == initial
    @test coefficients(source, source, a) !== a
    @test coefficients(source, source, a) == a
    finite = Zakharov(length=L, depth=20, modes=8:12)
    group = Dysthe(length=L, depth=20, waves=10, modes=5)
    b = coefficients(group, finite, a)
    @test b == a
    @test surface_elevation(finite, a) ≈ surface_elevation(group, b)
    @test surface_potential(finite, a) ≈ surface_potential(group, b)
end

@testset "Protection against changing the sea" begin
    p = Zakharov(length=200, modes=1:5)
    a = ComplexF64[0,0,1,0,0]
    for q in (Zakharov(length=201, modes=5), Zakharov(length=200, depth=50, modes=5),
              Zakharov(length=200, gravity=9.81, modes=5), Zakharov(length=200f0, modes=5))
        @test_throws ArgumentError coefficients(q, p, a)
    end
    @test_throws ArgumentError coefficients(p, p, a[1:4])
    @test_throws ArgumentError coefficients(p, p, fill(ComplexF64(NaN), 5))
    q = Zakharov(length=200, modes=6:8)
    @test coefficients(q, p, zero(a)) == zeros(ComplexF64, 3)
    @test_throws BaseW.RegimeValidityError coefficients(q, p, a)
    narrow(check) = Dysthe(length=200, waves=3, modes=3, regime_check=check)
    # Equal canonical amplitudes contribute in proportion to sqrt(k).
    # Discarding mode 1 loses less variance than discarding mode 5.
    low = a + ComplexF64[0.32,0,0,0,0]
    high = a + ComplexF64[0,0,0,0,0.32]
    @test_logs (:warn, r"free elevation variance") coefficients(narrow(:strict), p, low)
    @test_throws BaseW.RegimeValidityError coefficients(narrow(:strict), p, high)
    @test_logs (:warn, r"free elevation variance") coefficients(narrow(:warn), p, high)
    @test_logs coefficients(narrow(:off), p, high) == a[2:4]
    @test_logs coefficients(narrow(:strict), p, a) == a[2:4]
end

@testset "Unpaired modes of a real elevation" begin
    for n in (60, 61)
        p = Zakharov(length=100, modes=2:9, points=n)
        η = cos.(6π .* (0:n-1) ./ n)
        # The mean accounts for (1/4)² / (1/2 + (1/4)²) = 1/9.
        @test_throws BaseW.RegimeValidityError coefficients(p, η .+ 0.25)
        @test_logs (:warn, r"2.0 per cent") coefficients(p, η .+ 0.1)
        @test_logs coefficients(p, η .+ 0.05)
        if iseven(n)
            @test_throws BaseW.RegimeValidityError coefficients(p, η .+ 0.25 .* (-1).^(0:n-1))
            @test_throws BaseW.RegimeValidityError coefficients(p, (-1).^(0:n-1))
        end
    end
end

@testset "A quartet needs four positive waves" begin
    for p in (Zakharov(length=100, modes=9), DyachenkoZakharov(length=100, modes=9),
              Dysthe(length=100, waves=5, modes=9), Dysthe(length=100, waves=5, modes=9, depth=12))
        for triplet in ((-1, 3, 1), (3, 0, 1), (1, 1, -1), (1, 1, 2), (1, 1, 3))
            @test iszero(interaction(p, triplet...))
        end
    end
end
