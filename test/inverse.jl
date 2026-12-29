# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

using GenericFFT

@testset "There and back, $T" for T in (Float32, Float64, BigFloat)
    signal(x) = T(3)/10*cis(2T(π)*2x/100) + T(1)/10*cis(2T(π)*5x/100 + 1)
    group(x) = 1 + cos(2T(π)*x/500)/5
    for (p, A) in ((DyachenkoZakharov(length=T(100), modes=8, points=161), signal), (Zakharov(length=T(100), modes=2:8, depth=T(15)), signal),
                   (Dysthe(length=T(1000), waves=20, modes=9, points=321), group), (Dysthe(length=T(1000), waves=20, modes=9, form=:elevation, points=321), group),
                   (Dysthe(length=T(1000), waves=20, modes=9, depth=T(20)), group))
        a = coefficients(p, A)
        x = surface_nodes(p)
        @test envelope(p, a) ≈ A.(x)
        @test coefficients(p, A.(x)) ≈ a
        η, ψ = surface_elevation(p, a), surface_potential(p, a)
        @test eltype(η) == eltype(ψ) == T
        b = coefficients(p, η, ψ)
        println(T, " ", p, ": back within ", Float64(norm(b - a)/norm(a)))
        @test norm(b - a) < max(1e-11, 200eps(T))*norm(a)
        κ = p.waves == 0 ? zero(T) : p.k[(end+1)÷2]
        # To first order the surface is the real part of the field on its carrier.
        @test maximum(abs, η - real.(A.(x) .* cis.(κ .* x))) < 2steepness(p, a)*maximum(abs, η)
    end
end
