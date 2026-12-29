# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

using GenericFFT, DoubleFloats

@testset "Physical rates and the wind threshold" begin
    for T in (Float32,Float64,Double64,BigFloat)
        basic = (length=16T(π),waves=8,modes=5,points=64,gravity=1)
        ν = T(1)/128
        p = ViscousWindDysthe(;basic...,viscosity=ν)
        @test p isa BaseW.AbstractWaveProblem{1,T}
        a = coefficients(p,T(1)/16)
        @test budget(p,a).damping.action ≈ 4ν/256
        @test iszero(budget(p,a).growth.action)
        @test spectral_mean(p,a) ≈ one(T)
        @test first(surface_elevation(p,a)) ≈ T(1)/16+T(1)/512
        @test sideband_growth(p,T(1)/8,T(1)/16) < 0
        h = T(1)/64
        evolve!(a,p,4h;step=h)
        @test sum(abs2,a) ≈ exp(-16ν*h)/256 rtol=1024eps(T)+h^6
        @test_throws ArgumentError reverse_flow!(a,p)
        q = ViscousWindDysthe(;basic...,wind_speed=2,air_density=1,water_density=1000)
        b = coefficients(q,T(1)/16)
        @test budget(q,b).growth.action ≈ T(1)/(2000*256)
        @test budget(q,b).spectral_mean isa T
        @test sideband_growth(q,T(1)/8,T(1)/16) isa T
        r = ViscousWindDysthe(;basic...,wind_speed=1,order=3)
        @test r.linear.growth[3] == 0
        @test r.linear.growth[4] > 0
        @test iszero(r.linear.growth[2])
    end
    @test_throws ArgumentError ViscousWindDysthe(length=100,waves=10,modes=7,viscosity=-1)
    @test_throws BaseW.RegimeValidityError ViscousWindDysthe(length=100,waves=10,modes=7,depth=3)
end

@testset "The modulated mean and the instantaneous balance" begin
    basic = (length=20π,waves=10,modes=7,gravity=1,points=80)
    p = ViscousWindDysthe(;basic...,viscosity=0.01,wind_speed=1.2)
    a = coefficients(p,x -> 0.03+0.01cis(x/10)+0.02im*cis(-x/10))
    b = budget(p,a)
    @test b.nonlinear.action ≈ 0 atol=1e-20
    @test b.damping.spectral_mean > 0
    @test abs(b.nonlinear.spectral_mean) > 1e-12
    @test b.spectral_mean ≈ b.growth.spectral_mean-b.damping.spectral_mean+b.nonlinear.spectral_mean
    v = copy(a)
    evolve!(v,p,1e-5;step=1e-5)
    @test (spectral_mean(p,v)-spectral_mean(p,a))/1e-5 ≈ b.spectral_mean rtol=1e-6
    @test (sum(abs2,v)-sum(abs2,a))/1e-5 ≈ b.action rtol=1e-6

    # At very small amplitude the higher of two modes decays faster by the
    # difference of their squared absolute wavenumbers.
    r = ViscousWindDysthe(;basic...,viscosity=0.01)
    a = coefficients(r,x -> 1e-7*cos(x/10))
    evolve!(a,r,50;step=1)
    expected = 1-0.1tanh(4*0.01*50*(1.1^2-0.9^2)/2)
    @test spectral_mean(r,a) ≈ expected atol=2e-13
    @test spectral_mean(r,a) < 1
    @test_throws ArgumentError spectral_mean(p,zero(a))

    # The elevation form, including its mean flow, agrees with the independently
    # implemented quartets of the inviscid deep-water model.
    q = ViscousWindDysthe(;basic...)
    t = Dysthe(;basic...,form=:elevation,order=4)
    A(x) = 0.05+0.01cis(0.2x)-0.03im*cis(-0.1x)
    a,b = coefficients(q,A),coefficients(t,A)
    evolve!(a,q,3;step=0.1)
    evolve!(b,t,3;step=0.1)
    @test a ≈ b rtol=2e-13
    @test sideband_growth(q,0.1,0.09) ≈ sideband_growth(t,1.0,0.1,0.09) atol=2e-15

    # Dissipation can overcome the instantaneous growth of the cubic band.
    u = ViscousWindDysthe(;basic...,order=3,dispersion=2)
    v = ViscousWindDysthe(;basic...,order=3,dispersion=2,viscosity=0.01)
    @test sideband_growth(u,0.1,0.1) ≈ sqrt(0.00125*(0.01-0.00125))
    @test sideband_growth(v,0.1,0.1) < 0
end
