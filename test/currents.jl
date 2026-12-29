# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

using GenericFFT, DoubleFloats

@testset "Constant shear, dispersion and the focusing boundary" begin
    for T in (Float32,Float64,Double64,BigFloat)
        basic = (length=16T(π), waves=8, modes=5, gravity=1, points=64)
        Ω, U = T(1)/4,T(1)/5
        p = VorticityEnvelope(; basic..., vorticity=Ω,current=U,depth=2)
        @test p isa BaseW.AbstractWaveProblem{1,T}
        @test p.intrinsic^2+tanh(T(2))*Ω*p.intrinsic ≈ tanh(T(2))
        @test p.ω ≈ p.intrinsic+U
        @test p.bound > 0
        @test sideband_growth(p,T(1)/8,T(1)/10) isa T
        a = coefficients(p,T(1)/16)
        @test first(surface_elevation(p,a)) ≈ T(1)/16+p.bound/256
        h = T(1)/64
        evolve!(a,p,h; step=h)
        @test a[3] ≈ cis(-frequency(p,T(1)/16)*h)/16 rtol=512eps(T)+h^9
        @test conserved_quantities(p,a).energy isa T
        u = VorticityEnvelope(; basic..., vorticity=Ω)
        @test u.cg ≈ inv(2sqrt(1+Ω^2/4))
        @test u.α ≈ -inv(8*(1+Ω^2/4)*sqrt(1+Ω^2/4))
        @test VorticityEnvelope(;basic...,depth=T(13627)/10000).β < 0
        @test VorticityEnvelope(;basic...,depth=T(13629)/10000).β > 0
        @test VorticityEnvelope(;basic...,vorticity=-T(6)/5).β < 0
        @test VorticityEnvelope(;basic...,vorticity=-one(T)).β > 0
    end
    for d in (1.2,2.0,Inf), Ω in (-0.7,0.0,0.4)
        p = VorticityEnvelope(length=16π, waves=8, modes=7, depth=d, gravity=1, vorticity=Ω)
        w(k) = sqrt(k*tanh(k*d)+(Ω*tanh(k*d)/2)^2)-Ω*tanh(k*d)/2
        h = big"1e-12"
        @test p.cg ≈ (w(1+h)-w(1-h))/(2h) rtol=2e-14
        @test p.α ≈ (w(1+h)-2w(one(h))+w(1-h))/(2h^2) rtol=2e-13
        a = coefficients(p,x -> 0.02+0.01cis(x/8))
        z,I = copy(a),conserved_quantities(p,a)
        evolve!(a,p,2; step=0.1)
        @test collect(values(I)) ≈ collect(values(conserved_quantities(p,a))) rtol=1e-13
        reverse_flow!(a,p)
        evolve!(a,p,2; step=0.1)
        @test reverse_flow!(a,p) ≈ z rtol=1e-13
    end
end

@testset "Flux across opposing and following currents" begin
    for T in (Float32,Float64,Double64,BigFloat)
        p = CurrentEnvelope(period=16T(π),waves=8,modes=5,points=64,gravity=1,current=x -> -x/16)
        s = current_carrier(p,T(1))
        @test s.k > 1
        @test s.intrinsic-s.k/16 ≈ one(T)
        @test s.velocity > 0
        a = coefficients(p,T(1)/40)
        m = conserved_quantities(p,a).action_flux
        evolve!(a,p,one(T); step=T(1)/16)
        A = envelope(p,a; fetch=1)
        @test first(abs.(A)) > T(1)/40
        @test s.flux*sum(abs2,A)/length(A) ≈ m rtol=512eps(T)+T(1)/10^13
        @test coefficients(p,A; fetch=1) ≈ a rtol=1024eps(T)
        @test eltype(surface_elevation(p,a; fetch=1)) == T
        @test_throws BaseW.RegimeValidityError current_carrier(p,T(4))
        jet = CurrentEnvelope(length=(16T(π),16T(π)),waves=8,modes=(3,5),points=(64,64),
                              gravity=1,current=y -> cos(y/8)/16)
        b = coefficients(jet,(x,y) -> (1+cis(x/8)+cis(y/8))/T(64))
        @test size(b) == (3,5)
        I = conserved_quantities(jet,b).action
        z = copy(b)
        h = T(1)/32
        evolve!(b,jet,h; step=h)
        @test conserved_quantities(jet,b).action ≈ I rtol=2048eps(T)+h^9
        reverse_flow!(b,jet)
        evolve!(b,jet,h; step=h)
        @test reverse_flow!(b,jet) ≈ z rtol=2048eps(T)+h^9
    end

    base = (period=16π, waves=8, modes=5, gravity=1)
    for U in (-0.1,0.0,0.2)
        p = CurrentEnvelope(; base..., depth=2, current=x -> U)
        s = current_carrier(p,0)
        @test s.k*U+sqrt(s.k*tanh(2s.k)) ≈ 1
        @test s.velocity > 0
    end
    @test_throws BaseW.RegimeValidityError CurrentEnvelope(; base...,current=x -> -0.26)
    @test_throws BaseW.RegimeValidityError CurrentEnvelope(; base...,depth=2,current=x -> -0.3)
    @test_throws ArgumentError CurrentEnvelope(; base...,length=(20,20),current=0)
    p = CurrentEnvelope(; base...,current=x -> x/16)
    a = coefficients(p,0.1)
    evolve!(a,p,1; step=0.05)
    @test maximum(abs,envelope(p,a; fetch=1)) < 0.1
    @test conserved_quantities(p,a; fetch=1).action_flux ≈ 0.005 rtol=2e-14

    p = CurrentEnvelope(period=20π,waves=10,modes=7,gravity=1,current=x -> -0.15tanh(x/10))
    a = coefficients(p,t -> 0.06*(1+0.1cos(t/10)))
    I = conserved_quantities(p,a)
    evolve!(a,p,50; step=0.5)
    J = conserved_quantities(p,a; fetch=50)
    @test abs(J.action_flux/I.action_flux-1) < 32eps()
    @test J.action > I.action
    @test frequency(p,current_carrier(p,5).k,0;fetch=5) ≈ 1
    @test sideband_growth(p,0.01,0.06;fetch=5) > 0
end

@testset "Jet refraction and shear correction" begin
    args = (length=(16π,16π),waves=8,modes=(5,5),gravity=1,current=y -> cos(y/8)/8)
    p = CurrentEnvelope(;args...)
    f = CurrentEnvelope(;args...,shear=:full)
    a = zeros(ComplexF64,5,5)
    a[4,4] = 0.1
    du,dv = similar(a),similar(a)
    WaveEnvelopes.interaction_term(p)(du,a,0)
    WaveEnvelopes.interaction_term(f)(dv,a,0)
    @test du[4,5] ≈ -im*0.1*(1+1/8)/16
    @test du[4,3] ≈ du[4,5]
    @test dv[4,5]-du[4,5] ≈ -im*0.1/(2*16*8^2)
    @test dv[4,3]-du[4,3] ≈ im*0.1/(2*16*8^2)
    @test size(surface_elevation(p,a)) == p.grid.points
end
