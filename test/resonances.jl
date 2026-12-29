# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

using GenericFFT, DoubleFloats

@testset "Capillary and gravity limits" begin
    for T in (Float32,Float64,Double64,BigFloat)
        basic = (length=16T(π),waves=8,modes=5,points=64,gravity=1)
        for d in (T(1),T(2),T(Inf))
            p = CapillaryGravityNLS(; basic..., depth=d, surface_tension=0)
            q = VorticityEnvelope(; basic..., depth=d)
            @test p.β ≈ q.β rtol=512eps(T)
            @test p.α ≈ q.α rtol=512eps(T)
            @test p.bound ≈ q.bound rtol=512eps(T)
        end
        for B in (T(1)/10,T(1)/4,T(1),T(100))
            p = CapillaryGravityNLS(;basic...,surface_tension=B,density=1)
            @test p.ω ≈ sqrt(1+B)
            @test p.α ≈ (3B^2+6B-1)/(8*(1+B)*p.ω)
            @test p.β ≈ p.ω*(8+B+2B^2)/(16*(1-2B)*(1+B))
            @test p.bound ≈ (1+B)/(2*(1-2B))
            @test (sideband_growth(p,T(1)/50,T(1)/10)>0) == (B < T(1)/5 || B > T(1)/2)
        end
        p = CapillaryGravityNLS(;basic...,dispersion=:exact)
        @test p isa BaseW.AbstractWaveProblem{1,T}
        @test BaseW.domain(p).density == T(1000)
        @test sideband_growth(p,T(1)/10^8,T(1)/10) > 0
        @test frequency(p,T(9)/8,0) ≈ sqrt((1+(T(91)/1250000)*(T(9)/8)^2)*T(9)/8)
        a = coefficients(p,T(1)/16)
        @test first(surface_elevation(p,a)) ≈ T(1)/16+p.bound/256
        z = copy(a)
        h = T(1)/32
        evolve!(a,p,h; step=h)
        @test a[3] ≈ cis(-h*frequency(p,T(1)/16))/16 rtol=512eps(T)+h^9
        reverse_flow!(a,p)
        evolve!(a,p,h; step=h)
        @test reverse_flow!(a,p) ≈ z rtol=512eps(T)+h^9
        @test_throws BaseW.RegimeValidityError CapillaryGravityNLS(;basic...,density=1,surface_tension=T(1)/2)
        @test_throws BaseW.RegimeValidityError CapillaryGravityNLS(;basic...,density=1,surface_tension=T(9)/10,depth=2)
    end
    @test_throws ArgumentError CapillaryGravityNLS(length=20π,waves=10,modes=5,density=0)
    @test_throws BaseW.RegimeValidityError LongShortResonance(length=20π,waves=10,modes=5,depth=2)
    @test_throws BaseW.RegimeValidityError WiltonRipple(length=20π,waves=10,modes=5)
    @test_throws BaseW.RegimeValidityError wilton_wavenumber(0.001)
    # Compare the capillary-dominated limit with the pure capillary law (A9).
    p = CapillaryGravityNLS(length=20π,waves=10,modes=5,depth=2,
                            surface_tension=1,density=1,gravity=1e-15)
    s,r = tanh(2.0),sech(2.0)^2
    @test p.β ≈ -sqrt(s)*(1+6r*((s+2r)/(3s+2r))^2)/(16s^2) rtol=1e-13
end

@testset "Wilton root and harmonic exchange" begin
    for T in (Float32,Float64,Double64,BigFloat)
        k = wilton_wavenumber(T(Inf))
        @test T(259) < k < T(260)
        d = T(1)/100
        j = wilton_wavenumber(d)
        @test 0 < j < k
        p = WiltonRipple(length=16T(π)/j,depth=d,waves=8,modes=5,points=64)
        @test p isa BaseW.AbstractWaveProblem{1,T}
        @test p.ω[2] ≈ 2p.ω[1] rtol=128eps(T)
        @test p.weight ≈ 1+tanh(j*d)^2 rtol=128eps(T)
        @test p.coupling[1] ≈ p.ω[1]*j*(3-tanh(j*d)^2)/(4tanh(j*d)) rtol=128eps(T)
        q = WiltonRipple(length=16T(π),waves=8,modes=5,density=1,surface_tension=T(1)/2,gravity=1,points=64)
        @test q.weight ≈ T(2)
        @test q.coupling[1] ≈ q.ω[1]/2
        @test q.coupling[2] ≈ q.ω[1]/4
        @test q.cg[1] ≈ 5q.ω[1]/6
        @test q.cg[2] ≈ 7q.ω[1]/6
        A = T(1)/8
        a = coefficients(q,A,0)
        @test first(surface_elevation(q,a)) ≈ A
        h = T(1)/64
        evolve!(a,q,4h;step=h)
        θ = 4h*A*q.coupling[1]/sqrt(T(2))
        @test a[3,1] ≈ A*cis(-4h*q.ω[1])*sech(θ) rtol=1024eps(T)+h^9
        @test a[3,2] ≈ -im*A*cis(-4h*q.ω[2])*tanh(θ)/sqrt(T(2)) rtol=1024eps(T)+h^9
    end

    # McGoldrick (2.13). The intensity roots in units of A₀² are −1/5, 1/4, 1.
    # At the complete elliptic integral the squared Jacobi sine equals one.
    p = WiltonRipple(length=16π,waves=8,modes=5,density=1,surface_tension=0.5,gravity=1)
    A₀ = 0.1
    a = coefficients(p,A₀,A₀/sqrt(40))
    I = conserved_quantities(p,a)
    K = setprecision(BigFloat,192) do
        sum(inv(sqrt(1-5sinpi(BigFloat(j)/128)^2/8)) for j in 0:127)*BigFloat(π)/256
    end
    time = Float64(K)/(A₀*p.coupling[1]*sqrt(3/5))
    evolve!(a,p,time; step=time/256)
    @test abs2(a[3,1]) ≈ A₀^2/4 rtol=1e-12
    @test abs2(a[3,2]) ≈ 2A₀^2/5 rtol=1e-12
    @test collect(values(conserved_quantities(p,a))) ≈ collect(values(I)) rtol=1e-13
    reverse_flow!(a,p)
    evolve!(a,p,time; step=time/256)
    @test reverse_flow!(a,p) ≈ coefficients(p,A₀,A₀/sqrt(40)) rtol=2e-12

    p = WiltonRipple(length=16π,waves=8,modes=5,density=1,surface_tension=0.5,gravity=1,detuning=0.02)
    a = coefficients(p,x -> 0.04cos(x/8),x -> 0.01cis(x/4))
    I = conserved_quantities(p,a)
    evolve!(a,p,2;step=0.05)
    @test collect(values(conserved_quantities(p,a))) ≈ collect(values(I)) rtol=1e-13
end

@testset "Real long wave, mass and Hamiltonian" begin
    for T in (Float32,Float64,Double64,BigFloat)
        p = LongShortResonance(length=16T(π),waves=8,modes=7,points=64,depth=2,
                               density=1,surface_tension=T(9)/10,gravity=1)
        @test p isa BaseW.AbstractWaveProblem{1,T}
        @test_throws ArgumentError coefficients(p,0,im)
        a = coefficients(p,x -> (1+cis(x/8))/T(50),x -> (1+sin(x/4))/T(100))
        A,L = envelope(p,a)
        @test L isa Vector{T}
        @test size(a) == (7,2)
        @test first(surface_elevation(p,a)) ≈ T(1)/20
        z = copy(a)
        I = conserved_quantities(p,a)
        h = T(1)/64
        evolve!(a,p,2h;step=h)
        J = conserved_quantities(p,a)
        @test a[:,2] ≈ conj.(reverse(a[:,2])) rtol=128eps(T)
        @test I.mass == J.mass
        for name in (:action,:momentum,:energy)
            @test I[name] ≈ J[name] rtol=2048eps(T)+h^9
        end
        reverse_flow!(a,p)
        evolve!(a,p,2h;step=h)
        @test reverse_flow!(a,p) ≈ z rtol=2048eps(T)+h^9
        a[2,2] += 1
        @test_throws ArgumentError envelope(p,a)
    end
end

@testset "Long-wave pole of the nonresonant cubic" begin
    for T in (Float32,Float64,Double64,BigFloat), (k,g,m) in ((1,1,2),(2,3,3))
        # Solve (u + w B)² = 4m s (1 + B) with m = kd and B = σk²/(ρg).
        s, r = tanh(T(m)), sech(T(m))^2
        u, w = s+m*r, 3s+m*r
        z = 2u*w-4m*s
        B = (sqrt(z^2-4w^2*(u^2-4m*s))-z)/(2w^2)
        d = T(m)/k
        args = (length=16T(π)/k,waves=8,modes=5,gravity=g,depth=d,density=1)
        p = LongShortResonance(;args...,surface_tension=B*g/k^2)
        c = sqrt(g*d)
        J = sqrt(g*(1+B)/(k*s))/2
        @test abs(p.drift) < 32eps(T)*c
        @test p.μ ≈ k*J/2+c*k^2*r*J^2/(2g) rtol=64eps(T)
        # Sample the scalar formula on both sides, never at the pole itself.
        # This test bypasses the exclusion band only to measure the residue.
        h = sqrt(eps(T))
        for δ in (-h,h)
            a = CapillaryGravityNLS(;args...,surface_tension=(B+δ)*g/k^2,
                                    regime_check=:off)
            v = c-a.cg
            @test v*δ < 0
            @test -v*a.β ≈ p.γ*p.μ rtol=32h
        end
    end
end

@testset "Stationary and travelling bright pulses over long depressions" begin
    # A positive speed mismatch permits a stationary pulse in the group frame.
    # At zero mismatch a localised bright pulse must travel towards negative x.
    s,r = tanh(2.0),sech(2.0)^2
    u,v = s+2r,3s+2r
    z = 2u*v-8s
    τ = (-z+sqrt(z^2-4v^2*(u^2-8s)))/(2v^2)
    L = 288π
    for (tension,q) in ((0.88,0.0),(τ,-3/144))
        p = LongShortResonance(length=L,waves=144,modes=287,depth=2,gravity=1,
                               density=1,surface_tension=tension,points=1024)
        q == 0 || @test abs(p.drift) < 1e-14
        b = 0.065
        speed = 2p.α*q
        # Obtain the reference amplitudes from the two mean balances at k = g = 1.
        J₀ = sqrt((1+tension)/s)/2
        c = (u+v*tension)/(2sqrt(s*(1+tension)))
        γ, μ = inv(c)+r*J₀, (J₀+c*r*J₀^2)/2
        height = b*sqrt(2p.α*(sqrt(2)-c-speed)/(γ*μ))
        pulse(x,t) = sech(b*(x-L/2-speed*t))
        A(x,t) = height*pulse(x,t)*cis(q*(x-L/2)+p.α*(b^2-q^2)*t)
        long(x,t) = -2p.α*b^2/γ*pulse(x,t)^2
        a = coefficients(p,x -> A(x,0),x -> long(x,0))
        I = conserved_quantities(p,a)
        evolve!(a,p,10; step=0.25)
        X,Y = envelope(p,a)
        x = surface_nodes(p)
        @test X ≈ A.(x,10) rtol=2e-9
        @test Y ≈ long.(x,10) rtol=2e-9
        J = conserved_quantities(p,a)
        @test I.mass == J.mass
        @test I.action ≈ J.action rtol=1e-13
        @test I.momentum ≈ J.momentum rtol=1e-13
        @test I.energy ≈ J.energy rtol=1e-13
    end
end
