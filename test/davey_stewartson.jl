# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

using GenericFFT, DoubleFloats

@testset "Periodic wave groups in two dimensions" begin
    for T in (Float32,Float64,Double64,BigFloat)
        p = DaveyStewartson(length=(16T(π),8T(π)),waves=8,modes=(5,3),gravity=1,points=(48,12))
        x,y = surface_nodes(p)
        @test eltype(x) == eltype(y) == T
        @test BaseW.domain(p).sizes == (48,12)
        @test BaseW.surface_representation(p) isa BaseW.EnvelopeSurface
        @test BaseW.capabilities(p).horizontal_dimension == 2
        @test BaseW.capabilities(p).conserves_energy
        @test p == deepcopy(p) && hash(p) == hash(deepcopy(p))
        @test occursin("Stewartson",sprint(show,p))
        A = T(1)/16
        a = coefficients(p,A)
        @test size(a) == (5,3) && eltype(a) == Complex{T}
        @test maximum(abs,envelope(p,a) .- A) < 128eps(T)
        @test frequency(p,A) ≈ 1+A^2/2
        @test frequency(p,(T(1)/4,T(1)/4),0) ≈ 1+T(1)/8+T(1)/128
        @test steepness(p,a) ≈ A
        η, ψ = surface_elevation(p,a), surface_potential(p,a)
        @test maximum(abs,η .- (A*cos.(x) .+ A^2/2 .* cos.(2x))) < 128eps(T)
        @test maximum(abs,ψ .- (A*sin.(x) .+ A^2/2 .* sin.(2x))) < 128eps(T)
        @test BaseW.energy(p,a) ≈ A^2 + A^4/4
        h = T(1)/1024
        evolve!(a,p,2h; step=h)
        @test abs(a[1]-A*cis(-frequency(p,A)*2h)) < 512eps(T)+h^9
        f = [A*cis(u/4-v/4) for u in x, v in y]
        @test maximum(abs,envelope(p,coefficients(p,f)) .- f) < 128eps(T)
        @test coefficients(p,(u,v) -> A*cis(u/4-v/4)) ≈ coefficients(p,f)
        @test BaseW.momentum(p,coefficients(p,f))[2] ≈ -A^2/4
        @test sideband_growth(p,(A,zero(T)),A) ≈ sqrt((A^2/8)*(A^2-A^2/8))
    end

    args = (length=(20π,20π),waves=10,modes=(5,3),gravity=1)
    model(d) = DaveyStewartson(;args...,depth=d)
    # The longitudinal change of sign is that of Hasimoto and Ono (4.7).
    @test sideband_growth(model(1.36278),(1e-5,0),0.1) == 0
    @test sideband_growth(model(1.36279),(1e-5,0),0.1) > 0
    p = model(1.2)
    @test iszero(sideband_growth(p,(0.01,0),0.1))
    @test sideband_growth(p,(0.01,0.006),0.1) > 0
    @test iszero(sideband_growth(p,(0,0.01),0.1))
    @test iszero(sideband_growth(p,(0,0),0.1))
    # The uniform train and the modulated part must agree independently
    # with the one-dimensional solver at the same depth.
    for d in (1.2,2.0,Inf)
        p2 = model(d)
        p1 = Dysthe(length=20π,waves=10,modes=5,depth=d,gravity=1,order=3)
        @test frequency(p2,0.15) ≈ frequency(p1,1,0.15)
        @test sideband_growth(p2,(0.04,0),0.15) ≈ sideband_growth(p1,1,0.04,0.15)
    end

    # The capillary deep-water coefficient follows Eq. (2.20) of
    # Djordjevic and Redekopp after converting potential to elevation.
    B = 0.1
    cap = DaveyStewartson(;args...,surface_tension=1000B,dispersion=:exact)
    @test BaseW.capabilities(cap).surface_tension
    @test cap.density == 1000
    k = hypot(1.1,0.2)
    @test frequency(cap,(0.1,0.2),0) ≈ sqrt(k+B*k^3)
    @test frequency(cap,(-1,0),0) == 0
    @test (frequency(cap,0.2)-sqrt(1+B))/0.2^2 ≈ (8+B+2B^2)/(16sqrt(1+B)*(1-2B))
    @test surface_elevation(cap,coefficients(cap,0.1))[1] ≈ 0.1+0.01*(1+B)/(2(1-2B))
    @test sideband_growth(cap,(1e-10,0),0.1) > 0

    # Direct sum of all retained triples including the corners. The
    # longitudinal current and set-down are obtained by eliminating the
    # potential in Davey and Stewartson (2.13c), (2.14) and (2.15).
    a = random_sea(p,0.0001;rng=Xoshiro(31),gaussian=false)
    @test sum(abs2,a) ≈ 2*0.0001*0.1^2*length(a)
    @test random_sea(p,0.001;rng=Xoshiro(43)) == random_sea(p,0.001;rng=Xoshiro(43))
    I = [(i,j) for i in -2:2 for j in -1:1]
    ix(i,j) = CartesianIndex(mod(i,5)+1,mod(j,3)+1)
    d = p.depth
    σ, ω = tanh(d), sqrt(tanh(d))
    c = (σ+d*(1-σ^2))/(2ω)
    F = (9/σ^2-12+13σ^2-2σ^4)/(16ω^3)
    E = 2ω+c*(1-σ^2)
    function density_response(i,j)
        # The mean is fixed, so this mode restores the spatially uniform level.
        iszero(i) && iszero(j) && return ((1-σ^2)^2/(8ω^3),0.0,0.0)
        x, y = i/10, j/10
        Q = E*x/(4ω^2*((d-c^2)*x^2+d*y^2))
        return (-E*x*Q/(2ω), Q, -c*x*Q-(1-σ^2)/(4ω^2))
    end
    rate, direct = similar(a),zero(a)
    WaveEnvelopes.interaction_term(p)(rate,a,0.0)
    for (i,j) in I, (r,s) in I, (m,n) in I
        l,t = r+m-i,s+n-j
        abs(l) <= 2 && abs(t) <= 1 || continue
        R = first(density_response(r-i,s-j))
        direct[ix(l,t)] -= im*(F+R)*conj(a[ix(i,j)])*a[ix(r,s)]*a[ix(m,n)]
    end
    @test norm(rate-direct) < 1e-13norm(direct)
    # The centred difference at two scales differentiates this quartic
    # exactly in real arithmetic, including the nonlocal part.
    b = random_sea(p,0.001;rng=Xoshiro(42))
    product = WaveEnvelopes.interaction_term(p)
    function quartic(z)
        u = similar(z)
        product(u,z,0.0)
        return -imag(dot(z,u))/2
    end
    ΔH(h) = quartic(a+h*b)-quartic(a-h*b)
    @test (8ΔH(0.5)-ΔH(1))/6 ≈ 2real(dot(b,im*direct)) rtol=2e-12
    @test TimeStepper(p,a).method == LawsonVerner(8)
    η, ψ = surface_elevation(p,a),surface_potential(p,a)
    x,y = surface_nodes(p)
    @test abs(sum(η)/length(η)) < 1e-15
    # Extract a single oblique beat, away from both carrier harmonics.
    factor = [cis(-u/10-v/10) for u in x, v in y]
    ρ = sum(abs2.(envelope(p,a)) .* factor)/length(η)
    _,Q,ζ = density_response(1,1)
    @test sum(η .* factor)/length(η) ≈ ζ*ρ
    @test sum(ψ .* factor)/length(η) ≈ im*Q*ρ

    a₀ = copy(a)
    before = conserved_quantities(p,a)
    evolve!(a,p,2;step=0.25)
    after = conserved_quantities(p,a)
    @test before.action ≈ after.action rtol=1e-12
    @test before.energy ≈ after.energy rtol=1e-12
    @test norm(collect(before.momentum) - collect(after.momentum)) < 1e-16
    reverse_flow!(a,p)
    evolve!(a,p,2;step=0.25)
    @test norm(reverse_flow!(a,p)-a₀) < 1e-12norm(a₀)
    driven = DaveyStewartson(;args...,growth=(x,y)->x^2,damping=0.2,noise=0.01)
    @test !BaseW.capabilities(driven).time_reversible
    @test_throws ArgumentError reverse_flow!(a,driven)
    @test_throws ArgumentError evolve!(a,driven,0.1)
    @test all(isfinite,evolve!(a,driven,0.1;step=0.1,rng=Xoshiro(5)).restart.state)
    @test_throws BaseW.RegimeValidityError evolve!(coefficients(p,0.36),p,0.01)
    @test_throws BaseW.RegimeValidityError model(0.49)
    @test_logs (:warn,r"gentle waves") model(0.75)
    @test_throws BaseW.RegimeValidityError DaveyStewartson(;args...,surface_tension=500)
    @test_logs (:warn,r"WiltonRipple") DaveyStewartson(;args...,surface_tension=495,regime_check=:warn)
    @test_throws BaseW.RegimeValidityError DaveyStewartson(;args...,depth=2,surface_tension=900)
    @test_throws ArgumentError DaveyStewartson(;args...,points=(48,6))
    @test_throws ArgumentError DaveyStewartson(;args...,dispersion=3)
    @test_throws ArgumentError DaveyStewartson(;args...,modes=(3,4))
    @test_throws ArgumentError DaveyStewartson(;args...,density=0)
    @test_throws ArgumentError DaveyStewartson(;args...,surface_tension=-1)
    @test_throws ArgumentError DaveyStewartson(;args...,waves=0)
    @test_throws ArgumentError DaveyStewartson(;args...,length=(0,1))
    @test_throws DimensionMismatch coefficients(p,ones(3,5))
    @test_throws ArgumentError envelope(p,ones(3,5))
end

@testset "Oblique capillary waves at finite depth" begin
    # Evaluate the reduced system of Djordjevic and Redekopp (1977),
    # Eqs. (2.15)–(2.17), in their potential units before converting to
    # elevation. Their auxiliary variable is a shifted current, whereas
    # the physical potential has one derivative in the forcing.
    for B in (0.08,0.65), d in (1.2,2.7)
        p = DaveyStewartson(length=(20π,10π),waves=10,modes=(7,5),depth=d,
                             gravity=1,surface_tension=1000B)
        s = tanh(d)
        r = 1-s^2
        cp = sqrt((1+B)*s)
        c = ((1+3B)*s+(1+B)*d*r)/(2cp)
        gap = d-c^2
        local_term = (r*(9-s^2)+B*(3-s^2)*(7-s^2))/(s^2-B*(3-s^2)) +
                     8s^2 - 3s^2*B/(1+B)
        ν = (local_term - 8c^2/(gap*(1+B)) *
             ((cp/c)^2 + cp/c*r*(1+B) + d*r^2*(1+B)^2/(4c^2)))/(4cp)
        ν₁ = (cp/c + r*(1+B)/2)/cp
        κ = d*c*(2cp + c*r*(1+B))/(gap*(1+B))
        for (x,y) in ((0.1,0.0),(0.0,0.2),(0.1,0.2),(-0.2,0.2))
            current = κ*y^2/(gap*x^2+d*y^2)
            reference = (ν + ν₁*current)*((1+B)/(2cp))^2
            response = last(WaveEnvelopes.packet_response(p.carrier,p.gravity,x,y))
            @test response ≈ reference rtol=5e-14
        end
    end
end
