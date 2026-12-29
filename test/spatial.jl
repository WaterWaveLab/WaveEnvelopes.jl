# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

using DoubleFloats, GenericFFT

@testset "Inverse dispersion and fetch units" begin
    for T in (Float32,Float64,Double64,BigFloat)
        g = T(981)/100
        @test solve_wavenumber(T(2),Inf,g) == 4/g
        @test iszero(solve_wavenumber(zero(T),T(10),g))
        for k in (T(1)/100000,T(1)/5,T(2),T(100))
            d = T(3)
            ω = sqrt(g*k*tanh(k*d))
            q = solve_wavenumber(ω,d,g)
            @test typeof(q) == T
            @test abs(q/k - 1) < 16eps(T)
            @test abs(g*q*tanh(q*d)/ω^2 - 1) < 16eps(T)
        end
        for d in (T(2),T(Inf))
            P = 16T(π)
            p = SpatialDysthe(period=P,waves=8,modes=5,depth=d,gravity=1)
            z = SpatialZakharov(period=P,modes=6:10,depth=d,gravity=1)
            @test p.k == z.k
            @test p.ω == z.ω
            @test eltype(surface_nodes(p)) == T
            @test surface_nodes(p) == surface_nodes(z)
            @test BaseW.domain(z).lengths == (P,)
            @test BaseW.surface_representation(p) isa BaseW.EnvelopeSurface
            @test BaseW.capabilities(z).conserves_momentum
            @test BaseW.capabilities(p).time_reversible
            @test p == deepcopy(p) && hash(p) == hash(deepcopy(p))
            @test z == deepcopy(z) && hash(z) == hash(deepcopy(z))
            @test occursin("SpatialDysthe",sprint(show,p))
            @test occursin("SpatialZakharov",sprint(show,z))
            # The same Stokes wave fixes all factors of two and c_g.
            k, c = z.k[3], z.speed[3]
            σ = tanh(k*d)
            A = T(1)/32
            S = k^3*(9σ^4-10σ^2+9)/(8σ^3)
            H = k*(3-σ^2)/(4σ^3)
            phase = k-S*A^2/(2c)
            @test BaseW.wavenumber(p,1,A) ≈ phase
            @test frequency(p,A) ≈ frequency(z,1,A)
            @test frequency(z,1,A) ≈ phase
            t = surface_nodes(p)
            a = coefficients(p,A)
            b = coefficients(z,t -> A*cos(t))
            @test a ≈ coefficients(p,A .* cos.(t))
            @test b ≈ coefficients(z,A .* cis.(-t))
            @test a[3] ≈ A*sqrt(c)
            @test b[3] ≈ A*sqrt(c/2)
            @test maximum(abs,envelope(p,a) .- A) < 128eps(T)
            @test maximum(abs,envelope(z,b) .- A .* cis.(-t)) < 128eps(T)
            @test steepness(p,a) ≈ k*A
            @test steepness(z,b) ≈ k*A
            η = A .* cos.(t) .+ H*A^2 .* cos.(2t)
            @test maximum(abs,surface_elevation(p,a) .- η) < 128eps(T)
            @test maximum(abs,surface_elevation(z,b) .- η) < 128eps(T)
            @test conserved_quantities(z,b).action_flux ≈ c*A^2/2
            @test conserved_quantities(p,a).momentum_flux ≈ c*A^2
            h = T(1)/1024
            for (problem,state) in ((p,a),(z,b))
                before = copy(state)
                @test eltype(state) == Complex{T}
                evolve!(state,problem,2h;step=h)
                @test norm(state .- before .* cis(2h*phase)) < 512eps(T) + h^9
                @test BaseW.energy(problem,state) isa T
                @test BaseW.momentum(problem,state) isa T
                @test sideband_growth(problem,one(T),A,A) isa T
            end
        end
    end
    for args in ((0,-1,1),(-1,1,1),(Inf,1,1),(1,NaN,1),(1,1,0))
        @test_throws ArgumentError solve_wavenumber(args...)
    end
end

@testset "Frequency series and spatial instability" begin
    args = (period=40π,waves=20,modes=7,gravity=1)
    for degree in (2,3,4,8,12,20)
        p = SpatialDysthe(;args...,depth=2,dispersion=degree)
        @test length(p.series) == degree+1
        q = 1.01
        k = frequency(p,q,0)
        @test abs(k*tanh(2k)-q^2) < 20*0.01^(degree+1) + 1e-14
        deep = SpatialDysthe(;args...,dispersion=degree)
        @test deep.k ≈ deep.ω.^2
    end
    # In deep water the maximum cubic growth is k³ A² at unit carrier.
    p = SpatialDysthe(;args...,order=3)
    @test p.dispersion == 2
    @test sideband_growth(p,1,0.1,0.1) ≈ 0.01
    @test sideband_growth(p,0.1,0.1) ≈ 0.01
    @test sideband_growth(p,1,0.2,0.1) == 0
    @test sideband_growth(p,1,0.0,0.1) == 0
    @test sideband_growth(p,1,1e-12,0.1) ≈ sqrt(2)*1e-13
    @test sideband_growth(SpatialDysthe(;args...,depth=1.0,order=3),1,0.01,0.1) == 0
    for form in (:hamiltonian,:elevation)
        p4 = SpatialDysthe(;args...,form)
        @test p4.dispersion === :exact
        # The derivative coefficients are (6,0) in the fourth-order
        # gauge form and (8,2) in the elevation form.
        scale = form == :hamiltonian ? 0.5 : 1.0
        @test first(p4.band.slope)*scale ≈ (form == :hamiltonian ? 6 : 8)
        @test first(p4.band.shift)*scale ≈ (form == :hamiltonian ? 0 : 2)
        @test WaveEnvelopes.fetch_mean(p4.band,0.1)*scale ≈ -0.1
        @test frequency(p4,1.05,0.1) ≈ 1.05^2 - (1+6*0.05)*0.1^2
    end
    z = SpatialZakharov(period=40π,modes=17:23,gravity=1)
    @test sideband_growth(z,1,0.01,0.1) > 0
    @test sideband_growth(z,1,1,0.1) == 0
    @test all(M -> M == transpose(M),z.sums)
    @test_throws ArgumentError SpatialDysthe(;args...,order=2)
    @test_throws ArgumentError SpatialDysthe(;args...,dispersion=21)
    @test_throws ArgumentError SpatialDysthe(;args...,form=:invalid)
    @test_throws ArgumentError SpatialDysthe(;args...,modes=4)
    @test_throws ArgumentError SpatialDysthe(;args...,modes=41)
    @test_throws ArgumentError SpatialZakharov(period=4,modes=0:3)
    @test_throws ArgumentError SpatialZakharov(period=4,modes=3,points=8)
    @test_throws ArgumentError SpatialZakharov(period=4,modes=3,damping=-1)
    @test_throws ArgumentError coefficients(p,1.0im;signal=:real)
    @test_throws DimensionMismatch coefficients(z,[0.0])
    @test_throws BaseW.RegimeValidityError SpatialDysthe(;args...,depth=0.1)
    @test_throws BaseW.RegimeValidityError evolve!(coefficients(p,0.4),p,0.1)
end

@testset "Spatial products, symmetries and fluxes" begin
    for d in (2.0,Inf)
        args = (period=40π,waves=20,modes=7,gravity=1,depth=d)
        for p in (SpatialDysthe(;args...),SpatialDysthe(;args...,form=:elevation),
                  SpatialDysthe(;args...,order=3),SpatialZakharov(period=40π,modes=17:23,gravity=1,depth=d))
            a = random_sea(p,0.002;rng=Xoshiro(19),gaussian=false)
            @test sum(abs2,envelope(p,a))/p.points ≈ 2*0.002*0.05*7
            @test random_sea(p,x -> 1;rng=Xoshiro(7)) == random_sea(p,1;rng=Xoshiro(7))
            b = copy(a)
            # All frequency-conserving triples, with no cyclic wrap.
            direct, du = zero(a), similar(a)
            for i in eachindex(a), j in eachindex(a), l in eachindex(a)
                n = i+j-l
                n in eachindex(a) || continue
                Λ = WaveEnvelopes.fetch_strength(p,p.ω[i],p.ω[j],p.ω[l],p.ω[n])
                direct[i] += Λ*conj(a[j])*a[l]*a[n]
            end
            WaveEnvelopes.interaction_term(p)(du,a,0.0)
            @test norm(du .+ im .* direct) < 5e-13norm(direct)
            @test abs(real(dot(a,du))) < 1e-13norm(a)*norm(du)
            q = conserved_quantities(p,a)
            evolve!(b,p,(0,4);step=0.25)
            r = conserved_quantities(p,b)
            @test r.action_flux ≈ q.action_flux rtol=5e-13
            if p isa SpatialDysthe && p.form == :elevation
                @test keys(q) == (:action_flux,)
                @test_throws ArgumentError BaseW.energy(p,a)
                @test !BaseW.capabilities(p).conserves_energy
            else
                @test r.momentum_flux ≈ q.momentum_flux rtol=5e-13
                @test r.energy_flux ≈ q.energy_flux rtol=5e-13
                @test q.energy_flux ≈ sum(p.k .* abs2.(a)) - real(dot(a,direct))/2
            end
            reverse_flow!(b,p)
            evolve!(b,p,4;step=0.25)
            @test norm(reverse_flow!(b,p)-a) < 1e-12norm(a)
        end
    end
    p = SpatialDysthe(period=40π,waves=20,modes=5,gravity=1,damping=0.2)
    a = coefficients(p,0.01)
    @test_throws ArgumentError reverse_flow!(a,p)
    evolve!(a,p,2;step=0.1)
    @test maximum(abs,envelope(p,a)) ≈ 0.01exp(-0.4) rtol=1e-10
    # The difference wave of two unequal deep-water frequencies has
    # coefficient −|k₁−k₂| A₁ A₂/2 in the real cosine convention.
    z = SpatialZakharov(period=20π,modes=10:11,gravity=1)
    b = coefficients(z,t -> 0.02cis(-t) + 0.03cis(-1.1t))
    t = surface_nodes(z)
    beat = 2sum(surface_elevation(z,b) .* cos.(0.1t))/z.points
    @test beat ≈ -(1.1^2-1)*0.02*0.03/2
end

@testset "Fluxes after one hundred metres" begin
    for p in (SpatialDysthe(period=40π,waves=20,modes=9,gravity=1),
              SpatialZakharov(period=40π,modes=16:24,gravity=1))
        a = random_sea(p,0.01;rng=Xoshiro(43),gaussian=false)
        @test TimeStepper(p,a).method == LawsonVerner(8)
        resumed, full = copy(a), copy(a)
        pause = evolve!(resumed,p,1;step=0.125,stop_after=3).restart
        @test evolve!(resumed,p,pause).time == 1
        evolve!(full,p,1;step=0.125)
        @test full == resumed
        before = conserved_quantities(p,a)
        evolve!(a,p,100)
        after = conserved_quantities(p,a)
        for (u,v) in zip(before,after)
            @test abs(v/u-1) < 128eps(Float64)
        end
    end
end
