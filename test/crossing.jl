# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

using GenericFFT, DoubleFloats

@testset "Two bands in metres" begin
    for T in (Float32,Float64,Double64,BigFloat)
        L = 16T(π)
        p = CrossingSeas(length=L, waves=8, modes=5, angle=T(π), gravity=1, points=64)
        @test p isa BaseW.AbstractWaveProblem{1,T}
        @test p.ξ ≈ T(1)/2
        @test p.ζ ≈ -p.ξ
        @test p.bound[2] == 0
        @test p.bound[3] ≈ one(T)
        a = coefficients(p,T(1)/16,T(1)/32)
        @test a isa Matrix{Complex{T}} && size(a) == (5,2)
        @test first(surface_elevation(p,a)) ≈ T(3)/32 + (T(3)/32)^2/2
        f = frequency(p,(T(1)/16,T(1)/32))
        h = T(1)/64
        evolve!(a,p,2h; step=h)
        @test a[3,1] ≈ cis(-2h*f[1])/16 rtol=512eps(T)+h^9
        @test a[3,2] ≈ cis(-2h*f[2])/32 rtol=512eps(T)+h^9
        @test sideband_growth(p,T(1)/8,(T(1)/10,T(1)/10)) > 0
        # Equal groups reduce to the symmetric and antisymmetric scalar pairs.
        r = CrossingSeas(length=L,waves=8,modes=5,angle=T(π)/3,gravity=1)
        h₀ = T(1)/10^8
        d = -h₀^2/32
        @test sideband_growth(r,h₀,(T(1)/10,T(1)/10)) ≈ sqrt(-d*(d+(r.ξ+2r.ζ)/50)) rtol=256eps(T)

        q = CrossingSeas(length=(L,L), waves=8, modes=(5,3), angle=T(π)/3, order=4,
                         points=(64,64), gravity=1)
        @test q isa BaseW.AbstractWaveProblem{2,T}
        A(x,y) = (1+cis(x/4-y/8)/3)/T(32)
        B(x,y) = (1-cis(x/8+y/8)/5)/T(40)
        b = coefficients(q,A,B)
        @test size(b) == (5,3,2)
        @test eltype(b) == Complex{T}
        x,y = surface_nodes(q)
        @test first(envelope(q,b)) ≈ A.(x,permutedims(y)) rtol=1024eps(T)
        @test size(surface_elevation(q,b)) == (64,64)
        @test BaseW.capabilities(q).conserves_energy
        @test BaseW.domain(q).sizes == (64,64)
        @test deepcopy(q) == q
        @test sideband_growth(q,(T(1)/10,T(1)/25),(T(1)/10,T(1)/12)) isa T
        z = copy(b)
        I = conserved_quantities(q,b)
        s = TimeStepper(q,b)
        step!(b,s,h)
        J = conserved_quantities(q,b)
        for name in (:action_A,:action_B,:action,:energy)
            @test I[name] ≈ J[name] rtol=2048eps(T)+h^9
        end
        @test collect(I.momentum) ≈ collect(J.momentum) rtol=2048eps(T)+h^9
        reverse_flow!(b,q)
        evolve!(b,q,h; step=h)
        @test reverse_flow!(b,q) ≈ z rtol=4096eps(T)+h^9
    end
end

@testset "Crossing angle, second harmonics and finite depth" begin
    base = (length=20π, waves=10, modes=7, gravity=1)
    for θ in (π/4,π/2,2π/3,π)
        p = CrossingSeas(; base..., angle=θ)
        k,l = cos(θ/2),sin(θ/2)
        # The two components of the carrier in equation (17) of Onorato et al.
        ζ = (k^5-k^3*l^2-3k*l^4-2k^4+2k^2*l^2+2l^4)/(2*(k-2))
        @test p.ζ ≈ ζ
        @test p.bound[3] ≈ l^2
        @test p.ζ ≈ interaction([k,l],[k,-l],[k,l]; gravity=1)/2 atol=3e-15
    end
    p = CrossingSeas(; base..., angle=2atan(inv(sqrt(2))))
    @test p.ζ > 0
    @test abs(p.linear.ω[5,1]+p.linear.ω[3,1]-2p.ω) < 1e-15
    p = CrossingSeas(; base..., angle=π, depth=2)
    a = coefficients(p,x -> 0.04+0.02cis(0.2x),x -> 0.02-0.01cis(-0.1x))
    I = conserved_quantities(p,a)
    evolve!(a,p,1; step=0.1)
    @test collect(values(conserved_quantities(p,a))) ≈ collect(values(I)) rtol=1e-13
    @test_throws ArgumentError CrossingSeas(; base..., angle=0)
    @test_throws BaseW.RegimeValidityError CrossingSeas(; base..., angle=1,depth=2,order=4)
    @test_throws ArgumentError CrossingSeas(; base..., angle=1,modes=6)
    forced = CrossingSeas(; base...,angle=π,noise=0.001)
    @test_throws ArgumentError reverse_flow!(a,forced)
    @test_throws ArgumentError evolve!(a,forced,1)
    evolve!(a,forced,0.1;step=0.05)
    @test all(isfinite,a)
end

@testset "Sideband quartic against the flow" begin
    # Differentiate the four Fourier equations independently by symmetric
    # perturbations of each neighbouring mode. Extrapolation cancels the cubic.
    for (order,d,θ) in ((3,Inf,π/3),(4,Inf,π/3),(3,3.0,π/4))
        p = CrossingSeas(length=(20π,50π),waves=10,modes=(5,5),angle=θ,order=order,gravity=1)
        A = (0.12,0.08)
        Ω = frequency(p,A)
        center = zeros(ComplexF64,5,5,2)
        center[3,3,:] .= A
        N = WaveEnvelopes.interaction_term(p)
        extract(b) = [b[4,4,1],b[4,4,2],conj(b[2,2,1]),conj(b[2,2,2])]
        function perturbed(j,δ)
            b = copy(center)
            n = j <= 2 ? 4 : 2
            b[n,n,mod1(j,2)] = δ
            db = similar(b)
            N(db,b,0)
            db .-= im .* (p.linear.ω .- reshape(collect(Ω),1,1,2)) .* b
            return im .* extract(db)
        end
        slope(j,h) = (perturbed(j,h)-perturbed(j,-h))/(2h)
        M = hcat([(4slope(j,0.005)-slope(j,0.01))/3 for j in 1:4]...)
        E = eigen(M)
        rate = sideband_growth(p,(0.1,0.04),A)
        @test rate ≈ maximum(imag,E.values) atol=2e-14
        if rate > 1e-5
            v = E.vectors[:,argmax(imag.(E.values))]
            a = copy(center)
            a[4,4,:] .= 1e-6 .* v[1:2]
            a[2,2,:] .= 1e-6 .* conj.(v[3:4])
            evolve!(a,p,20; step=0.25)
            @test log(norm(extract(a))/1e-6)/20 ≈ rate atol=1e-10
        end
    end
end
