# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

# The independent Galerkin sum omits, without wrapping, every discarded mode.
for β in (-1,0,1), n in (7,9,15)
    p = MajdaMcLaughlinTabak(; points=n, length=4π, α=1.25, β, λ=-2)
    a = randn(Xoshiro(123),ComplexF64,n)
    u = envelope(p,a)
    @test coefficients(p,u) ≈ a
    @test coefficients(p,x -> cis(x)) ≈ coefficients(p,cis.(surface_nodes(p)))
    K = n÷2
    loc(j) = mod(j,n)+1
    s(j) = iszero(j) && !iszero(β) ? 0.0 : abs(j/2)^(-β/4)
    φ(j) = s(j)*a[loc(j)]
    expected = zero(a)
    for i in -K:K, j in -K:K, l in -K:K
        k = i-j+l
        abs(k) <= K || continue
        expected[loc(k)] += 2im*s(k)*φ(i)*conj(φ(j))*φ(l)
    end
    N = similar(a)
    WaveEnvelopes.problem(p).nonlinear!(N,a,0)
    @test norm(N-expected) <= 50eps()*norm(expected)
    q = conserved_quantities(p,a)
    @test q.action ≈ sum(abs2,u)/n
    @test q.momentum ≈ sum(j/2*abs2(a[loc(j)]) for j in -K:K)
    @test q.energy ≈ sum(abs(j/2)^1.25*abs2(a[loc(j)]) for j in -K:K) + real(im*dot(a,expected))/2
    @test BaseW.energy(p,a) == q.energy
    @test BaseW.momentum(p,a) == q.momentum
    @test BaseW.domain(p).sizes == (n,)
    @test BaseW.horizontal_dimension(p) == 1
    @test BaseW.surface_representation(p) isa BaseW.EnvelopeSurface
    @test iszero(β) || iszero(N[1])
end

let p = CubicSchroedinger(points=9), a = ones(ComplexF64,9)
    for (key,value) in ((:points,8),(:points,1),(:points,9.5),(:length,0),(:length,Inf),
                        (:α,0),(:α,NaN),(:β,-Inf),(:λ,im),(:c,Inf),(:β,-1e6),
                        (:growth,-1),(:damping,k->-abs(k)),(:noise,NaN),(:noise,:unknown))
        @test_throws ArgumentError MajdaMcLaughlinTabak(; points=9, NamedTuple{(key,)}((value,))...)
    end
    @test_throws DimensionMismatch CubicSchroedinger(points=9,growth=ones(4))
    @test_throws DimensionMismatch coefficients(p,a[1:4])
    @test_throws ArgumentError coefficients(p,x->NaN)
    @test_throws ArgumentError budget(p,real.(a))
    @test_throws ArgumentError envelope(p,ComplexF32.(a))
    @test_throws ArgumentError conserved_quantities(p,a[1:7])
    @test_throws ArgumentError evolve!(a,p,:tomorrow)
    @test_throws ArgumentError TimeStepper(p,fill(complex(Inf),9))
    @test_throws ArgumentError frequency(p,Inf,1)
    @test_throws ArgumentError sideband_growth(p,0,1,1im)
    q = CubicSchroedinger(points=9,noise=1)
    @test_throws ArgumentError reverse_flow!(a,q)
    @test_throws ArgumentError evolve!(a,q,1)
    @test_throws ArgumentError evolve!(a,q,1; step=-1)
end

# Check the remedy stated in every diagnostic.
let m = MajdaMcLaughlinTabak, p = m(points=7), a = zeros(ComplexF64,7)
    @test_throws "odd number of points" m(points=2)
    @test_throws "positive period length" m(points=7,length=0)
    @test_throws "positive dispersion exponent" m(points=7,α=-1)
    @test_throws "finite real β" m(points=7,β=NaN)
    @test_throws "use higher precision" m(points=7,β=-10000)
    @test_throws "give 7 in grid order" m(points=7,noise=[1])
    @test_throws "function, a number or a vector" m(points=7,damping=:invalid)
    @test_throws "nonnegative damping and growth" m(points=7,growth=-1)
    @test_throws "finite complex envelope" coefficients(p,x->Inf)
    @test_throws "using coefficients" envelope(p,ones(7))
    @test_throws "supply finite coefficients" conserved_quantities(p,fill(complex(NaN),7))
    @test_throws "a pair of times" evolve!(a,p,"day")
    @test_throws "give a positive step" evolve!(a,m(points=7,noise=0.1),1)
    @test_throws "zero" reverse_flow!(a,m(points=7,damping=1))
    @test_throws "without damping and noise" evolve!(a,m(points=7,damping=1),1;method=Relaxation(LawsonDP54()))
    @test_throws "without damping and noise" TimeStepper(m(points=7,noise=0.1),a;method=Relaxation(LawsonDP54()))
    if !applicable(WaveEnvelopes.plan_fft!, Complex{BigFloat}[], 1:1)      # another group may have loaded it
        q, b = m(points=7,length=2big(π)), zeros(Complex{BigFloat},7)
        @test_throws "load GenericFFT" coefficients(q,cis)
        @test_throws "load GenericFFT" envelope(q,b)
        @test_throws "load GenericFFT" conserved_quantities(q,b)
    end
end
