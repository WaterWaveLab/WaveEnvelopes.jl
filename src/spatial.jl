# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

"""
    solve_wavenumber(ω, d, g)

Return the nonnegative wavenumber in rad/m for angular frequency `ω` in
rad/s, depth `d` in metres and gravity `g` in m/s². The gravity wave
dispersion relation of [Davey and Stewartson (1974)](@cite:Davey1974),
Eq. (2.2), is monotone. A bracketed Newton iteration finds its unique root.
The type of a floating frequency sets the precision.

```jldoctest
julia> using WaveEnvelopes

julia> k = solve_wavenumber(2.0, 3, 9.81);

julia> 9.81k*tanh(3k) ≈ 4
true
```
"""
function solve_wavenumber(ω::Real, d::Real, g::Real)
    T = ω isa AbstractFloat ? typeof(ω) : float(promote_type(typeof(ω),typeof(d),typeof(g)))
    u, h, a = T(ω), T(d), T(g)
    isfinite(u) && u >= 0 && h > 0 && isfinite(a) && a > 0 ||
        throw(ArgumentError("give a nonnegative finite frequency, a positive depth or Inf and positive finite gravity"))
    iszero(u) && return zero(T)
    k = u^2/a
    # The scaled bisection in WaterWaveBase also handles extreme exponents.
    (isfinite(k) && k >= floatmin(T)) || return T(wavenumber(u,h,a))
    isinf(h) && return k
    z = k*h
    (!isfinite(z) || z > precision(T)) && return k
    z >= floatmin(T) || return T(wavenumber(u,h,a))
    lo = max(z,sqrt(z))
    hi = 2lo
    x = lo
    for _ in 1:precision(T)+4
        t = tanh(x)
        r = x*t - z
        abs(r) <= 2eps(T)*z && return x/h
        r > 0 ? (hi = x) : (lo = x)
        y = x - r/(t + x*(1-t^2))
        y == x && return x/h
        x = lo < y < hi ? y : (lo+hi)/2
    end
    return T(wavenumber(u,h,a))
end

# Revert the series ω(k₀ + q) − ω₀ by equating powers of the frequency
# offset. The jth row of powers stores the coefficients of q(Ω)^j.
function inverse_dispersion(k::T, d, g, order) where T
    order === :exact && return T[]
    z = zeros(T,order+1)
    z[1] = k
    if isinf(d)
        z[2], z[3] = 2sqrt(k/g), inv(g)
        return z
    end
    f = dispersion_series(k,d,g,order)
    powers = zeros(T,order,order)
    z[2] = powers[1,1] = inv(f[2])
    for n in 2:order
        for j in 2:n
            powers[j,n] = sum(i -> powers[j-1,n-i]*z[i+1], 1:n-j+1)
        end
        z[n+1] = powers[1,n] = -sum(j -> f[j+1]*powers[j,n], 2:n)/f[2]
    end
    return z
end

abstract type FetchWaves{T<:AbstractFloat} <: AbstractWaveProblem{1,T} end

# The nonlinear coefficient at zero difference, the coefficient of its
# frequency derivative and the correction for a free elevation amplitude
# are distinct from their limits at nonzero difference on a periodic tank.
struct FetchBand{T}
    s::Narrow{T}
    scale::T
    factor::T
    slope::NTuple{2,T}
    shift::NTuple{2,T}
end

function fetch_band(k::T, d, g, order, form) where T
    s = Narrow(k,d,g,order,false)
    ω = free_frequency(k,d,g)
    c, dc = s.speed
    S, dS = s.stokes
    scale = form == :hamiltonian ? sqrt(c) : one(T)
    factor = g/(2ω*c*scale^2)
    zeroes = (zero(T),zero(T))
    order == 3 && return FetchBand(s,scale,factor,zeroes,zeroes)
    E, dE = s.drive
    l, dl = s.slope
    gap = g*d-c^2
    R = S - g*E^2/gap - l^2/g
    dR = dS - 2(g*E*dE/gap + g*(E/gap)^2*c*dc + l*dl/g)
    # Differentiate the physical elevation coefficient g S/(2ω c) before
    # changing the amplitude unit to √c. The gauge removes the term in
    # the derivative of the conjugate field in the Hamiltonian equation.
    derivative(X,dX) = factor*(dX/c - X*(inv(ω)+dc/c^2))
    shift = form == :elevation ? (factor*(inv(ω)-dc/c^2)) .* (S,R) : zeroes
    slope = (derivative(S,dS),derivative(R,dR)) .+ shift
    return FetchBand(s,scale,factor,slope,shift)
end

function fetch_mean(b, Ω)
    s = b.s
    iszero(Ω) && return zero(Ω)
    m = abs(Ω)/first(s.speed)
    # The fourth-order deep-water response is −κ² |m|/2 per pairing.
    return b.factor*first(long_waves(s,m))
end

struct SpatialDysthe{T<:AbstractFloat} <: FetchWaves{T}
    period::T
    waves::Int
    modes::UnitRange{Int}
    points::Int
    depth::T
    gravity::T
    order::Int
    form::Symbol
    dispersion::Union{Symbol,Int}
    regime_check::Symbol
    ω::Vector{T}
    k::Vector{T}
    damping::Vector{T}
    series::Vector{T}
    band::FetchBand{T}
end

struct SpatialZakharov{T<:AbstractFloat} <: FetchWaves{T}
    period::T
    waves::Int
    modes::UnitRange{Int}
    points::Int
    depth::T
    gravity::T
    regime_check::Symbol
    ω::Vector{T}
    k::Vector{T}
    damping::Vector{T}
    speed::Vector{T}
    sums::Vector{Matrix{T}}
end

function fetch_parameters(period, depth, gravity, regime_check)
    period isa Real && isfinite(period) && period > 0 ||
        throw(ArgumentError("give a finite positive period in seconds"))
    P, g = water(period,gravity)
    depth isa Real && oftype(P,depth) > 0 || throw(ArgumentError("give a positive depth or Inf"))
    return P, oftype(P,depth), g, checked(regime_check)
end
function fetch_modes(waves,modes,order)
    waves isa Integer && 1 <= waves <= typemax(Int)÷16 ||
        throw(ArgumentError("give a positive integer number of carrier periods"))
    modes isa Integer && isodd(modes) && 3 <= modes < 2waves ||
        throw(ArgumentError("give an odd number of modes from 3 to $(2waves-1)"))
    order isa Integer && order in (3,4) || throw(ArgumentError("give order = 3 or 4"))
    half = Int(modes)÷2
    return Int(waves)-half:Int(waves)+half
end

function fetch_dispersion(ω,ω₀,d,g,series)
    isempty(series) && return solve_wavenumber(ω,d,g)
    return evalpoly(ω-ω₀,series)
end

"""
    SpatialDysthe(; period, waves, modes, depth=Inf, order=4, form=:hamiltonian,
                    dispersion=nothing, gravity=nothing, damping=0, points=nothing,
                    regime_check=:strict)

Propagate a group in metres of fetch over a periodic record of `period` seconds.
The odd number of modes is centred on `waves` carrier cycles. The time factor
is `exp(−iωt)` and the linear phase advances by `k(ω)x`. The returned envelope
removes only the carrier time factor. Supply damping per metre.

Use `order=3` for the cubic equation or `order=4` for the first bandwidth
correction and the induced flow. The default dispersion is quadratic for
order three and exact for order four. An integer from 2 through 20 selects
the degree of the inverse dispersion series.

The elevation form uses [Kit and Shemer (2002)](@cite:Kit2002), Eq. (2.10a),
with the time direction of [Lo and Mei (1985)](@cite:Lo1985), Eq. (2.5).
The Hamiltonian form retains fourth order in the gauge equation of
[Fedele and Dutykh (2011)](@cite:Fedele2012d), Eqs. (8)–(10).
The Hamiltonian state stores `√c_g A_j` with the carrier group speed.
The elevation state stores the coefficients `A_j` in metres.
At finite depth the extension uses the regular and induced parts of the
kernel of [Gramstad and Trulsen (2011)](@cite:Gramstad2011), section 4, expanded
in frequency, with zero background current and fixed mean water level.

```jldoctest
julia> using WaveEnvelopes

julia> p = SpatialDysthe(period=40, waves=10, modes=5);

julia> a = coefficients(p, 0.1);

julia> evolve!(a,p,1.0);

julia> maximum(abs,envelope(p,a)) ≈ 0.1
true
```
"""
function SpatialDysthe(; period, waves, modes, depth=Inf, order=4, form=:hamiltonian, dispersion=nothing,
                         gravity=nothing, damping=0, points=nothing, regime_check=:strict)
    P, d, g, mode = fetch_parameters(period,depth,gravity,regime_check)
    T = typeof(P)
    j = fetch_modes(waves,modes,order)
    form in (:hamiltonian,:elevation) || throw(ArgumentError("give form = :hamiltonian or :elevation"))
    n = something(dispersion,order == 3 ? 2 : :exact)
    n === :exact || n isa Integer && 2 <= n <= 20 ||
        throw(ArgumentError("give dispersion = :exact or an integer from 2 through 20"))
    n = n === :exact ? n : Int(n)
    ω = wavenumbers(P,j)
    ω₀ = 2T(π)/P*waves
    k₀ = solve_wavenumber(ω₀,d,g)
    checkdepth(k₀*d,mode)
    series = inverse_dispersion(k₀,d,g,n)
    k = [fetch_dispersion(u,ω₀,d,g,series) for u in ω]
    all(x -> isfinite(x) && x > 0,k) || throw(ArgumentError("the dispersion gives invalid wavenumbers, try :exact"))
    b = fetch_band(k₀,d,g,Int(order),form)
    fetch_mean(b,last(ω)-first(ω))
    return SpatialDysthe(P,Int(waves),j,nodes(points,last(j)),d,g,Int(order),form,n,mode,
                         ω,k,rates(damping,ω,:damping),series,b)
end

group_speed(k,d,g) = dispersion_series(k,d,g,1)[2]

# Frequency matching does not impose wavenumber matching. Average the four
# choices of the distinguished leg, as in the symmetry of Krasitskii (3.25).
# Use the four supplied roots throughout, including for very close pairs.
function fetch_kernel(x,y,z,w,d,g)
    if x == z && y == w || x == w && y == z
        return four_waves(x,y,z,w,d,g)
    end
    function symmetric(kernel,a,b,c,e,h,G)
        value(u,v,r,s) = kernel(u,v,r,s,h,G)
        return (value(a,b,c,e) + value(b,a,c,e) + value(c,e,a,b) + value(e,c,a,b))/4
    end
    lo,hi = extrema((x,y,z,w))
    if min(abs(x-z),abs(x-w),abs(y-z),abs(y-w)) < hi/1024 || lo*d < 1/64
        result = setprecision(BigFloat,2precision(x)+64) do
            symmetric(water_energy,BigFloat.((x,y,z,w,d,g))...)
        end
        return oftype(x,result+0)
    end
    return symmetric(four_waves,x,y,z,w,d,g)
end

function fetch_sums(k::Vector{T},speed,d,g) where T
    K, W = length(k), promote_type(T,Float64)
    q, v, h, G = W.(k), W.(speed), W(d), W(g)
    return map(2:2K) do s
        pairs = pairs_of(s,K)
        M = Matrix{T}(undef,length(pairs),length(pairs))
        for (l,j) in enumerate(pairs), i in j:last(pairs)
            r = i-j+l
            Λ = fetch_kernel(q[i],q[s-i],q[j],q[s-j],h,G)
            M[r,l] = M[l,r] = Λ/sqrt(v[i]*v[s-i]*v[j]*v[s-j])
        end
        all(isfinite,M) || throw(ArgumentError("the interaction strengths overflow, use a narrower band or higher precision"))
        M
    end
end

"""
    SpatialZakharov(; period, modes, depth=Inf, gravity=nothing, damping=0,
                      points=nothing, regime_check=:strict)

Advance positive temporal harmonics `modes` of a wavemaker record of `period`
seconds along fetch in metres. Give a range such as `8:18` or the last index
of a band starting at one. The complex elevation amplitude of frequency
`ω` is `√(2ω/(g c_g)) B`, so that `sum(abs2,B)` measures action flux.
A real input record supplies both conjugate harmonics. The reconstruction
separates sum and difference waves as in [Shemer and Dorfman (2008)](@cite:Shemer2008a),
Eqs. (11)–(16).

The spatial equation follows [Kit and Shemer (2002)](@cite:Kit2002),
Eqs. (2.2)–(2.5). The finite-depth extension symmetrises the four-wave
interaction of [Krasitskii (1994)](@cite:Krasitskii1994), Eq. (3.25),
over the four legs at fixed frequency sum. The individual linear
wavenumbers are exact. Away from wavenumber resonance the continuation
of a temporal interaction kernel is a model choice.

```jldoctest
julia> using WaveEnvelopes

julia> p = SpatialZakharov(period=40, modes=8:12);

julia> a = coefficients(p, t -> 0.1cospi(t/2));

julia> maximum(abs,envelope(p,a)) ≈ 0.1
true
```
"""
function SpatialZakharov(; period, modes, depth=Inf, gravity=nothing, damping=0, points=nothing, regime_check=:strict)
    P, d, g, mode = fetch_parameters(period,depth,gravity,regime_check)
    j = numbers(modes)
    last(j) <= typemax(Int)÷8 || throw(ArgumentError("give smaller frequency indices"))
    (float(length(j))^3/6)*sizeof(P) < Sys.total_memory()/8 ||
        throw(ArgumentError("the four-wave tables are too large for this machine, give fewer modes"))
    ω = wavenumbers(P,j)
    k = [solve_wavenumber(u,d,g) for u in ω]
    v = group_speed.(k,d,g)
    return SpatialZakharov(P,0,j,nodes(points,last(j)),d,g,mode,ω,k,rates(damping,ω,:damping),
                            v,fetch_sums(k,v,d,g))
end


const UniformFetch = Union{SpatialDysthe,SpatialZakharov}
Base.:(==)(p::FetchWaves, r::FetchWaves) = typeof(p) == typeof(r) &&
    all(k -> getfield(p,k) == getfield(r,k), fieldnames(typeof(p)))
# Compare the physical data of the narrow band also for independently
# allocated arbitrary precision numbers.
band_key(b::FetchBand) = (b.s.κ,b.s.depth,b.s.gravity,b.s.order,b.scale,b.factor,b.slope,b.shift)
Base.:(==)(p::FetchBand, r::FetchBand) = typeof(p) == typeof(r) && band_key(p) == band_key(r)
Base.hash(p::FetchBand,h::UInt) = hash(band_key(p),h)
Base.hash(p::FetchWaves, h::UInt) =
    foldl((v,k) -> hash(getfield(p,k),v), fieldnames(typeof(p)); init=hash(nameof(typeof(p)),h))
function Base.show(io::IO, p::UniformFetch)
    print(io, nameof(typeof(p)), " on ", p.period, " s, harmonics ", p.modes, ", depth ",p.depth," m")
end
domain(p::UniformFetch) = PeriodicBoxDomain(p.period,p.points; depth=p.depth,gravity=p.gravity)
surface_representation(::FetchWaves) = EnvelopeSurface()
surface_nodes(p::FetchWaves) = collect((p.period/p.points) .* (0:p.points-1))
carrier(p::FetchWaves{T}) where T = 2T(π)/p.period*p.waves
conservative(p::SpatialDysthe) = p.form == :hamiltonian
conservative(::SpatialZakharov) = true
closed(p::FetchWaves) = all(iszero,p.damping)
function capabilities(p::UniformFetch)
    free = closed(p)
    return SolverCapabilities(horizontal_dimension=1, domain_type=PeriodicBoxDomain, surface=EnvelopeSurface(),
        arbitrary_precision=true, time_reversible=free, conserves_energy=free && conservative(p),
        conserves_momentum=free && conservative(p))
end
function checkstate(p::FetchWaves{T}, a) where T
    a isa AbstractVector{Complex{T}} && axes(a) == axes(p.ω) ||
        throw(ArgumentError("give $(length(p.ω)) Complex{$T} coefficients in increasing frequency order"))
    all(isfinite,a) || throw(ArgumentError("the state has nonfinite entries"))
end

fetch_scale(p::SpatialDysthe) = p.band.scale
fetch_scale(p::SpatialZakharov) = sqrt.(p.gravity .* p.speed ./ (2 .* p.ω))

# A real record that contains more power around the carrier than at baseband
# represents a physical time series. A constant or a slow real modulation
# is an envelope. The signal keyword resolves overlapping frequency bands.
function fetch_coefficients(p::FetchWaves{T}, A, scale, signal) where T
    values = samples(A,surface_nodes(p),:A)
    all(x -> x isa Number && isfinite(Complex{T}(x)),values) ||
        throw(ArgumentError("give finite sample values in metres representable in $T"))
    signal in (:auto,:envelope,:real) || throw(ArgumentError("give signal = :auto, :real or :envelope"))
    transforms(T)
    f = bfft(Complex{T}.(values)) ./ p.points
    band = [f[mod(j-p.waves,p.points)+1] for j in p.modes]
    if signal == :real || signal == :auto && all(x -> x isa Real,values)
        signal == :real && !all(isreal,values) && throw(ArgumentError("a real wavemaker record cannot have an imaginary part"))
        right = f[p.modes .+ 1]
        if signal == :real || iszero(p.waves) || 2sum(abs2,right) > sum(abs2,band)
            band = 2 .* right
        end
    end
    return scale .* band
end

"""
    coefficients(p::SpatialDysthe, A; signal=:auto)
    coefficients(p::SpatialZakharov, A; signal=:auto)

Project a complex envelope or a real wavemaker signal in metres onto
increasing positive frequency indices. The Fourier sign is that of
[Zeng and Trulsen (2012)](@cite:Zeng2012), Eq. (17).
Use `signal=:real` to select the positive frequencies of a real record
or `:envelope` to project offsets from the carrier. The automatic choice
compares their powers for real data. The projection does not remove bound
waves that lie inside the retained band. A Zakharov record has no carrier.

```jldoctest
julia> using WaveEnvelopes

julia> p = SpatialDysthe(period=40, waves=10, modes=5);

julia> coefficients(p, t -> 0.1cospi(t/2); signal=:real) ≈ coefficients(p, 0.1)
true
```
"""
coefficients(p::UniformFetch, A; signal=:auto) = fetch_coefficients(p,A,fetch_scale(p),signal)

function fetch_field(p::FetchWaves{T}, values, waves=p.waves) where T
    transforms(T)
    f = zeros(Complex{T},p.points)
    for (j,z) in zip(p.modes,values)
        f[mod(j-waves,p.points)+1] = z
    end
    return fft(f)
end
envelope(p::UniformFetch,a) = (checkstate(p,a); fetch_field(p,a ./ fetch_scale(p)))
steepness(p::UniformFetch,a) = (checkstate(p,a); maximum(abs,fetch_field(p,p.k .* a ./ fetch_scale(p))))

function fetch_random(p::FetchWaves{T}, F, scale, rng, gaussian) where T
    density = rates(F,p.ω,:spectrum)
    phase() = gaussian ? Complex{T}(randn(rng,ComplexF64)) : cis(2T(π)*T(rand(rng)))
    return scale .* [sqrt(4T(π)/p.period*x)*phase() for x in density]
end
"""
    random_sea(p::SpatialDysthe, S; rng, gaussian=true)
    random_sea(p::SpatialZakharov, S; rng, gaussian=true)
    random_sea(p::ShoalingDysthe, S; x=0, rng, gaussian=true)

Draw a periodic sea from the one-sided elevation variance density `S(ω)`
in m² per rad/s. Each complex wave has mean squared amplitude `2 S Δω`
before flux scaling. Use `gaussian=false` for independent phases with
fixed moduli as in [Zeng and Trulsen (2012)](@cite:Zeng2012), Eq. (18).

```jldoctest
julia> using WaveEnvelopes

julia> p = SpatialDysthe(period=40, waves=10, modes=5);

julia> a = random_sea(p,0.001;gaussian=false);

julia> sum(abs2,envelope(p,a))/p.points ≈ 0.01 * (2π/40)
true
```
"""
random_sea(p::UniformFetch,F; rng=TaskLocalRNG(),gaussian=true) = fetch_random(p,F,fetch_scale(p),rng,gaussian)

function fetch_surface(p::FetchWaves{T}, a, b, level_form) where T
    level_form in (:zeng,:bernoulli) || throw(ArgumentError("give level = :zeng or :bernoulli"))
    checkstate(p,a)
    s = b.s
    k, d, g, c = s.κ, s.depth, s.gravity, first(s.speed)
    σ = tanh(k*d)
    H = k*(3-σ^2)/(4σ^3)
    A = fetch_field(p,a ./ b.scale,0)
    level = bfft(complex.(abs2.(A))) ./ p.points
    level[1] = 0
    J = g/(2free_frequency(k,d,g))
    for j in 1:p.points-1
        m = min(j,p.points-j)
        if m < length(p.modes)
            q = 2T(π)/p.period*m/c
            gap = s.order == 3 ? g*d-c^2 : isinf(d) ? g/q : g*tanh(q*d)/q - c^2
            # The diagnostic in Zeng and Trulsen (16) uses −Φ_t/g.
            # The dynamic surface condition also contains the quadratic head.
            head = level_form == :bernoulli ? first(s.slope)/g : zero(T)
            level[j+1] *= -J*(head + c*first(s.drive)/gap)
        else
            level[j+1] = 0
        end
    end
    return real.(A .+ H .* A.^2 .+ fft(level))
end
"""
    surface_elevation(p::SpatialDysthe, a; level)
    surface_elevation(p::ShoalingDysthe, a; x=0, level)

Reconstruct the wave record in metres with a local second harmonic
and zero period mean. The default at order three is `level=:zeng`,
the potential contribution of [Zeng and Trulsen (2012)](@cite:Zeng2012),
Eqs. (15)–(16). Use `level=:bernoulli` to include the local quadratic
pressure term of [Davey and Stewartson (1974)](@cite:Davey1974),
Eq. (2.13c), the default at order four. The choice changes the diagnostic
only. Both reconstructions agree for a uniform train.

```jldoctest
julia> using WaveEnvelopes

julia> p = SpatialDysthe(period=40, waves=10, modes=5, order=3);

julia> a = coefficients(p,0.01);

julia> surface_elevation(p,a) ≈ surface_elevation(p,a;level=:bernoulli)
true
```
"""
surface_elevation(p::SpatialDysthe,a; level=p.order == 3 ? :zeng : :bernoulli) = fetch_surface(p,a,p.band,level)

# Solve the two linear surface equations forced by each pair. The same
# signed drive as in water.jl gives the sum and the difference harmonics.
function surface_elevation(p::SpatialZakharov{T}, a) where T
    checkstate(p,a)
    transforms(T)
    A = a ./ fetch_scale(p)
    f = zeros(Complex{T},p.points)
    f[p.modes .+ 1] .= A
    g = p.gravity
    for i in eachindex(A), j in 1:i, sign in (-1,1)
        sign == -1 && i == j && continue
        q = p.k[i] + sign*p.k[j]
        G = vertical(q,p.depth)
        t = drive((p.k[i],p.ω[i]),(sign*p.k[j],sign*p.ω[j]),q,G,g)
        H = g*(G*t.y - t.ν*t.x)/((i == j ? 4 : 2)*(g*G - t.ν^2))
        f[1+p.modes[i]+sign*p.modes[j]] += H*A[i]*(sign == 1 ? A[j] : conj(A[j]))
    end
    return real.(fft(f))
end

# In the product grid the lowest retained frequency has index zero.
# The three arrays hold the envelope, its frequency offset and the
# convolution of its intensity with the mean response.
struct FetchProduct{T,F,B}
    spacing::T
    field::Vector{Complex{T}}
    derivative::Vector{Complex{T}}
    response::Vector{Complex{T}}
    weights::Vector{T}
    forward::F
    backward::B
end
function FetchProduct(Δ::T, K) where T
    transforms(T)
    u = zeros(Complex{T},nextpow(2,2K-1))
    return FetchProduct(Δ,u,similar(u),similar(u),zeros(T,length(u)),plan_fft!(u),plan_bfft!(u))
end
function fetch_weights!(work,b,K)
    w = work.weights
    for m in 1:K-1
        w[m+1] = w[end-m+1] = 2fetch_mean(b,m*work.spacing)/length(w)
    end
    return work
end

function fetch_cubic!(du,a,b,w)
    u, v, r = w.field, w.derivative, w.response
    fill!(u,0)
    fill!(v,0)
    M = J = zero(w.spacing)
    centre = length(a)÷2 + 1
    @inbounds for j in eachindex(a)
        Ω = w.spacing*(j-centre)
        u[j] = a[j]
        v[j] = Ω*a[j]
        M += abs2(a[j])
        J += Ω*abs2(a[j])
    end
    mul!(u,w.backward,u)
    mul!(v,w.backward,v)
    @. r = abs2(u)
    mul!(r,w.forward,r)
    r .*= w.weights
    mul!(r,w.backward,r)
    C = b.factor*first(b.s.stokes)
    D₀, D = b.slope
    E₀, E = b.shift
    # The diagonal correction restores zero current for a periodic train.
    α, β = (D₀-D)/2, E₀-E
    @inbounds for j in eachindex(u)
        A, B = u[j], v[j]
        R = abs2(A)
        r[j] = (C*R + real(r[j]) + (α-β)*J)*A + (D*R + α*M)*B - E*A^2*conj(B)
    end
    mul!(r,w.forward,r)
    @inbounds for j in eachindex(a)
        du[j] = r[j]/length(r)
    end
    return du
end

# A symmetric real matrix for each frequency sum acts on pair products.
# Two distinct input waves occur in both orders.
function fetch_cubic!(du,a,p::SpatialZakharov)
    fill!(du,0)
    K = length(a)
    @inbounds for s in 2:2K
        pairs = pairs_of(s,K)
        W = p.sums[s-1]
        for (r,i) in enumerate(pairs)
            z = zero(eltype(a))
            for (l,j) in enumerate(pairs)
                z += W[r,l]*(2j == s ? 1 : 2)*a[j]*a[s-j]
            end
            du[i] += conj(a[s-i])*z
            2i == s || (du[s-i] += conj(a[i])*z)
        end
    end
    return du
end

struct FetchInteraction{P,W}
    model::P
    work::W
end
function interaction_term(p::SpatialDysthe{T}) where T
    K = length(p.ω)
    w = FetchProduct(2T(π)/p.period,K)
    return FetchInteraction(p,fetch_weights!(w,p.band,K))
end
interaction_term(p::SpatialZakharov) = FetchInteraction(p,nothing)
Base.deepcopy_internal(c::FetchInteraction, dict::IdDict) = interaction_term(Base.deepcopy_internal(c.model,dict))
cubic!(du,a,c::FetchInteraction{<:SpatialDysthe}) = fetch_cubic!(du,a,c.model.band,c.work)
cubic!(du,a,c::FetchInteraction{<:SpatialZakharov}) = fetch_cubic!(du,a,c.model)
function (c::FetchInteraction)(du,a,x)
    cubic!(du,a,c)
    du .*= -im
    return nothing
end

function hamiltonian(c::FetchInteraction, a)
    F = cubic!(similar(a),a,c)
    return sum(j -> c.model.k[j]*abs2(a[j]),eachindex(a)) - real(dot(a,F))/2
end
function problem(p::UniformFetch)
    L = DiagonalLinear(complex.(-p.damping,p.k))
    c = interaction_term(p)
    H = conservative(p) ? a -> hamiltonian(c,a) : nothing
    return SemilinearProblem(c,L; energy=H, model=p)
end
method_for(p::FetchWaves) = closed(p) ? LawsonVerner(8) : LawsonDP54()
function TimeStepper(p::FetchWaves,a; method=nothing,kwargs...)
    checkstate(p,a)
    return TimeStepper(problem(p),a; method=something(method,method_for(p)),kwargs...)
end
# A loose local tolerance can obscure the flux balances. Preserve explicit
# step sizes, tolerances and restart settings. Limit the implicit work
# at extended precision unless the caller requests further digits.
function run_fetch!(a,p::FetchWaves{T},distance;kwargs...) where T
    if closed(p) && !(distance isa EvolutionRestart) && get(kwargs,:step,nothing) === nothing &&
            !haskey(kwargs,:rtol) && !haskey(kwargs,:atol)
        return run!(a,p,distance;rtol=max(32eps(T),T(1)/10^18),kwargs...)
    end
    return run!(a,p,distance;kwargs...)
end
function evolve!(a,p::UniformFetch,distance; kwargs...)
    checkstate(p,a)
    if p.regime_check != :off && steepness(p,a) > STEEPEST
        regime_limit(p.regime_check,"The initial steepness exceeds $STEEPEST. Use gentler waves.")
    end
    return run_fetch!(a,p,distance;kwargs...)
end
function reverse_flow!(a,p::UniformFetch)
    checkstate(p,a)
    closed(p) || throw(ArgumentError("for reversal set damping to zero"))
    return conj!(a)
end

energy(p::UniformFetch,a) = (checkstate(p,a); conservative(p) || no_energy(); hamiltonian(interaction_term(p),a))
momentum(p::UniformFetch,a) = (checkstate(p,a); conservative(p) || no_energy(); sum(p.ω .* abs2.(a)))
"""
    conserved_quantities(p::SpatialDysthe, a)
    conserved_quantities(p::SpatialZakharov, a)

Return period averages of action flux `Σ|a|²`, momentum flux `Σω|a|²`
and energy flux `Σk|a|² − Re⟨a,F⟩/2` for the spatial equation
`aₓ = i k a − i F`. Here energy denotes the spatial Hamiltonian with
positive linear part, in the amplitude units of the chosen model.
The symmetry of [Krasitskii (1994)](@cite:Krasitskii1994), Eq. (2.18),
gives these invariants in the absence of damping. The elevation form
reports only mean squared amplitude as in
[Fedele and Dutykh (2011)](@cite:Fedele2012d), Eq. (5).
Undamped adaptive fetch runs default to a relative tolerance of
`max(32eps(T), 10⁻¹⁸)`. Give `rtol` explicitly for more digits.

```jldoctest
julia> using WaveEnvelopes

julia> p = SpatialDysthe(period=40, waves=10, modes=5);

julia> keys(conserved_quantities(p,coefficients(p,0.1)))
(:action_flux, :momentum_flux, :energy_flux)
```
"""
function conserved_quantities(p::UniformFetch,a)
    checkstate(p,a)
    action_flux = sum(abs2,a)
    conservative(p) || return (; action_flux)
    return (; action_flux, momentum_flux=momentum(p,a), energy_flux=energy(p,a))
end


# The kernel in the variables actually integrated, including the change of
# amplitude unit. The pair frequencies satisfy u+v = r+s.
function fetch_strength(p::SpatialDysthe,u,v,r,s)
    b = p.band
    x,y = u-r,u-s
    i,j = iszero(x) ? 1 : 2, iszero(y) ? 1 : 2
    δ = (u+v)/2-carrier(p)
    return b.factor*first(b.s.stokes) + fetch_mean(b,x) + fetch_mean(b,y) +
        (b.slope[i]+b.slope[j])*δ/2 - (b.shift[i]+b.shift[j])*(v-carrier(p))/2
end
function fetch_strength(p::SpatialZakharov,u,v,r,s)
    d, g = p.depth, p.gravity
    k = map(ω -> solve_wavenumber(ω,d,g),(u,v,r,s))
    return fetch_kernel(k...,d,g)/sqrt(prod(q -> group_speed(q,d,g),k))
end

fetch_free(p::SpatialDysthe,ω) = fetch_dispersion(ω,carrier(p),p.depth,p.gravity,p.series)
fetch_free(p::SpatialZakharov,ω) = solve_wavenumber(ω,p.depth,p.gravity)
fetch_power(p::SpatialDysthe,ω,a) = abs2(p.band.scale*a)
function fetch_power(p::SpatialZakharov,ω,a)
    c = group_speed(fetch_free(p,ω),p.depth,p.gravity)
    return p.gravity*c/(2ω)*abs2(a)
end

"""
    wavenumber(p, ω, A)
    wavenumber(p::SpatialDysthe, A)
    frequency(p, ω, A)
    frequency(p::SpatialDysthe, A)

Return the spatial wavenumber in rad/m of a wave with angular frequency
`ω` in rad/s and amplitude `A` in metres. The alias `frequency` denotes the
phase rate with respect to fetch. For `SpatialDysthe` omitting `ω` selects
the carrier. The nonlinear phase of a uniform wave follows the convention
of [Trulsen and Dysthe (1997)](@cite:Trulsen1997), Eq. (2.21).
The phase rate excludes damping.

```jldoctest
julia> using WaveEnvelopes

julia> p = SpatialDysthe(period=40, waves=10, modes=7, order=3);

julia> frequency(p, 0.1) < frequency(p, 0)
true
```
"""
function wavenumber(p::UniformFetch,ω,A)
    T = typeof(p.period)
    u, a = parameter(T,:ω,ω), parameter(T,:A,A)
    u > 0 || throw(ArgumentError("give a positive angular frequency"))
    return fetch_free(p,u) - fetch_strength(p,u,u,u,u)*fetch_power(p,u,a)
end
frequency(p::UniformFetch,ω,A) = wavenumber(p,ω,A)
frequency(p::SpatialDysthe,A) = wavenumber(p,carrier(p),A)
wavenumber(p::SpatialDysthe,A) = frequency(p,A)
sideband_growth(p::SpatialDysthe,Ω,A) = sideband_growth(p,carrier(p),Ω,A)

"""
    sideband_growth(p::SpatialDysthe, ω, Ω, a)
    sideband_growth(p::SpatialDysthe, Ω, a)
    sideband_growth(p::SpatialZakharov, ω, Ω, a)

Return the spatial growth rate in inverse metres for two sidebands at
`ω ± Ω` about a wave of amplitude `a` in metres. Give both angular
frequencies in rad/s. For `SpatialDysthe` omitting `ω` selects the carrier.
The two-mode calculation extends [Trulsen and Dysthe (1997)](@cite:Trulsen1997),
Eqs. (2.21)–(2.24), and excludes damping.

```jldoctest
julia> using WaveEnvelopes

julia> p = SpatialDysthe(period=40, waves=10, modes=7, order=3, gravity=1);

julia> rate = sideband_growth(p, π/2, π/20, 0.1);

julia> rate > 0 && rate ≈ sideband_growth(p, π/20, 0.1)
true
```
"""
function sideband_growth(p::UniformFetch,ω,Ω,A)
    T = typeof(p.period)
    u, h, a = parameter(T,:ω,ω), abs(parameter(T,:Ω,Ω)), parameter(T,:A,A)
    u > 0 || throw(ArgumentError("give a positive angular frequency"))
    (iszero(h) || iszero(a) || h >= u) && return zero(T)
    # Resolve the second difference before subtracting the nonlinear shifts.
    bits = 2precision(T) + 64 + 2max(0,exponent(u)-exponent(h))
    answer = setprecision(BigFloat,bits) do
        q, m = BigFloat(u), BigFloat(h)
        x, y = q+m, q-m
        power = fetch_power(p,q,BigFloat(a))
        Λ(r...) = fetch_strength(p,r...)
        D = (fetch_free(p,x)+fetch_free(p,y))/2 - fetch_free(p,q)
        D -= (Λ(x,q,x,q)+Λ(y,q,y,q)-Λ(q,q,q,q))*power
        return sqrt(max(zero(D),Λ(x,y,q,q)*Λ(y,x,q,q)*power^2 - D^2))
    end
    return T(answer+0)
end
