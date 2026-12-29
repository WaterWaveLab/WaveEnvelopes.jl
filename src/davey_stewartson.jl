# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

# The action density per unit mass is J |A|². The derivatives c and l of
# the frequency are taken at fixed depth and fixed wavenumber respectively.
struct PacketWater{T}
    κ::T
    ω::T
    c::T
    λ::T
    μ::T
    J::T
    l::T
    α::T
    ν::T
    stokes::T
    second::T
    potential::T
end

struct DaveyStewartson{T<:AbstractFloat} <: AbstractWaveProblem{2,T}
    length::NTuple{2,T}
    waves::Int
    modes::NTuple{2,Int}
    points::NTuple{2,Int}
    depth::T
    gravity::T
    surface_tension::T
    density::T
    dispersion::Union{Int,Symbol}
    regime_check::Symbol
    carrier::PacketWater{T}
    q::NTuple{2,Vector{T}}
    ω::Matrix{T}
    damping::Matrix{T}
    growth::Matrix{T}
    noise::Matrix{T}
end

function regime_limit(mode, message)
    mode == :strict && throw(RegimeValidityError(message))
    mode == :warn && @warn message
    return nothing
end

function packet_water(k::T, d, g, tension, mode) where T
    checkdepth(k*d, mode)
    s = tanh(k*d)
    r = sech(k*d)^2
    B = tension*k^2/g
    G = g*(1+B)
    ω = sqrt(G*k*s)
    ds = iszero(r) ? zero(T) : d*r
    c = (g*(1+3B)*s + G*k*ds)/(2ω)
    λ = (3tension*k*s + g*(1+3B)*ds - (iszero(ds) ? zero(T) : G*k*d*s*ds) - c^2)/(2ω)
    α = 1 - c^2/(g*d)
    Δ = s^2 - B*(3-s^2)
    if !iszero(tension)
        detuning = abs(sqrt(2g*k*(1+4B)*tanh(2k*d))/ω - 2)
        detuning < T(1)/20 && regime_limit(mode,
            "WiltonRipple resonance puts the second harmonic within five per cent of the carrier frequency scale. Use a resonant model.")
        abs(α) < T(1)/20 && regime_limit(mode,
            "LongShortResonance makes the group speed nearly equal to the long wave speed. Use a coupled resonant model.")
    end
    iszero(Δ) && throw(ArgumentError("the bound wave is singular at WiltonRipple resonance"))
    J, l = G/(2ω), G*k^2*r/(2ω)
    ν = J*(k + c*l/g)/d
    # The potential amplitude in Djordjevic and Redekopp (2.9) is −i J A.
    # Equation (2.13) includes the local part −J l²/g of the level response.
    bracket = (r*(9-s^2) + B*(3-s^2)*(7-s^2))/Δ + 8s^2 - 3s^2*B/(1+B)
    stokes = k^4*J^2*bracket/(4ω)
    second = k^2*J^2*(3-s^2)/(g*Δ)
    # Evaluate the potential at the displaced surface, adding η₁ ∂zφ₁.
    potential = (2ω*second - 2k^2*J)/(2k*tanh(2k*d)) + ω/2
    all(isfinite, (ω,c,λ,α,J,l,ν,stokes,second,potential)) && ω > 0 ||
        throw(ArgumentError("the packet coefficients overflow, change units or use higher precision"))
    return PacketWater(k, ω, c, λ, c/(2k), J, l, α, ν, stokes, second, potential)
end

function packet_linear(w, x, y, d, g, tension, dispersion)
    dispersion == 2 && return w.ω + w.c*x + w.λ*x^2 + w.μ*y^2
    k = hypot(w.κ + x, y)
    return iszero(k) ? zero(k) : sqrt((g + tension*k^2)*k*tanh(k*d))
end

# Return the imaginary part of the multiplier of Q, the level and the
# complete nonlinear frequency per unit intensity. The zero mode specifies
# zero background current and fixed volume on the periodic rectangle.
function packet_response(w, g, x, y)
    z = zero(x)
    (iszero(x) && iszero(y) || iszero(w.ν)) && return z, z, w.stokes
    denominator = w.α*x^2 + y^2
    iszero(denominator) && throw(RegimeValidityError(
        "A difference wave lies on a LongShortResonance characteristic. Change the box or use a dynamical long wave."))
    Q = w.ν*x/denominator
    level = -(w.c*x*Q + w.l*w.J)/g
    return Q, level, w.stokes - w.κ*x*Q + w.l*level
end

function packet_values(f, x, y, name)
    if f isa AbstractMatrix
        size(f) == (length(x),length(y)) || throw(DimensionMismatch(
            "give $name on the $(length(x)) by $(length(y)) grid"))
        return Array(f)
    end
    f isa Number && return fill(f, length(x), length(y))
    applicable(f, first(x), first(y)) || throw(ArgumentError("give $name as a number, a matrix or a function of two coordinates"))
    return [f(u,v) for u in x, v in y]
end

function packet_rates(f, (x,y), name)
    T = eltype(x)
    values = map(v -> parameter(T,name,v), packet_values(f,x,y,name))
    name == :noise || minimum(values) >= 0 || throw(ArgumentError("give nonnegative values of $name"))
    return values
end

"""
    DaveyStewartson(; length, waves, modes, depth=Inf, dispersion=2, gravity=nothing,
                      surface_tension=0, density=nothing, damping=0, growth=0, noise=0,
                      points=nothing, regime_check=:strict)

Propagate a two-dimensional group in seconds on a periodic rectangle with
periods `length = (Lx,Ly)` in metres. The free surface is `Re(A exp(iκx))`,
with `κ = 2π waves/Lx`. The envelope includes the carrier oscillation in time.
The odd sizes `modes` count signed sidebands in FFT order, starting at zero.
The numerical type of the periods sets the precision.

The long wave follows [Benney and Roskes (1969)](@cite:Benney1969a),
Eqs. (1.19)–(1.20), in the stationary group approximation of
[Davey and Stewartson (1974)](@cite:Davey1974), Eqs. (2.14)–(2.15).
The periodic mean elevation and current vanish. A nonzero longitudinal
modulation gives the coefficient of [Hasimoto and Ono (1972)](@cite:Hasimoto1972),
Eq. (4.7). The infinite depth limit is the hyperbolic equation of
[Vuillon, Dutykh and Fedele (2018)](@cite:Vuillon2018), Eq. (2.2).
The option `dispersion=:exact` replaces only the quadratic linear symbol.

Give surface tension in N/m and density in kg/m³ for the capillary terms of
[Djordjevic and Redekopp (1977)](@cite:Djordjevic1977), Eqs. (2.9)–(2.17).
The reconstruction includes the induced level and the bound second harmonic.
Every nonzero difference between retained modes must avoid the mean-flow
characteristics, even if its forcing vanishes for the initial envelope.
Damping and growth are rates per second and noise is in metres per square
root of a second. Each accepts a number, a matrix or a function of the two
signed sideband wavenumbers in rad/m. Load GenericFFT for extended precision.

```jldoctest
julia> using WaveEnvelopes

julia> p = DaveyStewartson(length=(80.0,40.0), waves=8, modes=(7,5));

julia> size(coefficients(p, (x,y) -> 0.01cospi(y/20)))
(7, 5)
```
"""
function DaveyStewartson(; length, waves, modes, depth=Inf, dispersion=2, gravity=nothing,
                          surface_tension=0, density=nothing, damping=0, growth=0, noise=0,
                          points=nothing, regime_check=:strict)
    length isa Tuple{Real,Real} && all(L -> isfinite(L) && L > 0, length) ||
        throw(ArgumentError("give two finite positive periods in metres"))
    L = float.(promote(length...))
    T = typeof(first(L))
    _, g = water(first(L), gravity)
    limit = typemax(Int) ÷ 16
    waves isa Integer && 1 <= waves <= limit || throw(ArgumentError("give a positive integer carrier wave count"))
    modes isa Tuple{Integer,Integer} && all(n -> isodd(n) && 3 <= n <= limit, modes) ||
        throw(ArgumentError("give two odd numbers of modes, each at least three"))
    dispersion === :exact || dispersion isa Integer && dispersion == 2 ||
        throw(ArgumentError("give dispersion = 2 or :exact"))
    d = depth isa Real ? T(depth) : throw(ArgumentError("give depth in metres"))
    d > 0 || throw(ArgumentError("give a positive depth or Inf"))
    σ = parameter(T, :surface_tension, surface_tension)
    ρ = density === nothing ? fresh_water_density(T) : parameter(T, :density, density)
    σ >= 0 && ρ > 0 || throw(ArgumentError("give nonnegative surface tension and positive density"))
    M = Int.(modes)
    lastx = Int(waves) + M[1]÷2
    least = (4lastx+1,2M[2]+1)
    n = points === nothing ? (nodes(nothing,lastx), nextprod((2,3,5),3M[2])) : points
    n isa Tuple{Integer,Integer} && all(n .>= least) ||
        throw(ArgumentError("give at least $least surface points to resolve the bound waves"))
    w = packet_water(2T(π)/L[1]*waves, d, g, σ/ρ, checked(regime_check))
    q = map((l,m) -> [2T(π)/l*(j <= m÷2 ? j : j-m) for j in 0:m-1], L, M)
    ω = [packet_linear(w,x,y,d,g,σ/ρ,dispersion) for x in q[1], y in q[2]]
    all(isfinite, ω) || throw(ArgumentError("the frequencies overflow, use longer periods or higher precision"))
    return DaveyStewartson(L, Int(waves), M, Int.(n), d, g, σ, ρ, dispersion === :exact ? :exact : 2,
        regime_check, w, q, ω, packet_rates(damping,q,:damping), packet_rates(growth,q,:growth),
        packet_rates(noise,q,:noise))
end

Base.:(==)(p::DaveyStewartson, r::DaveyStewartson) = typeof(p) == typeof(r) &&
    all(k -> getfield(p,k) == getfield(r,k), fieldnames(typeof(p)))
Base.:(==)(p::PacketWater, r::PacketWater) = typeof(p) == typeof(r) &&
    all(k -> getfield(p,k) == getfield(r,k), fieldnames(typeof(p)))
Base.hash(p::Union{DaveyStewartson,PacketWater}, h::UInt) =
    foldl((v,k) -> hash(getfield(p,k),v), fieldnames(typeof(p)); init=hash(nameof(typeof(p)),h))
Base.show(io::IO, p::DaveyStewartson) = print(io, "Davey–Stewartson equation on ", p.length,
    " m with ", p.modes, " modes and depth ", p.depth, " m")
domain(p::DaveyStewartson) = PeriodicBoxDomain(p.length,p.points; depth=p.depth, gravity=p.gravity, density=p.density)
surface_representation(::DaveyStewartson) = EnvelopeSurface()
function capabilities(p::DaveyStewartson)
    free = closed(p)
    return SolverCapabilities(horizontal_dimension=2, domain_type=PeriodicBoxDomain, surface=EnvelopeSurface(),
        surface_tension=true, arbitrary_precision=true, time_reversible=free,
        conserves_energy=free, conserves_momentum=free)
end
surface_nodes(p::DaveyStewartson) = map((l,n) -> collect((l/n) .* (0:n-1)), p.length, p.points)

function checkstate(p::DaveyStewartson{T}, a) where T
    a isa AbstractMatrix{Complex{T}} && axes(a) == axes(p.ω) ||
        throw(ArgumentError("give a $(p.modes) matrix of Complex{$T} coefficients"))
    all(isfinite,a) || throw(ArgumentError("the state has nonfinite entries"))
end

packet_indices(p, n) = map((m,l) -> [place(j,m,l) for j in 1:m], p.modes, n)
function coefficients(p::DaveyStewartson{T}, A) where T
    values = packet_values(A, surface_nodes(p)..., :A)
    all(x -> x isa Number && isfinite(Complex{T}(x)), values) ||
        throw(ArgumentError("give finite complex values of the envelope in metres"))
    transforms(T)
    f = fft(Complex{T}.(values))
    return f[packet_indices(p,p.points)...] ./ length(f)
end

function envelope(p::DaveyStewartson{T}, a) where T
    checkstate(p,a)
    transforms(T)
    f = zeros(Complex{T},p.points)
    f[packet_indices(p,p.points)...] .= a
    return bfft(f)
end

"""
    random_sea(p::DaveyStewartson, F; rng, gaussian=true)

Use a density `F(qx,qy)` of free elevation variance per unit area in the
sideband wavenumber plane. Each complex amplitude has mean square
`2 F Δqx Δqy` with the real-wave convention of
[Davey and Stewartson (1974)](@cite:Davey1974), Eq. (2.22).
Choose `gaussian=false` for equal moduli at equal spectral density.

```jldoctest
julia> using WaveEnvelopes

julia> p = DaveyStewartson(length=(80,40),waves=8,modes=(7,5));

julia> a = random_sea(p,0.001;gaussian=false);

julia> sum(abs2,a) ≈ 35 * 0.002 * (2π/80) * (2π/40)
true
```
"""
function random_sea(p::DaveyStewartson{T}, F; rng=TaskLocalRNG(), gaussian=true) where T
    density = packet_rates(F,p.q,:spectrum)
    cell = (2T(π))^2/prod(p.length)
    phase() = gaussian ? Complex{T}(randn(rng,ComplexF64)) : cis(2T(π)*T(rand(rng)))
    return map(x -> sqrt(2cell*x)*phase(), density)
end

steepness(p::DaveyStewartson, a) = p.carrier.κ * maximum(abs,envelope(p,a))

function packet_surface(p::DaveyStewartson{T}, a, potential) where T
    A = envelope(p,a)
    w = p.carrier
    f = fft(complex.(abs2.(A))) ./ length(A)
    nx, ny = p.points
    for j in 0:ny-1, i in 0:nx-1
        u, v = i <= nx÷2 ? i : i-nx, j <= ny÷2 ? j : j-ny
        if abs(u) < p.modes[1] && abs(v) < p.modes[2]
            x, y = 2T(π)/p.length[1]*u, 2T(π)/p.length[2]*v
            Q, ζ, _ = packet_response(w,p.gravity,x,y)
            f[i+1,j+1] *= potential ? im*Q : ζ
        else
            f[i+1,j+1] = 0
        end
    end
    z = A .* cis.(w.κ .* first(surface_nodes(p)))
    return real.(bfft(f)) .+ (potential ? imag.(2w.J .* z .+ w.potential .* z.^2) :
                                          real.(z .+ w.second .* z.^2))
end
surface_elevation(p::DaveyStewartson, a) = packet_surface(p,a,false)
surface_potential(p::DaveyStewartson, a) = packet_surface(p,a,true)


# Products of two fields and the projection of the cubic need 4K+1
# nodes in a direction with retained indices −K through K.
struct PacketProduct{P,V,R,I,F,B}
    model::P
    amplitude::V
    field::V
    weight::R
    indices::I
    forward::F
    backward::B
end
function interaction_term(p::DaveyStewartson{T}) where T
    transforms(T)
    n = map(m -> nextpow(2,2m-1), p.modes)
    v = zeros(Complex{T},n)
    weight = zeros(T,n)
    for j in 1-p.modes[2]:p.modes[2]-1, i in 1-p.modes[1]:p.modes[1]-1
        x, y = 2T(π)/p.length[1]*i, 2T(π)/p.length[2]*j
        weight[mod(i,n[1])+1,mod(j,n[2])+1] = last(packet_response(p.carrier,p.gravity,x,y))/length(v)
    end
    return PacketProduct(p,v,similar(v),weight,packet_indices(p,n),plan_fft!(v),plan_bfft!(v))
end
Base.deepcopy_internal(c::PacketProduct, dict::IdDict) = interaction_term(Base.deepcopy_internal(c.model,dict))

function (c::PacketProduct)(du, a, t)
    v, u = c.amplitude, c.field
    fill!(v,0)
    v[c.indices...] .= a
    c.backward * v
    @. u = abs2(v)
    c.forward * u
    u .*= c.weight
    c.backward * u
    @. u = real(u)*v
    c.forward * u
    du .= -im .* view(u,c.indices...) ./ length(v)
    return nothing
end
function hamiltonian(c::PacketProduct, a)
    N = similar(a)
    c(N,a,0)
    return sum(j -> c.model.ω[j]*abs2(a[j]), eachindex(a)) - imag(dot(a,N))/2
end

function problem(p::DaveyStewartson)
    L = DiagonalLinear(complex.(p.growth .- p.damping, .-p.ω))
    noise = all(iszero,p.noise) ? nothing : WhiteNoise(p.noise)
    c = interaction_term(p)
    return SemilinearProblem(c,L; noise, energy=a -> hamiltonian(c,a), model=p)
end
method_for(p::DaveyStewartson) = all(iszero,p.noise) && all(iszero,p.damping) ? LawsonVerner(8) : LawsonDP54()
function TimeStepper(p::DaveyStewartson, a; method=nothing, kwargs...)
    checkstate(p,a)
    return TimeStepper(problem(p),a; method=something(method,method_for(p)),kwargs...)
end
function evolve!(a, p::DaveyStewartson, time; kwargs...)
    checkstate(p,a)
    if p.regime_check != :off && steepness(p,a) > STEEPEST
        regime_limit(p.regime_check,"The initial carrier steepness exceeds $STEEPEST. Use gentler waves.")
    end
    return run!(a,p,time;kwargs...)
end
function reverse_flow!(a, p::DaveyStewartson)
    checkstate(p,a)
    closed(p) || throw(ArgumentError("for reversal set noise and net growth to zero"))
    return conj!(a)
end
energy(p::DaveyStewartson,a) = (checkstate(p,a); hamiltonian(interaction_term(p),a))
function momentum(p::DaveyStewartson, a)
    checkstate(p,a)
    return (sum(p.q[1] .* abs2.(a)), sum(transpose(p.q[2]) .* abs2.(a)))
end
"""
    conserved_quantities(p::DaveyStewartson, a)

Return action, both components of envelope momentum and the Hamiltonian
as area averages. The momentum uses offsets from the carrier. Add
`κ action` to its first component for absolute wavenumbers. The quartic
energy is half the intensity paired with the nonlinear frequency field.
For deep water see [Vuillon, Dutykh and Fedele (2018)](@cite:Vuillon2018),
p. 204. The laboratory Hamiltonian includes the carrier and group terms.

```jldoctest
julia> using WaveEnvelopes

julia> p = DaveyStewartson(length=(80,40),waves=8,modes=(7,5));

julia> conserved_quantities(p,coefficients(p,0.1)).action ≈ 0.01
true
```
"""
function conserved_quantities(p::DaveyStewartson, a)
    checkstate(p,a)
    return (action=sum(abs2,a), momentum=momentum(p,a), energy=energy(p,a))
end

"""
    frequency(p::DaveyStewartson, (qx,qy), A)
    frequency(p::DaveyStewartson, A)

Return the plane wave frequency in rad/s for amplitude `A` in metres.
The pair `(qx,qy)` gives the offset from the carrier in rad/m.
Omit the pair for the uniform carrier. The periodic mean level and
current are fixed in the uniform wave of
[Davey and Stewartson (1974)](@cite:Davey1974), Eq. (3.1).

```jldoctest
julia> using WaveEnvelopes

julia> p = DaveyStewartson(length=(80,40), waves=8, modes=(5,3));

julia> frequency(p, 0.1) > frequency(p, 0)
true
```
"""
function frequency(p::DaveyStewartson{T}, q::Tuple{Real,Real}, A) where T
    x, y = parameter(T,:qx,q[1]), parameter(T,:qy,q[2])
    return packet_linear(p.carrier,x,y,p.depth,p.gravity,p.surface_tension/p.density,p.dispersion) +
        p.carrier.stokes * abs2(parameter(T,:A,A))
end
frequency(p::DaveyStewartson{T}, A) where T = frequency(p,(zero(T),zero(T)),A)

"""
    sideband_growth(p::DaveyStewartson, (Kx, Ky), a)

Return the exponential growth rate in inverse seconds of two opposite
sidebands of a carrier of amplitude `a` in metres. Supply both offsets
in rad/m as one pair. Their direction affects both the dispersion and the
induced current in [Davey and Stewartson (1974)](@cite:Davey1974),
Eqs. (3.7)–(3.9).

```jldoctest
julia> using WaveEnvelopes

julia> p = DaveyStewartson(length=(20π, 100π/3), waves=10, modes=(5, 5),
                           gravity=1, depth=1.2);

julia> g = sideband_growth(p, (0.1, 0), 0.1);

julia> g == 0 < sideband_growth(p, (0.1, 0.06), 0.1)
true
```
"""
function sideband_growth(p::DaveyStewartson{T}, K::Tuple{Real,Real}, A) where T
    x, y = parameter(T,:Kx,K[1]), parameter(T,:Ky,K[2])
    a = parameter(T,:A,A)
    (iszero(x) && iszero(y) || iszero(a)) && return zero(T)
    w = p.carrier
    C = last(packet_response(w,p.gravity,x,y))*a^2
    if p.dispersion == 2
        D = w.λ*x^2 + w.μ*y^2
    else
        bits = 2precision(T) + 32 + 2max(0,exponent(w.κ) - exponent(max(abs(x),abs(y))))
        δ = setprecision(BigFloat,bits) do
            k, u, v, g, d, σ, ρ = BigFloat.((w.κ,x,y,p.gravity,p.depth,p.surface_tension,p.density))
            ω(r) = iszero(r) ? zero(r) : sqrt((g+σ/ρ*r^2)*r*tanh(r*d))
            (ω(hypot(k+u,v)) + ω(hypot(k-u,v)))/2 - ω(k)
        end
        D = T(δ + 0)
    end
    return sqrt(max(zero(T),-D*(D+2C)))
end
