# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

# A state is a vector of complex amplitudes, one for each entry of the field k. The fields ω, damping, growth and noise
# are in the same order. A type also supplies interaction_term(p), a callable cubic term with its energy, see motion.jl.
abstract type Waves{T<:AbstractFloat} <: AbstractWaveProblem{1,T} end

Base.:(==)(p::Waves, q::Waves) = typeof(p) == typeof(q) && all(name -> getfield(p, name) == getfield(q, name), fieldnames(typeof(p)))
Base.hash(p::Waves, h::UInt) = foldl((h, name) -> hash(getfield(p, name), h), fieldnames(typeof(p)); init=hash(nameof(typeof(p)), h))

struct Sea{T<:AbstractFloat} <: Waves{T}
    length::T
    α::T
    β::T
    c::T
    λ::T
    k::Vector{T}
    s::Vector{T}
    ω::Vector{T}
    damping::Vector{T}
    growth::Vector{T}
    noise::Vector{T}
end

function Base.show(io::IO, p::Sea)
    print(io, "Periodic envelope on ", length(p.k), " points, length ", p.length,
          ", α = ", p.α, ", β = ", p.β, ", c = ", p.c, ", λ = ", p.λ)
end

function parameter(T, name, x)
    x isa Real && isfinite(T(x)) || throw(ArgumentError("give a finite real $name in $T (got $x)"))
    return T(x)
end
function samples(data, grid, name)
    if data isa AbstractVector
        length(data) == length(grid) || throw(DimensionMismatch(
            "$name has $(length(data)) entries, give $(length(grid)) in grid order"))
        return Array(data)
    end
    data isa Number && return fill(data, length(grid))
    applicable(data, first(grid)) || throw(ArgumentError("give $name as a function, a number or a vector"))
    return map(data, grid)
end
function rates(f, k::Vector{T}, name) where T
    given = samples(f, k, name)
    v = T[parameter(T, name, x) for x in given]
    name == :noise || minimum(given) >= 0 || throw(ArgumentError(name == :n ?
        "the mean action n is negative for some mode" :
        "$name has a negative rate, give nonnegative damping and growth separately"))
    return v
end
weight(k, β) = iszero(β) ? one(β) : iszero(k) ? zero(β) : abs(k)^(-β / 4)

"""
    MajdaMcLaughlinTabak(; α=1//2, β=1, c=1, λ=1, length=2π, points,
                          damping=0, growth=0, noise=0)

Define the periodic Majda–McLaughlin–Tabak wave equation with fractional
dispersion and cubic interaction on an odd grid. The linear frequency is
`c|k|^α`, and the multiplier `|k|^(−β/4)` acts on each of the three factors
and on their product. At zero it is one for `β = 0` and zero otherwise.
The exponent convention follows [Majda, McLaughlin, and Tabak (1997)](@cite:Majda1997),
p. 11, Eqs. (2.1)–(2.3), while [Zakharov et al. (2001)](@cite:Zakharov2001),
p. 575, Eq. (2.1), and [Zakharov, Dias, and Pushkarev (2004)](@cite:Zakharov2004),
pp. 5–6, use the opposite sign for `β`.

Give rates per unit time (as in [Majda, McLaughlin, and Tabak (1997)](@cite:Majda1997),
p. 16, Eq. (2.11)) and Itô noise amplitudes per square root of time (see
[Gardiner (2004)](@cite:Gardiner2004), pp. 93–96) as numbers, functions of
signed angular wavenumber or vectors in FFT order. The floating type of
`length` sets the precision. Load GenericFFT for double-double or arbitrary
precision.

```jldoctest
julia> using WaveEnvelopes

julia> p = MajdaMcLaughlinTabak(points=31, length=8f0, damping=k -> k^2);

julia> eltype(surface_nodes(p))
Float32
```
"""
function MajdaMcLaughlinTabak(; α=1//2, β=1, c=1, λ=1, length=2π, points,
                                damping=0, growth=0, noise=0)
    points isa Integer && isodd(points) && 3 <= points <= typemax(Int) ÷ 4 ||
        throw(ArgumentError("give an odd number of points from 3 to $(typemax(Int) ÷ 4) (got $points)"))
    length isa Real && isfinite(length) && length > 0 ||
        throw(ArgumentError("give a finite positive period length (got $length)"))
    L = float(length)
    T = typeof(L)
    a, b = parameter(T, :α, α), parameter(T, :β, β)
    a > 0 || throw(ArgumentError("give a positive dispersion exponent α (got $α)"))
    d, l = parameter(T, :c, c), parameter(T, :λ, λ)
    n = Int(points)
    k = T[(2T(π)/L) * (j <= n÷2 ? j : j-n) for j in 0:n-1]
    s, ω = weight.(k, b), d .* abs.(k).^a
    all(isfinite, k) && all(isfinite, s) && all(isfinite, ω) ||
        throw(ArgumentError("the Fourier multipliers overflow, change the period or use higher precision"))
    return Sea(L, a, b, d, l, k, s, ω, rates(damping,k,:damping), rates(growth,k,:growth), rates(noise,k,:noise))
end

"""
    CubicSchroedinger(; dispersion=1//2, λ=-1, length=2π, points, damping=0, growth=0, noise=0)

Define the periodic one-dimensional cubic Schrödinger equation, focusing by
default, with optional rates as in `MajdaMcLaughlinTabak`. For deep-water
wave envelopes see [Zakharov (1968)](@cite:Zakharov1968), pp. 192–193,
Eqs. (2.9) and (2.11), and for integrability and exact soliton solutions on
the line see [Zakharov and Shabat (1972)](@cite:Zakharov1972), pp. 62 and 68.

```text
i ψ_t = −dispersion ψ_xx + λ|ψ|² ψ
```

```jldoctest
julia> using WaveEnvelopes

julia> frequency(CubicSchroedinger(points=15), 0, 1)
-1.0
```
"""
CubicSchroedinger(; dispersion=1//2, λ=-1, length=2π, points, damping=0, growth=0, noise=0) =
    MajdaMcLaughlinTabak(; α=2, β=0, c=dispersion, λ, length, points, damping, growth, noise)

domain(p::Sea) = PeriodicBoxDomain(p.length, length(p.k))
surface_representation(::Sea) = EnvelopeSurface()
conservative(::Waves) = true
closed(p) = p.growth == p.damping && all(iszero, p.noise)
function capabilities(p::Waves)
    free = closed(p)
    return SolverCapabilities(horizontal_dimension=1, domain_type=PeriodicBoxDomain, surface=EnvelopeSurface(),
        arbitrary_precision=true, time_reversible=free, conserves_energy=free && conservative(p),
        conserves_momentum=free && conservative(p))
end

"""
    surface_nodes(p)

Return equally spaced nodes from zero up to the period, excluding its right endpoint.
These form the uniform periodic Fourier collocation grid of [Canuto et al. (2006)](@cite:Canuto2006), p. 134.

```jldoctest
julia> using WaveEnvelopes

julia> surface_nodes(CubicSchroedinger(points=5, length=10)) == 0:2:8
true
```
"""
surface_nodes(p::Sea) = collect((p.length / length(p.k)) .* (0:length(p.k)-1))

transforms(::Type{T}) where T = applicable(plan_fft!, Complex{T}[], 1:1) ||
    throw(ArgumentError("load GenericFFT to work with numbers of the type $T"))

"""
    coefficients(p, ψ)

Return the Fourier coefficients `fft(ψ)/n` of the envelope, starting with the mean and ending with the negative modes.
Give a function `ψ(x)` or its values on `surface_nodes(p)`, matching the discrete Fourier transform normalization of [Canuto et al. (2006)](@cite:Canuto2006), p. 134, Eqs. (3.4.6)–(3.4.8).

```jldoctest
julia> using WaveEnvelopes

julia> coefficients(CubicSchroedinger(points=9), x -> cis(2x))[3] ≈ 1
true
```
"""
function coefficients(p::Sea{T}, ψ) where T
    values = samples(ψ, surface_nodes(p), :ψ)
    all(x -> x isa Number && isfinite(Complex{T}(x)), values) ||
        throw(ArgumentError("give finite complex envelope values representable in $T"))
    transforms(T)
    return fft(Complex{T}.(values)) ./ length(values)
end

"""
    random_sea(p, n; rng = Random.default_rng(), gaussian = true)

Draw the coefficients of a sea whose mode `k` has the mean action `n(k)`, given
as a number, a function of the signed angular wavenumber or a vector in FFT
order. The coefficients are independent complex normal numbers, as in the
Gaussian sea-surface model of [Longuet-Higgins (1957)](@cite:Longuet-Higgins1957),
pp. 321–326, the random-phase/amplitude model of [Holthuijsen (2007)](@cite:Holthuijsen2007),
pp. 34–36, and the random-phase-and-amplitude ensembles of [Nazarenko (2011)](@cite:Nazarenko2011),
pp. 55–59, Definition 5.3 and Eq. (5.14). With `gaussian=false` the moduli are
`√n(k)` and only the phases are random. Every mode takes its own draw in Float64,
also where `n(k)` is zero. The same generator and seed thus give the same sea in
every precision, up to rounding. A two-sided density `F(k)` of action per unit
angular wavenumber gives `n(k) = 2πF(k)/length`.

```jldoctest
julia> using WaveEnvelopes, Random

julia> p = MajdaMcLaughlinTabak(points=255);

julia> a = random_sea(p, k -> 3 <= k <= 6 ? 0.25 : 0; rng=Xoshiro(1), gaussian=false);

julia> conserved_quantities(p, a).action ≈ 1
true
```
"""
function random_sea(p::Waves{T}, n; rng=TaskLocalRNG(), gaussian=true) where T
    action = rates(n, p.k, :n)
    phase() = gaussian ? Complex{T}(randn(rng, ComplexF64)) : cis(2T(π) * T(rand(rng)))
    return [sqrt(x) * phase() for x in action]
end

function checkstate(p::Waves{T}, a) where T
    a isa AbstractVector{Complex{T}} && axes(a) == axes(p.k) ||
        throw(ArgumentError("give $(length(p.k)) Complex{$T} coefficients using coefficients(p, ψ)"))
    all(isfinite, a) || throw(ArgumentError("the state has nonfinite entries, supply finite coefficients"))
end
host(a::Vector) = a
host(a) = Array(a)

"""
    envelope(p, a)

Return the complex envelope at the nodes, inverting `coefficients`.
The values evaluate the trigonometric Fourier interpolant of [Canuto et al. (2006)](@cite:Canuto2006), p. 134, Eq. (3.4.6).

```jldoctest
julia> using WaveEnvelopes

julia> p = CubicSchroedinger(points=7);

julia> envelope(p, coefficients(p, x -> cis(x))) ≈ cis.(surface_nodes(p))
true
```
"""
envelope(p::Sea{T}, a) where T = (checkstate(p, a); transforms(T); bfft(host(a)))
