# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

# The strength of the interaction as a function of four wavenumbers with k + k₁ = k₂ + k₃.
abstract type Strength end
struct Natural <: Strength end                      # Zakharov's equation, after the cubic terms of the energy are gone
struct Compact <: Strength end                      # products of b, b_x and |∂x|
struct SuperCompact <: Strength end                 # products of √k b and its derivative
struct Water{T<:AbstractFloat} <: Strength          # the strength of the water itself at any depth
    depth::T
    gravity::T
    sums::Vector{Matrix{T}}                         # its values for the waves of the equation, see sums.jl
end
Base.:(==)(s::Water, r::Water) = s.depth == r.depth && s.gravity == r.gravity
Base.hash(s::Water, h::UInt) = hash(s.depth, hash(s.gravity, hash(:Water, h)))
Base.deepcopy_internal(s::Water, ::IdDict) = s      # the values never change

# Near a carrier κ the strength is S + P(k − k₂) + P(k − k₃) at the mean wavenumber of the four waves. Stokes' coefficient S and
# the answer P of the mean level and current to a group are kept with their derivatives in κ, which carry the first order in the band.
struct Narrow{T<:AbstractFloat} <: Strength
    κ::T
    elevation::Bool                                 # the state is the envelope of the elevation, not the canonical amplitude
    scale::T                                        # then a = √(g/2ω) A changes the strength by g/2ω
    shift::T                                        # and c/ω comes from the frequency under this root
    order::Int
    stokes::NTuple{2,T}
    depth::T
    gravity::T
    speed::NTuple{2,T}                              # group speed c
    drive::NTuple{2,T}                              # κ + c ω_d/g, with which a group drives the long waves
    slope::NTuple{2,T}                              # ω_d, the derivative of the frequency with respect to the depth
end

struct Train{T<:AbstractFloat,S<:Strength} <: Waves{T}
    length::T
    depth::T
    gravity::T
    waves::Int                                      # number of carrier waves in the period, zero without a carrier
    modes::UnitRange{Int}
    points::Int
    strength::S
    k::Vector{T}
    ω::Vector{T}
    damping::Vector{T}
    growth::Vector{T}
    noise::Vector{T}
    series::Vector{T}                               # powers of the frequency about the carrier, empty for the exact one
    regime_check::Symbol
end

# Coefficients of the frequency ω(κ + q) in powers of q. On finite depth the series of tanh follows from t′ = d(1 − t²).
function dispersion_series(κ::T, d, g, n) where T
    c = zeros(T, n+1)
    if isinf(d)
        c[1] = sqrt(g*κ)
        for j in 1:n
            c[j+1] = c[j]*(T(3)/2 - j)/(j*κ)
        end
        return c
    end
    t, r = zeros(T, n+2), zeros(T, n+1)
    t[1] = tanh(κ*d)
    for j in 0:n
        t[j+2] = d*((j == 0) - sum(i -> t[i+1]*t[j-i+1], 0:j))/(j+1)
        r[j+1] = g*(κ*t[j+1] + (j == 0 ? zero(T) : t[j]))
    end
    c[1] = sqrt(r[1])
    for j in 1:n
        c[j+1] = (r[j+1] - sum(i -> c[i+1]*c[j-i+1], 1:j-1; init=zero(T)))/2c[1]
    end
    return c
end

function Narrow(κ::T, d, g, order, elevation) where T
    ω, c, half = dispersion_series(κ, d, g, 2)
    if isinf(d)
        level = (zero(T), zero(T))
        stokes = (κ^3, 3κ^2)
    else
        σ, rest = tanh(κ*d), sech(κ*d)^2
        level = (g*κ^2*rest/2ω) .* (one(T), 2/κ - 2σ*d - c/ω)
        S = κ^3*(9σ^4 - 10σ^2 + 9)/8σ^3
        stokes = (S, 3S/κ + κ^3*(9σ^4 + 10σ^2 - 27)/8σ^4 * d*rest)
    end
    drive = (κ + c*level[1]/g, 1 + (2half*level[1] + c*level[2])/g)
    return Narrow{T}(κ, elevation, elevation ? g/2ω : one(T), elevation && order == 4 ? c/ω : zero(T), order,
                     order == 3 ? (stokes[1], zero(T)) : stokes, d, g, (c, 2half), drive, level)
end

# P and its derivative in κ, for the difference m of two wavenumbers
function long_waves(s::Narrow, m)
    iszero(m) && return zero(m), zero(m)
    (E, E′), (c, c′), (l, l′), g = s.drive, s.speed, s.slope, s.gravity
    if s.order == 3                                  # the limit of groups much longer than the depth
        isinf(s.depth) && return zero(m), zero(m)
        return -(g*E^2/(g*s.depth - c^2) + l^2/g)/2, zero(m)
    end
    isinf(s.depth) && return -s.κ^2*abs(m)/2, zero(m)
    gap = g*tanh(abs(m)*s.depth)/abs(m) - c^2
    gap > 0 || throw(ArgumentError("the band is too wide for this depth. The group reaches or exceeds the phase speed of a difference wave. Use fewer modes."))
    return -(g*E^2/gap + l^2/g)/2, -(g*E*E′/gap + g*(E/gap)^2*c*c′ + l*l′/g)
end

function strength(s::Water, k, k₁, k₂, k₃)
    min(k, k₁, k₂, k₃) > 0 || return zero(k)
    W = promote_type(typeof(k), Float64)
    return oftype(k, four_waves(W(k), W(k₁), W(k₂), W(k₃), W(s.depth), W(s.gravity)))
end
function strength(::Natural, k, k₁, k₂, k₃)
    l = min(k, k₁, k₂, k₃)
    return l > 0 ? l*sqrt(sqrt(k*k₁)*sqrt(k₂*k₃))*(sqrt(k*k₁) + sqrt(k₂*k₃))/2 : zero(l)
end
function strength(::SuperCompact, k, k₁, k₂, k₃)
    l = min(k, k₁, k₂, k₃)
    return l > 0 ? l*sqrt(k*k₁)*sqrt(k₂*k₃) : zero(l)
end
function strength(::Compact, k, k₁, k₂, k₃)
    l = min(k, k₁, k₂, k₃)
    h = k + k₁ - l
    return l > 0 ? l^2*h + (3l - h)*abs(k₂*k₃ - k*k₁)/4 : zero(l)
end
function strength(s::Narrow, k, k₁, k₂, k₃)
    min(k, k₁, k₂, k₃) > 0 || return zero(k)
    δ = (k + k₁ + k₂ + k₃)/4 - s.κ
    P, P′ = long_waves(s, k - k₂) .+ long_waves(s, k - k₃)
    return s.scale*(s.stokes[1] + P + δ*(s.stokes[2] + P′) - s.shift*(k₁ - s.κ)*s.stokes[1])
end

function water(length, gravity)
    length isa Real && isfinite(length) && length > 0 ||
        throw(ArgumentError("give a finite positive period length in metres (got $length)"))
    L = float(length)
    T = typeof(L)
    g = gravity === nothing ? standard_gravity(T) : parameter(T, :gravity, gravity)
    g > 0 || throw(ArgumentError("give a positive gravity (got $gravity)"))
    return L, g
end
checked(regime_check) = regime_check in (:strict, :warn, :off) ? regime_check :
    throw(ArgumentError("give regime_check = :strict, :warn or :off (got $regime_check)"))

# Three harmonics of the shortest wave fit on the nodes of the surface.
function nodes(points, last)
    least = 6last + 1
    points === nothing && return nextprod((2,3,5), least)
    points isa Integer && points >= least || throw(ArgumentError("give at least $least points, which carry three harmonics (got $points)"))
    return Int(points)
end

function Train(L::T, depth, g, waves, modes, points, strength, series, damping, growth, noise, regime_check) where T
    k = wavenumbers(L, modes)
    ω = [dispersion(series, x, 2T(π)/L*waves, depth, g) for x in k]
    all(isfinite, k) && all(isfinite, ω) || throw(ArgumentError("the frequencies overflow, change the period or use higher precision"))
    all(>(0), ω) || throw(ArgumentError(isempty(series) ?
        "a frequency underflowed, change the period or use higher precision" :
        "the Taylor dispersion gives a nonpositive frequency, use fewer modes or dispersion = :exact"))
    return Train(L, T(depth), g, waves, modes, nodes(points, last(modes)), strength, k, ω,
                 rates(damping,k,:damping), rates(growth,k,:growth), rates(noise,k,:noise), series, checked(regime_check))
end
wavenumbers(L, modes) = [2oftype(L, π)/L*j for j in modes]
dispersion(series, k, κ, d, g) = isempty(series) ? free_frequency(k, d, g) : evalpoly(k - κ, series)

"""
    DyachenkoZakharov(; length, modes, form=:supercompact, gravity=9.80665, damping=0, growth=0,
                       noise=0, points=nothing, regime_check=:strict)

Define the compact equation of Dyachenko and Zakharov for long and short gravity waves that run one way on deep water.
The period `length` is in metres and `gravity` in m/s². The waves have the numbers `modes` in the period, given as a range or
as the number of the last one.

```text
i dbₖ/dt = ωₖ bₖ + Σ Λ(k, k₁; k₂, k₃) b̄₁ b₂ b₃,   k + k₁ = k₂ + k₃,   Λ = √(k k₁ k₂ k₃) min(k, k₁, k₂, k₃)
```

The sum keeps the given waves and no others, which is the projection of the equation. This `Λ` belongs to the form `:supercompact` of
[Dyachenko, Kachulin, and Zakharov (2017)](@cite:Dyachenko2017), pp. 668–669, Eqs. (4.3)–(4.14).
The form `:compact` follows [Dyachenko and Zakharov (2011)](@cite:Dyachenko2011), p. 704, with the factor and projection corrections
of [Dyachenko, Kachulin, and Zakharov (2013)](@cite:Dyachenko2013a), p. 3206, footnote 2 and Eqs. (3)–(7), and needs more transforms.
Both agree with [`Zakharov`](@ref) for waves that resonate and differ from it in the third order of the amplitude.

```jldoctest
julia> using WaveEnvelopes

julia> p = DyachenkoZakharov(length=1000, modes=64);

julia> frequency(p, p.k[10], 2.0) / p.ω[10] ≈ 1 + (p.k[10] * 2)^2 / 2
true
```
"""
function DyachenkoZakharov(; length, modes, form=:supercompact, gravity=nothing, damping=0, growth=0, noise=0,
                             points=nothing, regime_check=:strict)
    L, g = water(length, gravity)
    form in (:supercompact, :compact) || throw(ArgumentError("give form = :supercompact or :compact (got $form)"))
    return Train(L, oftype(L, Inf), g, 0, numbers(modes), points, form == :compact ? Compact() : SuperCompact(), typeof(L)[],
                 damping, growth, noise, regime_check)
end
function numbers(modes)
    j = modes isa Integer ? (1:Int(modes)) : modes
    j isa AbstractUnitRange{<:Integer} && !isempty(j) && first(j) >= 1 ||
        throw(ArgumentError("give the wave numbers as a positive integer or a range such as 10:200 (got $modes)"))
    return Int(first(j)):Int(last(j))
end

"""
    Zakharov(; length, modes, depth=Inf, gravity=9.80665, damping=0, growth=0, noise=0,
              points=nothing, regime_check=:strict)

Define the reduced equation of Zakharov for long and short gravity waves that run one way on water of any constant `depth`.
The period `length` and the `depth` are in metres. The waves have the numbers `modes` in the period, given as a
range or as the number of the last one.

```text
i dbₖ/dt = ωₖ bₖ + Σ Λ(k, k₁; k₂, k₃) b̄₁ b₂ b₃,   k + k₁ = k₂ + k₃,   ωₖ² = g k tanh(k depth)
```

The reduced four-wave equation was derived in [Zakharov (1968)](@cite:Zakharov1968), p. 192, Eqs. (2.3)–(2.4), and the strength `Λ` comes
from the energy of the water without a further approximation in the symmetric Hamiltonian form of [Krasitskii (1994)](@cite:Krasitskii1994),
p. 7, Eq. (2.23), and p. 11, Eq. (3.25). The call [`interaction`](@ref) returns it. The sum keeps the given waves and no others. The mean level and the mean current stay zero.
At finite depth a wide sea also sends a weak wave back, and the equation leaves it out.

On deep water the cubic term takes eight transforms. A finite depth needs the sum over all quartets, with a memory and a time that
grow with the cube of the number of waves. For 256 waves they are 23 MB and half a millisecond.

On a depth of 30 m the sign of `Λ` for near neighbours changes at a wave length of 138 m, matching the critical relative depth `κd ≈ 1.363` of [Whitham (1967)](@cite:Whitham1967), p. 410, and [Janssen and Onorato (2007)](@cite:Janssen2007a), p. 2394, Eq. (34). Shorter waves gather in groups and longer ones do not.

```jldoctest
julia> using WaveEnvelopes

julia> p = Zakharov(length=1000, modes=32, depth=30);

julia> interaction(p, p.k[4], p.k[6], p.k[5]) < 0 < interaction(p, p.k[9], p.k[11], p.k[10])
true
```
"""
function Zakharov(; length, modes, depth=Inf, gravity=nothing, damping=0, growth=0, noise=0, points=nothing, regime_check=:strict)
    L, g = water(length, gravity)
    depth isa Real && depth > 0 || throw(ArgumentError("give a positive depth in metres or Inf (got $depth)"))
    d, j = oftype(L, depth), numbers(modes)
    memory = Base.length(j)^3/6*sizeof(L)                         # of the strengths at finite depth, in bytes
    isinf(d) || memory < Sys.total_memory()/8 ||
        throw(ArgumentError("the strengths of $(Base.length(j)) waves at finite depth take $(round(memory/2^30, sigdigits=2)) GB, give fewer modes"))
    s = isinf(d) ? Natural() : Water(d, g, sums(wavenumbers(L, j), d, g))
    return Train(L, d, g, 0, j, points, s, typeof(L)[], damping, growth, noise, regime_check)
end

"""
    Dysthe(; length, waves, modes, depth=Inf, form=:hamiltonian, order=4, dispersion=nothing, gravity=9.80665,
            damping=0, growth=0, noise=0, points=nothing, regime_check=:strict)

Define the equation of Dysthe for a group of gravity waves on water of any constant `depth`. The period `length` in
metres holds `waves` waves of the carrier, and the equation keeps an odd number `modes` of waves about it. With the carrier
wavenumber `κ` and frequency `ω`, the field `A(x, t)` in metres gives the elevation `Re(A exp(iκx))` of the free waves. On deep water it obeys

```text
A_t + iΩ(κ − i∂ₓ)A + (i/2)ωκ²|A|²A + (3/2)ωκ|A|²A_x + (1/4)ωκ A² Ā_x − (i/2)ωκ A |∂ₓ||A|² = 0
```

with the exact frequency `Ω(k)` of [Trulsen et al. (2000)](@cite:Trulsen2000), pp. 2433–2434, Eqs. (12)–(13) and (19)–(22), built on the fourth-order envelope terms of [Dysthe (1979)](@cite:Dysthe1979), pp. 107–109, and the elevation-amplitude sign established in [Hogan (1985)](@cite:Hogan1985), pp. 364 and 371–372. This is the form `:elevation`, which conserves only the mean of `|A|²`. The form `:hamiltonian` describes
the same waves to the same order and also conserves energy and momentum, after [Gramstad and Trulsen (2011)](@cite:Gramstad2011), p. 417, Eqs. (4.11)–(4.12). It holds at any depth.

With `order = 3` only the first cubic term remains, together with the mean flow under the group at finite depth, recovering the finite-depth cubic
Schrödinger equation of [Hasimoto and Ono (1972)](@cite:Hasimoto1972), p. 807, Eqs. (4.6)–(4.7). The `dispersion` is `:exact` or the highest power of the bandwidth to keep. The default
(`nothing`) selects `:exact` for `order = 4` and quadratic dispersion (`2`) for `order = 3`.
The band must give positive frequencies. At finite depth the fourth-order equation also requires every nonzero
difference wave to have a phase speed greater than the group speed. If either condition fails, reduce `modes`.

```jldoctest
julia> using WaveEnvelopes

julia> p = Dysthe(length=5000, waves=50, modes=33, depth=20);

julia> a = coefficients(p, x -> 1 + 0.1cos(2π * x / 5000));

julia> envelope(p, a)[1] ≈ 1.1
true
```
"""
function Dysthe(; length, waves, modes, depth=Inf, form=:hamiltonian, order=4, dispersion=nothing, gravity=nothing,
                  damping=0, growth=0, noise=0, points=nothing, regime_check=:strict)
    L, g = water(length, gravity)
    T = typeof(L)
    waves isa Integer && waves >= 1 || throw(ArgumentError("give a positive integer number of carrier waves (got $waves)"))
    modes isa Integer && isodd(modes) && 3 <= modes < 2waves ||
        throw(ArgumentError("give an odd number of modes from 3 to $(2waves-1), so that all waves run one way (got $modes)"))
    order in (3, 4) || throw(ArgumentError("give order = 3 or 4 (got $order)"))
    depth isa Real && depth > 0 || throw(ArgumentError("give a positive depth in metres or Inf (got $depth)"))
    form in (:hamiltonian, :elevation) || throw(ArgumentError("give form = :hamiltonian or :elevation (got $form)"))
    form == :elevation && isfinite(depth) &&
        throw(ArgumentError("the form :elevation holds on deep water, use :hamiltonian for a finite depth"))
    κ, d = 2T(π)/L*waves, T(depth)
    checkdepth(κ*d, checked(regime_check))
    n = something(dispersion, order == 3 ? 2 : :exact)
    n == :exact || n isa Integer && 2 <= n <= 20 ||
        throw(ArgumentError("give dispersion = :exact or an integer from 2 to 20 (got $dispersion)"))
    series = n == :exact ? T[] : dispersion_series(κ, d, g, Int(n))
    half = Int(modes) ÷ 2
    strength = Narrow(κ, d, g, Int(order), form == :elevation)
    # tanh(md)/m decreases with m. The largest difference tests the entire band.
    isfinite(d) && order == 4 && long_waves(strength, 2T(π)/L * (2half))
    return Train(L, d, g, Int(waves), Int(waves)-half:Int(waves)+half, points, strength,
                 series, damping, growth, noise, regime_check)
end

function checkdepth(x, regime_check)
    (regime_check == :off || x >= 1) && return nothing
    text = "The depth is $(round(Float64(x), sigdigits=3)) over the wavenumber of the carrier. "
    if x < 1/2
        text *= "The mean flow under a group is no longer small there. Use an equation of long waves or a solver of the full equations of water."
        regime_check == :strict && throw(RegimeValidityError(text * " Pass regime_check = :warn to run it all the same."))
    else
        text *= "An envelope equation needs very gentle waves in such shallow water. Compare with a solver of the full equations of water."
    end
    @warn text
    return nothing
end

function Base.show(io::IO, p::Train)
    s = p.strength
    name = s isa Narrow ? (s.order == 3 ? "Schrödinger equation" : "Dysthe equation") :
           s isa Union{Natural,Water} ? "Zakharov equation" : "Equation of Dyachenko and Zakharov"
    print(io, name, " for the waves ", first(p.modes), " to ", last(p.modes), " in ", p.length, " m")
    p.waves > 0 && print(io, " about the carrier ", p.waves)
    print(io, isinf(p.depth) ? " on deep water" : " on a depth of $(p.depth) m")
end

domain(p::Train) = PeriodicBoxDomain(p.length, p.points; depth=p.depth, gravity=p.gravity)
surface_representation(::Train) = EnvelopeSurface()
surface_nodes(p::Train) = collect((p.length / p.points) .* (0:p.points-1))

hamiltonian_form(p::Train) = !(p.strength isa Narrow) || !p.strength.elevation
carrier(p::Train) = 2oftype(p.length, π)/p.length*p.waves

# The complex amplitude of the elevation in metres over the amplitude in the state
metres(p::Train, k) = hamiltonian_form(p) ? sqrt(2free_frequency(k, p.depth, p.gravity)/p.gravity) : one(k)
interaction_term(p::Train) = p.strength isa Water ? Sums(p) : Quartets(p)
conservative(p::Train) = hamiltonian_form(p)
