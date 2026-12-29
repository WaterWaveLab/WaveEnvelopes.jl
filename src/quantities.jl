# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

function hamiltonian(c, a)
    p = c.sea
    linear = sum(j -> p.ω[j]*abs2(a[j]), eachindex(a))
    iszero(p.λ) && return linear
    v = field!(c, a)
    return linear + p.λ/2 * (sum(z -> abs2(z)^2, v)/length(v))
end
energy(p::Waves, a) = (checkstate(p,a); conservative(p) || no_energy(); hamiltonian(interaction_term(p), host(a)))
momentum(p::Waves, a) = (checkstate(p,a); conservative(p) || no_energy(); sum(p.k .* abs2.(host(a))))
no_energy() = throw(ArgumentError("the form :elevation of the Dysthe equation conserves the action alone, use form = :hamiltonian"))

# The quartic part V of the energy has the derivative F with respect to conj(a), and conj(a)⋅F = 2V.
function hamiltonian(c::Interaction, a)
    F = cubic!(c.transfer, a, c)
    return sum(j -> c.train.ω[j]*abs2(a[j]) + real(conj(a[j])*F[j])/2, eachindex(a))
end

"""
    conserved_quantities(p, a)

Return the action, momentum and Hamiltonian energy per unit length.
These are instantaneous values even when forcing changes them, implementing the conserved Hamiltonian invariants of [Zakharov (1968)](@cite:Zakharov1968), p. 190, [Zakharov and Shabat (1972)](@cite:Zakharov1972), p. 68, [Faddeev and Takhtajan (2007)](@cite:Faddeev1987), pp. 11–12, [Majda, McLaughlin, and Tabak (1997)](@cite:Majda1997), p. 12, and [Gramstad and Trulsen (2011)](@cite:Gramstad2011), p. 417. The quartic energy is evaluated on a zero-padded grid without aliasing, extending the dealiasing rule of [Canuto et al. (2006)](@cite:Canuto2006), pp. 133–135. For waves in metres the energy of `Dysthe`, `DyachenkoZakharov` and `Zakharov` is that of the water divided by the density, in m³/s². Model-specific field names and units across the library are: `(action, momentum, energy)` for `CubicSchroedinger`, `MajdaMcLaughlinTabak`, `Dysthe` (`:hamiltonian`), `DyachenkoZakharov`, `Zakharov`, `DaveyStewartson` (area averages in m², m, m²/s), `VorticityEnvelope` and `CapillaryGravityNLS`; `(action_flux, momentum_flux, energy_flux)` for `SpatialDysthe` (`:hamiltonian`) and `SpatialZakharov`; `(action_flux,)` for `ShoalingDysthe` and `:elevation` `SpatialDysthe`; `(action_A, action_B, action, momentum, energy)` for `CrossingSeas`; `(action, action_flux)` for collinear `CurrentEnvelope` (pass `fetch=x`); `(manley_rowe, momentum, energy)` for `WiltonRipple`; and `(action, mass, momentum, energy)` for `LongShortResonance`. The form `:elevation` of `Dysthe` returns `(action,)` alone.

```jldoctest
julia> using WaveEnvelopes

julia> p = CubicSchroedinger(points=9);

julia> conserved_quantities(p, coefficients(p, 1))
(action = 1.0, momentum = 0.0, energy = -0.5)
```
"""
function conserved_quantities(p::Waves, a)
    checkstate(p,a)
    b = host(a)
    action = sum(abs2,b)
    conservative(p) || return (; action)
    return (; action, momentum=sum(p.k .* abs2.(b)), energy=hamiltonian(interaction_term(p),b))
end

"""
    budget(p, a)

Return net rates `action` and `energy` per unit length and their separate
`growth`, `damping` and `noise` terms. Add growth and noise and subtract
damping, following the modal forcing and dissipation framework of
[Majda, McLaughlin, and Tabak (1997)](@cite:Majda1997), p. 16, Eq. (2.11), and
[Zakharov et al. (2001)](@cite:Zakharov2001), pp. 591–592. The energy loss can
be negative for an indefinite Hamiltonian. Net rates carry the rounding error
of the largest mode that enters them, so that a small difference between gain
and loss of large modes can be lost. Noise contributes the conditional mean
drift from Itô's formula ([Gardiner (2004)](@cite:Gardiner2004), pp. 95–96,
Eq. (4.3.18)) for independent circular complex Brownian motions with unit
variance per unit time. The form `:elevation` of the Dysthe equation has the
action only.

```jldoctest
julia> using WaveEnvelopes

julia> p = CubicSchroedinger(points=7, damping=0.25);

julia> budget(p, coefficients(p, 1)).action
-0.5
```
"""
function budget(p::Waves, a)
    checkstate(p,a)
    b = host(a)
    power = abs2.(b)
    action(q) = 2sum(q .* power)
    net, input = p.growth .- p.damping, sum(abs2, p.noise)       # small rates survive between large ones that cancel
    conservative(p) || return (; action=action(net) + input, growth=(; action=action(p.growth)),
                               damping=(; action=action(p.damping)), noise=(; action=input))
    N = similar(b)
    interaction_term(p)(N,b,0)
    projection = real.(conj.(p.ω .* b .+ im .* N) .* b)
    rates(q) = (action=action(q), energy=2sum(q .* projection))
    noise = (action=input, energy=sum(j -> p.ω[j]*p.noise[j]*p.noise[j], eachindex(p.k)) + noise_work(p, b))
    total = rates(net)
    return (; action=total.action + noise.action, energy=total.energy + noise.energy,
            growth=rates(p.growth), damping=rates(p.damping), noise)
end

# What the noise adds to the quartic energy on average
function noise_work(p::Sea, b)
    (iszero(p.λ) || all(iszero, p.noise)) && return zero(p.λ)
    # Either filtered norm can overflow when squared, even when their product is small.
    r = norm(p.s .* b) * norm(p.s .* p.noise)
    return 2p.λ*r*r
end
function noise_work(p::Train{T}, b) where T
    total, K = zero(T), eachindex(p.k)
    for j in K
        iszero(p.noise[j]) && continue
        total += 2sum(l -> strength(p.strength, p.k[j], p.k[l], p.k[j], p.k[l])*abs2(p.noise[j]*b[l]), K)
    end
    return total
end

"""
    transfer(p, a)

Return the rate at which the cubic interaction changes the action `|aₖ|²` of
each mode, in the order of `p.k`. The entries add up to zero. The interaction
carries the action `-sum(r[abs.(p.k) .< b])` per unit time out of the band
`|k| < b`, where `r = transfer(p, a)`, measuring the spectral cascade fluxes
analysed in [Zakharov, L'vov, and Falkovich (1992)](@cite:Zakharov1992), pp. 86
and 95, and [Zakharov et al. (2001)](@cite:Zakharov2001), pp. 577–581. The band
loses quadratic energy at the rate `-sum((p.ω .* r)[abs.(p.k) .< b])`, to the
other modes and to the quartic part of the energy. Average `r` over a
stationary run first.

```jldoctest
julia> using WaveEnvelopes

julia> p = MajdaMcLaughlinTabak(points=31);

julia> r = transfer(p, coefficients(p, x -> cis(3x) + cis(4x + 1)/2 + cis(5x)/3));

julia> abs(sum(r)) < 1e-14 < maximum(abs, r)
true
```
"""
function transfer(p::Waves, a)
    checkstate(p,a)
    b = host(a)
    N = similar(b)
    interaction_term(p)(N,b,0)
    return 2 .* real.(conj.(b) .* N)
end

"""
    frequency(p, k, A)

Return the angular frequency of the unforced wave `A exp(i(kx − Ωt))`
with real amplitude `A`. The mean uses the same multiplier as the solver,
giving the nonlinear dispersion shift of [Majda, McLaughlin, and Tabak (1997)](@cite:Majda1997),
p. 11, for dimensionless seas. For waves in metres `A` is the amplitude of the
elevation of the free wave, returning the third-order Stokes frequency shift
on deep water ([Craik (2005)](@cite:Craik2005), p. 32, Eq. (4a)) or on finite
depth ([Whitham (1974)](@cite:Whitham1974), p. 474, Eq. (13.123)).

```jldoctest
julia> using WaveEnvelopes

julia> frequency(MajdaMcLaughlinTabak(points=15), 4, 1) ≈ 2.25
true
```
"""
function frequency(p::Sea{T}, k, A) where T
    q, a = parameter(T,:k,k), parameter(T,:A,A)
    ω = p.c*abs(q)^p.α
    (iszero(p.λ) || iszero(a)) && return ω
    s = weight(q,p.β)
    b = s*(s*a)
    return ω + p.λ*b*b
end

"""
    sideband_growth(p, k, K, A)

Return the exponential growth rate for the unforced carrier of angular
wavenumber `k` and real amplitude `A` perturbed at `k ± K`. Return zero
for a stable pair. This continuum calculation evaluates the modulational
instability of [Benjamin and Feir (1967)](@cite:Benjamin1967a), p. 428,
Eq. (54), [Lighthill (1965)](@cite:Lighthill1965), pp. 275–276, and
[Zakharov (1968)](@cite:Zakharov1968), p. 193, Eq. (3.9), together with the
fourth-order deep-water correction of [Dysthe (1979)](@cite:Dysthe1979),
p. 110, and the finite-depth threshold of [Whitham (1967)](@cite:Whitham1967),
p. 410, and [Hasimoto and Ono (1972)](@cite:Hasimoto1972), p. 808, without
truncating the modes. It takes more digits where dispersion and interaction
nearly balance. Terms that agree to sixty times the digits of the arguments count as equal.

Model-specific signatures across the library are `sideband_growth(p, k, K, A)` for `CubicSchroedinger`, `MajdaMcLaughlinTabak`, `Dysthe`, `DyachenkoZakharov` and `Zakharov`; `sideband_growth(p, (Kx, Ky), A)` for `DaveyStewartson`; `sideband_growth(p, ω, Ω, A)` (or `sideband_growth(p, Ω, A)` at the carrier) for `SpatialDysthe` and `SpatialZakharov`; `sideband_growth(p, K, (A0, B0))` for `CrossingSeas` (with pair `K` in 2D); `sideband_growth(p, K, A)` for `VorticityEnvelope`, `ViscousWindDysthe` and `CapillaryGravityNLS`; and `sideband_growth(p, Ω, A; fetch=x)` for collinear `CurrentEnvelope`. Variable-bed `ShoalingDysthe` and the quadratic resonant systems (`WiltonRipple`, `LongShortResonance`) do not expose a single-carrier `sideband_growth` method.

```jldoctest
julia> using WaveEnvelopes

julia> sideband_growth(CubicSchroedinger(points=15), 0, 1, 1) ≈ sqrt(3)/2
true
```
"""
function sideband_growth(p::Sea{T}, k, K, A) where T
    q, h, a = parameter(T,:k,k), parameter(T,:K,K), parameter(T,:A,A)
    # Unless β is zero, a carrier or a sideband at zero takes no part.
    (iszero(h) || !iszero(p.β) && (iszero(q) || abs(q) == abs(h))) && return zero(T)
    # The pair grows when D − B and D + B have opposite signs, where D is the average of D₊ and D₋ and B couples them. Both are
    # sums whose terms can cancel. The digits are doubled until what remains has all the digits of the arguments.
    digits = maximum(precision, (one(T), q, h, a))
    for j in 1:6
        bits = 64 + 2^j*digits
        rate = setprecision(BigFloat, bits) do
            (lower, upper), sizes = pair_factors(BigFloat.((q, h, a, p.α, -BigFloat(p.β)/4, p.c, p.λ))...)
            known = abs(lower) >= ldexp(sizes[1], digits + 32 - bits) && abs(upper) >= ldexp(sizes[2], digits + 32 - bits)
            return known ? sqrt(max(zero(lower), -lower*upper)) : nothing
        end
        rate === nothing || return T(rate + 0)      # the sum rounds a BigFloat to the precision of the caller
    end
    return zero(T)
end

# The factors D − B and D + B, and for each of them the sum of the moduli of its terms.
function pair_factors(q, h, a, α, m, c, λ)
    if iszero(q) || abs(q) == abs(h)                # then β is zero and all weights are one
        terms, B = c .* (abs(q+h)^α/2, abs(q-h)^α/2, -abs(q)^α), λ*a^2
    else
        # With r = h/q and half the sum S and half the difference W of log|1 + r| and log|1 − r|, the average of |1 ± r|^α is
        # exp(αS) cosh(αW). To subtract one without losing digits takes one form at small r and another near |r| = 1.
        r, b = h/q, λ*a^2*abs(q)^(4m)
        S = abs(r) < 1 ? log1p(-r^2)/2 : log(r^2 - 1)/2
        W = atanh(abs(r) < 1 ? r : inv(r))
        # The product of the relative weights can be much smaller than one.
        # Recovering it from 1 + expm1 loses its significant digits.
        w, e = exp(2m*S), expm1(2m*S)
        waves = 2abs(r) < 1 ? (expm1(α*S)*cosh(α*W), 2sinh(α*W/2)^2) : (expm1(α*(S+W))/2, expm1(α*(S-W))/2)
        terms, B = ((c*abs(q)^α .* waves)..., (b .* (4w*sinh(m*W)^2, e))...), b*w
    end
    lower, size = sum(terms), sum(abs, terms)
    return (lower, lower + 2B), (size, size + 2abs(B))
end

free(p::Train, k) = dispersion(p.series, k, carrier(p), p.depth, p.gravity)
function frequency(p::Train{T}, k, A) where T
    q, a = parameter(T,:k,k), parameter(T,:A,A)
    q > 0 || throw(ArgumentError("give a positive wavenumber (got $k)"))
    return free(p, q) + strength(p.strength, q, q, q, q)*abs2(a/metres(p, q))
end

function sideband_growth(p::Train{T}, k, K, A) where T
    q, h, a = parameter(T,:k,k), abs(parameter(T,:K,K)), parameter(T,:A,A)
    q > 0 || throw(ArgumentError("give a positive wavenumber (got $k)"))
    (iszero(h) || iszero(a) || h >= q) && return zero(T)          # the lower neighbour would run the other way
    # The symmetric frequency difference is of order (h/q)². Keep the bits it loses even
    # for separations far smaller than the spacing of the grid.
    bits = 2maximum(precision, (one(T), q, h, a)) + 64 + 2max(0, exponent(q) - exponent(h))
    rate = setprecision(BigFloat, bits) do
        x, y = BigFloat(q), BigFloat(h)
        upper, lower, power = x + y, x - y, abs2(BigFloat(a)/metres(p, x))
        Λ(κ...) = strength(p.strength, κ...)
        shift(κ) = free(p, κ) + 2Λ(κ, x, κ, x)*power
        D = (shift(upper) + shift(lower))/2 - free(p, x) - Λ(x, x, x, x)*power
        return sqrt(max(zero(D), Λ(upper, lower, x, x)*Λ(lower, upper, x, x)*power^2 - D^2))
    end
    return T(rate + 0)
end

"""
    interaction(p, k, k₁, k₂)
    interaction(k, k₁, k₂; depth = Inf, gravity = 9.80665)

Return the strength `Λ` in m⁻³ of the interaction of the four waves `k + k₁ = k₂ + k₃`. The first call gives the strength that a
`Dysthe`, `DyachenkoZakharov` ([Dyachenko, Kachulin, and Zakharov (2017)](@cite:Dyachenko2017), p. 669) or `Zakharov` ([Zakharov (1968)](@cite:Zakharov1968), p. 192) equation uses for waves that run to the right. It returns zero if any of
the four wavenumbers is nonpositive. The second gives the strength of
the water itself at any depth, for wavenumbers that are numbers of either sign or vectors in the horizontal plane. Then a single wave of the
amplitude `a` has the frequency `ω + gΛa²/(2ω)`. The symmetric Hamiltonian strength of [Krasitskii (1994)](@cite:Krasitskii1994), p. 11, Eq. (3.25), is `Λ/(4π²)`.

Mean level and mean current stay zero, so that a pair with `k = k₂` or `k = k₃` drives no long wave.
At finite depth even a small nonzero difference can drive a current, producing the zero-difference jump analysed in [Janssen and Onorato (2007)](@cite:Janssen2007a), p. 2394, Eq. (34), [Gramstad (2014)](@cite:Gramstad2014), pp. 255–256, and [Pezzutto and Shrira (2023)](@cite:Pezzutto2023), pp. 7–8. Pass distinct
wavenumbers at sufficient precision to resolve the difference.

```jldoctest
julia> using WaveEnvelopes

julia> interaction(2.0, 1.0, 1.5) ≈ (sqrt(2) + 1.5) / 2 * sqrt(sqrt(2) * 1.5)
true
```
"""
function interaction(p::Train{T}, k, k₁, k₂) where T
    x, y, z = parameter(T,:k,k), parameter(T,:k₁,k₁), parameter(T,:k₂,k₂)
    return strength(p.strength, x, y, z, fourth(x, y, z))
end
function interaction(k, k₁, k₂; depth=Inf, gravity=nothing)
    x, y, z = float.((k, k₁, k₂))
    d = norm(x) + norm(y) + norm(z) + one(depth)/one(depth)
    T = typeof(d)
    g = gravity === nothing ? standard_gravity(T) : T(gravity)
    T(depth) > 0 && isfinite(g) && g > 0 && isfinite(d) ||
        throw(ArgumentError("give finite wavenumbers, a positive depth and a positive gravity of finite magnitude"))
    W = promote_type(T, Float64)
    a, b, c = W.(x), W.(y), W.(z)
    return T(four_waves(a, b, c, fourth(a, b, c), W(depth), W(g)))
end
fourth(k, k₁, k₂) = k₂ == k ? k₁ : k₂ == k₁ ? k : k + k₁ - k₂
