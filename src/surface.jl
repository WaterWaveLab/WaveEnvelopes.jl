# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

# The amplitudes give the linear fields η′ and Ψ′ of free waves. The surface follows from them by a flow over one unit of its
# parameter, which adds the bound waves. On deep water it is Burgers' equation for the conjugate fields, solved by characteristics.
# At finite depth its rate is the second order that each pair of waves drives, and the flow is computed.
struct Bound{T}
    ω::Vector{T}
    slowness::Vector{T}                             # k/ω
    weight::Vector{T}                               # √(ω/(2scale))/tanh(kd)
    scale::T
    G::Vector{T}
    step::T
    gravity::T
    free::Vector{Complex{T}}                        # weighted amplitudes of the waves −M, …, M
    conjugate::Vector{Complex{T}}                   # and of their conjugates, in the order of the wavenumber of the field
end
function Bound(p::Train{T}, M) where T
    step = 2T(π)/p.length
    k = step .* (1:M)
    τ = [tanh(x*p.depth) for x in k]
    G = k .* τ
    ω = sqrt.(p.gravity .* G)
    # When (kd)² is below roundoff, use the same long-wave slowness for all such modes.
    cutoff = sqrt(eps(T))
    r = [z < cutoff ? inv(sqrt(p.gravity*p.depth)) : x/w for (x, w, z) in zip(k, ω, τ)]
    # At fixed second-harmonic share the elevation shrinks as d³. Keep its pair products on that scale.
    scale = first(τ)
    return Bound(ω, r, sqrt.(ω ./ (2scale)) ./ τ, scale, G, step, p.gravity, zeros(Complex{T}, 2M+1), zeros(Complex{T}, 2M+1))
end

# The entries of c are the waves 1, …, M to the right and then 1, …, M to the left.
# Write τᵢ = tanh(|kᵢ|d), rᵢ = kᵢ/ωᵢ with k₂ signed, and ν = ω₁ + tω₂.
# The addition formula for tanh gives gG(q) − ν² = sign(k₂) τ₁τ₂ ((g(r₁ − t r₂))² − gG(q)).
# The weights absorb 1/(τ₁τ₂) before the waves multiply. This avoids subtracting nearly equal squares in shallow water.
function (s::Bound)(dc, c, t)
    M, g = length(s.ω), s.gravity
    P, Q, zero_wave = s.free, s.conjugate, M + 1
    @inbounds for m in 1:M
        w = s.weight[m]
        P[zero_wave+m], P[zero_wave-m] = w*c[m], w*c[M+m]
        Q[zero_wave+m], Q[zero_wave-m] = w*conj(c[M+m]), w*conj(c[m])
    end
    @inbounds for j in 1:M
        q, G = s.step*j, s.G[j]
        Gg = G/g
        e = u = zero(eltype(c))
        for m in cld(j,2):M
            n = j - m
            n == 0 && continue
            ω₁, ω₂, r₁, r₂ = s.ω[m], s.ω[abs(n)], s.slowness[m], copysign(s.slowness[abs(n)], n)
            half = copysign(m == n ? s.scale/2 : s.scale, n)
            P₁, P₂, Q₁, Q₂ = P[zero_wave+m], P[zero_wave+n], Q[zero_wave+m], Q[zero_wave+n]
            Y₀ = g*r₁*r₂ + ω₁*ω₂/g
            for (sign, X, Y) in ((1, P₁*P₂, Q₁*Q₂), (-1, P₁*Q₂, Q₁*P₂))
                ν = ω₁ + sign*ω₂
                x, y = q*(r₁ + sign*r₂) - Gg*ν, -sign*Y₀
                D = half/((g*(r₁ - sign*r₂))^2 - g*G)
                e += D*(G*y - ν*x)*(X + Y)
                u += D*(g*x - ν*y)*(X - Y)
            end
        end
        a, b = e*sqrt(g/2s.ω[j]), u*sqrt(s.ω[j]/2g)
        dc[j], dc[M+j] = a - b, conj(a + b)
    end
    return nothing
end
function bind!(c, p::Train{T}, direction) where T
    M = length(c)÷2
    evolve!(c, SemilinearProblem(Bound(p, M)), T(direction); method=LawsonVerner(8), rtol=max(eps(T)^(2//3), T(1)/10^14))
    return c
end

# The elevation of the second order over that of the free waves, both as root mean squares. For one wave on deep water it is ka/2.
function bound_share(p::Train{T}, a) where T
    M = bandwidth(p)
    c = place!(zeros(Complex{T}, 2M), p, canonical(p, a))
    scale = maximum(abs, c)
    iszero(scale) && return scale
    d = similar(c)
    Bound(p, M)(d, c, 0)
    e = elevation_part.(Ref(p), (2T(π)/p.length) .* (1:M))
    level(v) = norm(e .* ((view(v, 1:M) .+ conj.(view(v, M+1:2M))) ./ scale))
    return level(d)/level(c)
end

# Coefficients 1, …, M of f along the characteristics x − F(x), divided by the wavenumber
function along(p::Train{T}, F, f, M) where T
    step, N = 2T(π)/p.length, length(F)
    z = [cis(step*y - 2T(π)*j/N) for (j, y) in zip(0:N-1, F)]
    power = f === nothing ? fill(one(eltype(z)), N) : complex.(f)
    out = similar(z, M)
    for m in 1:M
        power .*= z
        out[m] = sum(power)/(N*step*m)
    end
    return out
end

# Values of the real field with the coefficients v of its waves 1, 2, …, on the nodes or on more points
function real_field(p::Train{T}, v, points=p.points) where T
    transforms(T)
    f = zeros(Complex{T}, points)
    f[2:length(v)+1] .= v
    return 2 .* real.(bfft(f))
end
fine(p::Train) = 3p.points                         # no harmonic of a gentle wave folds back into the band
bandwidth(p::Train) = (p.points - 1)÷2
elevation_part(p, k) = sqrt(free_frequency(k, p.depth, p.gravity)/2p.gravity)
potential_part(p, k) = sqrt(p.gravity/2free_frequency(k, p.depth, p.gravity))
canonical(p::Train, a) = hamiltonian_form(p) ? host(a) : host(a) .* sqrt.(p.gravity ./ 2free_frequency.(p.k, p.depth, p.gravity))
place!(v, p::Train, b) = (v[p.modes] .= b; v)

function surface(p::Train{T}, a) where T
    checkstate(p, a)
    b, M = canonical(p, a), bandwidth(p)
    if isinf(p.depth)
        η, slope = zeros(Complex{T}, last(p.modes)), zeros(Complex{T}, last(p.modes))
        place!(η, p, -im .* elevation_part.(Ref(p), p.k) .* b)                              # conjugate fields
        place!(slope, p, -im .* p.k .* potential_part.(Ref(p), p.k) .* b)
        F, G = real_field(p, η, fine(p)), real_field(p, slope, fine(p))
        return real_field(p, along(p, F, nothing, M)), real_field(p, along(p, F, G, M))
    end
    c = bind!(place!(zeros(Complex{T}, 2M), p, b), p, 1)
    k = (2T(π)/p.length) .* (1:M)
    right, left = view(c, 1:M), conj.(view(c, M+1:2M))
    return real_field(p, elevation_part.(Ref(p), k) .* (right .+ left)),
           real_field(p, -im .* potential_part.(Ref(p), k) .* (right .- left))
end

"""
    surface_elevation(p, a)

Return the elevation of the water in metres at `surface_nodes(p)` for the amplitudes `a` of a `Dysthe`, `DyachenkoZakharov` or
`Zakharov` equation. The bound waves of the second and third order are included via the Burgers-flow normal-form transformation of [Craig and Sulem (2016)](@cite:Craig2016a), Theorem 3.9, on deep water and the corresponding canonical flow at finite depth, and the mean level is zero. At finite depth a group
lowers the level beneath it (following [Longuet-Higgins and Stewart (1962)](@cite:Longuet-Higgins1962a), p. 490, Eqs. (3.22)–(3.26)) and slowly turns the phase of its crests. Both are included as well.

```jldoctest
julia> using WaveEnvelopes

julia> p = DyachenkoZakharov(length=100, modes=8);

julia> η = surface_elevation(p, coefficients(p, x -> 2cis(2π * x / 100)));

julia> round.(extrema(η); digits=2)
(-1.88, 2.13)
```
"""
surface_elevation(p::Train, a) = first(surface(p, a))

"""
    surface_potential(p, a)

Return the velocity potential of the water at its surface in m²/s, at the nodes and for the equations of
[`surface_elevation`](@ref). Together with the elevation it forms the canonical surface pair of [Zakharov (1968)](@cite:Zakharov1968), p. 190, Eq. (1.6), reconstructed with bound waves via [Craig and Sulem (2016)](@cite:Craig2016a), Theorem 3.9, on deep water, so that a solver of the full equations of water can start from both fields.

```jldoctest
julia> using WaveEnvelopes

julia> p = DyachenkoZakharov(length=100, modes=8);

julia> ψ = surface_potential(p, coefficients(p, x -> 2cis(2π * x / 100)));

julia> length(ψ) == length(surface_nodes(p))
true
```
"""
surface_potential(p::Train, a) = last(surface(p, a))

# Half the complex amplitudes on the retained waves, after a look at what the band leaves out
function retain(p::Train{T}, right, others, what) where T
    kept = sum(abs2, view(right, p.modes))
    lost = max(sum(abs2, right) - kept, zero(kept)) + others
    share = iszero(lost) ? lost : lost/(kept + lost)
    check_band(p, share, what)
    return right[p.modes]
end
function check_band(p::Train{T}, share, what) where T
    if share > T(1)/100 && p.regime_check != :off
        text = "The equation keeps the waves $(first(p.modes)) to $(last(p.modes)) that run to the right, and " *
               "$(round(Float64(100share), sigdigits=2)) per cent of the $what lies outside. "
        p.regime_check == :strict && share > T(1)/10 &&
            throw(RegimeValidityError(text * "Give more modes, or pass regime_check = :warn to drop this part."))
        @warn text * "This part is dropped."
    end
    return nothing
end

"""
    coefficients(p, A)
    coefficients(p, η, ψ)

For a `Dysthe`, `DyachenkoZakharov` or `Zakharov` equation return the amplitudes of the free waves. Each argument is a function of
the position or a vector of values on `surface_nodes(p)`.

The complex field `A` in metres gives the elevation `Re(A exp(iκx))` of the free waves, converted to the canonical wave amplitudes of [Zakharov (1968)](@cite:Zakharov1968), p. 191, for Hamiltonian equations. The carrier wavenumber `κ` is zero unless `p`
is a Dysthe equation. A real `A` then stands for this elevation itself. The second call takes the elevation `η` and
the surface potential `ψ` of the water and removes the bound waves by inverting the normal-form flow of [Craig and Sulem (2016)](@cite:Craig2016a), Theorem 3.9, on deep water or its finite-depth counterpart, so that it inverts [`surface_elevation`](@ref) and
[`surface_potential`](@ref). The default warns if more than one per cent is lost and refuses losses above ten per cent.
The share is measured in mean square for the first call and in free wave energy for the second.

```jldoctest
julia> using WaveEnvelopes

julia> p = Zakharov(length=200, modes=2:9, depth=15);

julia> a = coefficients(p, x -> 0.5cis(0.1π * x / 2));

julia> b = coefficients(p, surface_elevation(p, a), surface_potential(p, a));

julia> isapprox(a, b; rtol=1e-8)
true
```
"""
function coefficients(p::Train{T}, A) where T
    values = samples(A, surface_nodes(p), :A)
    all(x -> x isa Number && isfinite(Complex{T}(x)), values) ||
        throw(ArgumentError("give finite complex values in metres representable in $T"))
    transforms(T)
    f = fft(Complex{T}.(values)) ./ p.points
    right = [f[mod(j - p.waves, p.points) + 1] for j in 1:bandwidth(p)]
    others = max(sum(abs2, f) - sum(abs2, right), zero(T))        # the mean and the waves that run to the left
    if p.waves == 0 && all(x -> x isa Real, values)               # a real signal holds each wave twice
        right .*= 2
        # Twice the mean square gives the squared complex amplitude. The mean
        # and the even grid's Nyquist mode each have only one Fourier entry.
        others = 2 * (abs2(f[1]) + (iseven(p.points) ? abs2(f[p.points÷2+1]) : zero(T)))
    end
    return retain(p, right, others, "field") ./ metres.(Ref(p), p.k)
end

function coefficients(p::Train{T}, η, ψ) where T
    fields = map((η, ψ), (:η, :ψ)) do data, name
        values = samples(data, surface_nodes(p), name)
        all(x -> x isa Real && isfinite(T(x)), values) || throw(ArgumentError("give finite real values of $name representable in $T"))
        Complex{T}.(values)
    end
    transforms(T)
    E, U = fft(fields[1]) ./ p.points, fft(fields[2]) ./ p.points
    abs(E[1]) <= norm(E)/100 || throw(ArgumentError("the mean level is $(real(E[1])) m, count the elevation from the mean level and correct the depth"))
    M = bandwidth(p)
    k = (2T(π)/p.length) .* (1:M)
    e, u = E[2:M+1], U[2:M+1]
    if isinf(p.depth)
        F, G = real_field(p, -im .* e, fine(p)), real_field(p, k .* u, fine(p))             # conjugate elevation, slope of the conjugate potential
        maximum(abs, real_field(p, k .* e)) < 1 || throw(RegimeValidityError("the waves are too steep to separate their bound part"))
        e, u = -along(p, -F, nothing, M), along(p, -F, G, M)
    end
    x, y = e ./ 2elevation_part.(Ref(p), k), im .* u ./ 2potential_part.(Ref(p), k)
    c = [x .+ y; conj.(x .- y)]
    isinf(p.depth) || bind!(c, p, -1)
    ω = sqrt.(free_frequency.(k, p.depth, p.gravity))
    right, left = ω .* c[1:M], ω .* c[M+1:2M]
    b = retain(p, right, sum(abs2, left), "energy") ./ ω[p.modes]
    return hamiltonian_form(p) ? b : b .* 2elevation_part.(Ref(p), p.k)
end

"""
    coefficients(target, source, a)

Start another equation in metres from the free waves `a` of `source`. Both equations must have the same
period, depth, gravity and scalar type. Their carriers, surface grids and bands may differ.
The result is a new vector in the convention of `target`. Each common wave keeps its phase and
amplitude in metres, converting between canonical amplitudes ([Zakharov (1968)](@cite:Zakharov1968), p. 191) and elevation amplitudes ([Trulsen et al. (2000)](@cite:Trulsen2000), p. 2434) when one equation uses `form=:elevation`. This matches the free
waves, without a higher-order change of canonical variables.

New modes start at zero. Modes outside the target band are discarded. The target warns above one
per cent of the free elevation variance and refuses above ten per cent with the default
`regime_check=:strict`. Use `:warn` to warn only or `:off` to omit these checks.

```jldoctest
julia> using WaveEnvelopes

julia> p = Zakharov(length=1000, modes=16:24);

julia> q = Dysthe(length=1000, waves=20, modes=9, form=:elevation);

julia> a = coefficients(p, x -> 0.5cis(2π * 20x / 1000));

julia> coefficients(q, p, a) ≈ coefficients(q, 0.5)
true
```
"""
function coefficients(target::Train{T}, source::Train, a) where T
    checkstate(source, a)
    typeof(source.length) == T && source.length == target.length &&
        source.depth == target.depth && source.gravity == target.gravity ||
        throw(ArgumentError("use the same scalar type, period, depth and gravity for both equations"))
    b = host(a)
    out = zeros(Complex{T}, length(target.modes))
    same = hamiltonian_form(source) == hamiltonian_form(target)
    kept = lost = zero(T)
    for (j, m) in enumerate(source.modes)
        scale = metres(source, source.k[j])
        amplitude = abs(b[j]) * scale
        if m in target.modes
            i = m - first(target.modes) + 1
            out[i] = same ? b[j] : b[j] * (scale/metres(target, target.k[i]))
            kept = hypot(kept, amplitude)
        else
            lost = hypot(lost, amplitude)
        end
    end
    iszero(lost) || check_band(target, abs2(lost/hypot(kept, lost)), "free elevation variance")
    checkstate(target, out)
    return out
end

"""
    envelope(p::Union{Dysthe, DyachenkoZakharov, Zakharov}, a)

For a `Dysthe`, `DyachenkoZakharov` or `Zakharov` equation return the complex field `A` in metres at `surface_nodes(p)`. The
elevation of the free waves is `Re(A exp(iκx))` with the carrier wavenumber `κ` (as in [Dysthe (1979)](@cite:Dysthe1979) and [Trulsen et al. (2000)](@cite:Trulsen2000), p. 2434), or with `κ = 0` for the two equations without a carrier.
At finite depth the crests of the water carry a further slow phase, which [`surface_elevation`](@ref) includes.

```jldoctest
julia> using WaveEnvelopes

julia> p = Dysthe(length=1000, waves=20, modes=9);

julia> envelope(p, coefficients(p, 1.5)) ≈ fill(1.5, length(surface_nodes(p)))
true
```
"""
envelope(p::Train, a) = (checkstate(p, a); complex_field(p, metres.(Ref(p), p.k) .* host(a)))
function complex_field(p::Train{T}, A) where T
    transforms(T)
    f = zeros(Complex{T}, p.points)
    for (j, x) in zip(p.modes, A)
        f[mod(j - p.waves, p.points) + 1] = x
    end
    return bfft(f)
end

"""
    steepness(p, a)

Return the largest local steepness of the free waves, the maximum of `|A_x + iκA|` for the field `A` of [`envelope`](@ref). It is
`ka` for one wave. Waves on deep water reach the limiting 120° crest corner near `ka ≈ 0.44` (`H/L ≈ 0.141`, see [Williams (1981)](@cite:Williams1981), p. 140, and [Craik (2005)](@cite:Craik2005), p. 37), and weakly nonlinear envelope equations lose their accuracy well before.

```jldoctest
julia> using WaveEnvelopes

julia> p = Dysthe(length=1000, waves=20, modes=9);

julia> steepness(p, coefficients(p, 1.5)) ≈ 1.5 * 2π * 20 / 1000
true
```
"""
steepness(p::Train, a) = (checkstate(p, a); maximum(abs, complex_field(p, p.k .* metres.(Ref(p), p.k) .* host(a))))

"""
    random_sea(p, F; rng = Random.default_rng(), gaussian = true)

For a `Dysthe`, `DyachenkoZakharov` or `Zakharov` equation draw a sea whose elevation has the variance spectrum `F(k)` in m³, so that
the integral of `F` over the wavenumbers `k > 0` is the variance of the elevation of the free waves.
This follows the random Gaussian sea-surface representation of [Longuet-Higgins (1957)](@cite:Longuet-Higgins1957), pp. 321–326, and the variance density spectrum of [Holthuijsen (2007)](@cite:Holthuijsen2007), pp. 34–36, Eq. (3.5.8).

```jldoctest
julia> using WaveEnvelopes, Random

julia> p = DyachenkoZakharov(length=2000, modes=20:80);

julia> a = random_sea(p, k -> 0.5; rng=Xoshiro(1), gaussian=false);

julia> variance = sum(abs2, envelope(p, a)) / 2 / length(surface_nodes(p));

julia> variance ≈ 0.5 * 61 * 2π / 2000
true
```
"""
function random_sea(p::Train{T}, F; rng=TaskLocalRNG(), gaussian=true) where T
    A = invoke(random_sea, Tuple{Waves{T}, Any}, p, F; rng, gaussian)
    return sqrt(4T(π)/p.length) .* A ./ metres.(Ref(p), p.k)
end
