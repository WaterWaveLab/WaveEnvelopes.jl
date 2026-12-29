# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

# The shear is dU/dz. The positive intrinsic frequency solves (37) of
# Thomas, Kharif and Manna. Use the product of the roots for positive shear.
function shear_coefficients(k, d, g, Ω)
    m, s = k*d, tanh(k*d)
    h = Ω*s/2
    r = sqrt(h^2+g*k*s)
    ω = h > 0 ? g*k*s/(r+h) : r-h
    X, cp = s*Ω/ω, ω/k
    X > -1 || throw(RegimeValidityError("The intrinsic branch is unresolved. Use higher precision."))
    if isinf(d)
        c = g/(2r)
        α = -c^2/(2r)
        β = ω*k^2*(4+10X+8X^2+3X^3)/(8*(1+X))
    else
        δ = sech(m)^2
        ρ = (m*δ/s+1+X)/(2+X)
        c = cp*ρ
        # The common prefactor multiplies both terms of the curvature.
        α = ω*(m*δ*(1-m*s+(1-ρ)*X)-s*ρ^2)/(k^2*s*(2+X))
        U = evalpoly(X, (9-12s^2+13s^4-2s^6, 27-18s^2+15s^4,
                         33-3s^2+4s^4, 21+5s^2, 7+2s^2, one(k)))
        v = m*Ω/ω
        V = (1+X)^2*(1+ρ+v)+1+X-ρ*s^2-m*s*X
        W = 2s^3*((1+X)*(2+X)+ρ*δ)/(s*ρ*(ρ+v)-m*(1+X))
        β = ω*k^2*(U+V*W)/(8*(1+X)*(2+X)*s^4)
    end
    bound = k*(3-s^2+(3+s^2)*X+X^2)/(4s^3)
    all(isfinite,(ω,c,α,β,bound)) || throw(RegimeValidityError("The shear coefficients are singular. Check the depth and current."))
    return (; ω, c, α, β, bound)
end

"""
    VorticityEnvelope(; length, waves, modes, vorticity=0, current=0, depth=Inf,
                        gravity=nothing, damping=0, growth=0, noise=0, points=nothing,
                        regime_check=:strict)

Evolve the surface amplitude in metres on `U(z) = current + vorticity*z` with z
positive upward. The shear is in reciprocal seconds and the surface speed in m/s.
The positive intrinsic root has the shift `−Ω tanh(κd)/2`. The carrier phase is
included in time. The mean flow contributes to the cubic coefficient, even in
deep water. See [Thomas et al. (2012)](@cite:Thomas2012), equations (37) to
(60), and [Touboul and Kharif (2016)](@cite:Touboul2016a), equations (11) and (12).

```jldoctest
julia> using WaveEnvelopes

julia> p = VorticityEnvelope(length=100, waves=10, modes=7, vorticity=0.2);

julia> frequency(p,0.1) > frequency(p,0)
true
```
"""
struct VorticityEnvelope{T,F} <: SingleBand{1,T}
    grid::BandGrid{1,T}
    linear::F
    vorticity::T
    current::T
    intrinsic::T
    ω::T
    cg::T
    α::T
    β::T
    bound::T
end
function VorticityEnvelope(; length, waves, modes, vorticity=0, current=0, depth=Inf, gravity=nothing,
                             damping=0, growth=0, noise=0, points=nothing, regime_check=:strict)
    length isa Real || throw(ArgumentError("give a single length in metres"))
    b = band_grid(length,waves,modes,depth,gravity,points,regime_check)
    checkdepth(b.κ*b.depth,b.regime_check)
    T = typeof(b.κ)
    Ω, U = parameter(T,:vorticity,vorticity), parameter(T,:current,current)
    s = shear_coefficients(b.κ,b.depth,b.gravity,Ω)
    ω, cg = s.ω+b.κ*U, s.c+U
    q = only(b.q)
    linear = band_linear(@.(ω+(cg+s.α*q)*q), b.κ .+ q, damping,growth,noise)
    return VorticityEnvelope(b,linear,Ω,U,s.ω,ω,cg,s.α,s.β,s.bound)
end

# For an adverse current start on the increasing branch. Concavity makes the
# first zero of the absolute group velocity a strict upper bound on the root.
function fetch_carrier(ω::T, d, g, U) where T
    blocked() = throw(RegimeValidityError("Wave blocking at current $U m/s. The forward group velocity must be positive."))
    if isinf(d)
        Δ = g+4ω*U
        Δ > 0 || blocked()
        k = (2ω/(sqrt(g)+sqrt(Δ)))^2
    else
        U + sqrt(g*d) > 0 || blocked()
        f(k) = U*k+free_frequency(k,d,g)-ω
        slope(k) = U+dispersion_series(k,d,g,1)[2]
        hi = max(ω^2/g, ω/sqrt(g*d))
        while f(hi) < 0 && (U >= 0 || slope(hi) > 0)
            hi *= 2
            isfinite(hi) || blocked()
        end
        if U < 0 && slope(hi) <= 0
            hi = band_bisect(x -> iszero(x) ? -U-sqrt(g*d) : -slope(x),zero(T),hi)
            f(hi) > 8eps(T)*ω || blocked()
        end
        k = band_bisect(f,zero(T),hi)
    end
    s = shear_coefficients(k,d,g,zero(T))
    v = s.c+U
    v > 0 || blocked()
    return (k=k, intrinsic=s.ω, velocity=v, flux=v/s.ω, α=s.α, β=s.β, bound=s.bound)
end
current_value(f, x::T) where T = parameter(T,:current, f isa Real ? f : f(x))
fetch_symbol(s,q) = -s.k+q/s.velocity+s.α*q^2/s.velocity^3

"""
    CurrentEnvelope(; period=nothing, length=nothing, waves, modes, current,
                      depth=Inf, order=3, gravity=nothing, damping=0, points=nothing,
                      regime_check=:strict, shear=:doppler)

Choose a time record of `period` seconds to march in fetch on `current(x)`, or
a pair of lengths in metres to march in time on a jet `current(y)`. Give speeds
in m/s. For collinear fetch supply the complex elevation envelope in metres
after removing `exp(−iω₀t)`. A pure 1 cm carrier enters as `coefficients(p, 0.01)`.
A real function still denotes an envelope. Raw gauge traces and `signal=:real`
are unsupported. Rows increase in temporal offset q in rad/s, so the physical
frequency is `ω₀ − q`. The fetch state retains the accumulated spatial phase
and scales the envelope by the square root of the flux factor relative to the inlet.

Use `coefficients(p,A; fetch=x)` at a starting station and advance with
`evolve!(z,p,(x₀,x₁))` between absolute stations in metres. At the station of
interest use `envelope(p,z; fetch=x)`, `surface_elevation(p,z; fetch=x)`,
`steepness(p,z; fetch=x)` and `conserved_quantities(p,z; fetch=x)`. The last
returns the invariant `action_flux` in m³ without damping and the local
`action` in m². Use `sideband_growth(p,Ω,a; fetch=x)` for the local rate in
1/m at separation Ω in rad/s and amplitude a in metres. All default to the
inlet at x = 0. The current must vary slowly and remain below blocking.
The opposing-current problem of [Onorato et al. (2011)](@cite:Onorato2011)
uses the flux law of [Ruban (2011)](@cite:Ruban2011a), equations (2) to (6),
extended by local finite-depth dispersion and cubic response. Compare
[Hjelmervik and Trulsen (2009)](@cite:Hjelmervik2009), pp. 269–271, equation (2.5).
The undamped flux and jet action use norm relaxation following
[Ketcheson (2019)](@cite:Ketcheson2019), equation (2.1).

The jet retains advection and refraction and conserves action. On deep water
`shear=:full` adds the shear-gradient term in equation (148) of
[Hjelmervik and Trulsen (2009)](@cite:Hjelmervik2009a), pp. 29–30. That extra term
need not conserve the unweighted action. Both choices use cubic order.

```jldoctest
julia> using WaveEnvelopes

julia> p = CurrentEnvelope(period=40, waves=5, modes=5, current=x -> -0.1tanh(x/50));

julia> a = coefficients(p, 0.1); evolve!(a,p,1; step=0.25);

julia> maximum(abs,envelope(p,a; fetch=1)) > 0.1
true
```
"""
struct CurrentEnvelope{D,T,F,U,S} <: SingleBand{D,T}
    grid::BandGrid{D,T}
    linear::F
    current::U
    inlet::S
    shear::Symbol
    ω::T
    cg::T
    α::T
    β::T
    bound::T
end
function CurrentEnvelope(; period=nothing, length=nothing, waves, modes, current, depth=Inf,
                           order=3, gravity=nothing, damping=0, points=nothing,
                           regime_check=:strict, shear=:doppler)
    order == 3 || throw(ArgumentError("give order = 3 for the current equation"))
    shear in (:doppler,:full) || throw(ArgumentError("give shear = :doppler or :full"))
    if period isa Real && length === nothing
        shear == :doppler || throw(ArgumentError("give a pair of lengths for a lateral shear"))
        b = band_grid(period,waves,modes,depth,gravity,points,regime_check)
        ω, q = b.κ, only(b.q)
        s = fetch_carrier(ω,b.depth,b.gravity,current_value(current,zero(ω)))
        checkdepth(s.k*b.depth,b.regime_check)
        linear = band_linear(fetch_symbol.(Ref(s),q),ω .- q,damping)
        return CurrentEnvelope(b,linear,current,s,shear,ω,s.velocity,s.α,s.β,s.bound)
    end
    period === nothing && length isa Tuple{Real,Real} ||
        throw(ArgumentError("give either period in seconds or length = (Lx,Ly) in metres"))
    b = band_grid(length,waves,modes,depth,gravity,points,regime_check)
    shear == :full && isfinite(b.depth) && throw(RegimeValidityError("The full jet equation requires deep water."))
    checkdepth(b.κ*b.depth,b.regime_check)
    s = shear_coefficients(b.κ,b.depth,b.gravity,zero(b.κ))
    x,y = b.q
    ω = [s.ω+s.c*i+s.α*i^2+s.c*j^2/(2b.κ) for i in x,j in y]
    linear = band_linear(ω,[hypot(b.κ+i,j) for i in x,j in y],damping)
    return CurrentEnvelope(b,linear,current,nothing,shear,s.ω,s.c,s.α,s.β,s.bound)
end

"""
    current_carrier(p::CurrentEnvelope{1}, x)

Return the local carrier at fetch x in metres. Read the forward wavenumber
`.k` in rad/m, intrinsic frequency `.intrinsic` in rad/s, group speed including
the current `.velocity` in m/s and flux factor `.flux = velocity/intrinsic`
in metres. The temporal coefficients are half the dispersion curvature `.α`
in m²/s and the cubic coefficient `.β` in 1/(m² s). The second harmonic
multiplies the squared amplitude by `.bound` in 1/m. The forward branch of
[Ruban (2011)](@cite:Ruban2011a) ends at blocking, which raises
`WaterWaveBase.RegimeValidityError` even with `regime_check=:off`.

```jldoctest
julia> using WaveEnvelopes

julia> p = CurrentEnvelope(period=20, waves=4, modes=5, current=x -> -x/100);

julia> current_carrier(p,1).k > current_carrier(p,0).k
true
```
"""
function current_carrier(p::CurrentEnvelope{1,T}, x) where T
    U = current_value(p.current,parameter(T,:fetch,x))
    return fetch_carrier(p.ω,p.grid.depth,p.grid.gravity,U)
end
carrier(p::CurrentEnvelope{1}) = p.inlet.k
conservative(::CurrentEnvelope) = false
band_invariant(p::CurrentEnvelope,w) = p.shear == :full ? nothing : a -> sum(abs2,a)
method_for(p::CurrentEnvelope) = !closed(p) ? LawsonDP54() :
    p.shear == :full ? LawsonVerner(8) : Relaxation(LawsonVerner(8))
reversible(::CurrentEnvelope{1}) = false
mirror!(a, ::CurrentEnvelope{2}) = conj!(reverse!(a; dims=2))

"""
    coefficients(p::CurrentEnvelope{1}, A; fetch=0)

Project the complex elevation envelope in metres at fetch `x` in metres
with `coefficients(p, A; fetch=x)`. Remove the carrier oscillation from
the gauge record first. Real input still describes an envelope. The call
scales the band by `√(F(x)/F(0))` using the flux factor of
[Ruban (2011)](@cite:Ruban2011a). The central row contains the carrier.

```jldoctest
julia> using WaveEnvelopes

julia> p = CurrentEnvelope(period=20π, waves=10, modes=7, gravity=1, current=0);

julia> z = coefficients(p, 0.01);

julia> z[4] ≈ 0.01 && maximum(abs, envelope(p, z)) ≈ 0.01
true
```
"""
function coefficients(p::CurrentEnvelope{1}, A; fetch=0)
    s = current_carrier(p,fetch)
    return sqrt(s.flux/p.inlet.flux) .* band_samples(p.grid,A)
end

"""
    envelope(p::CurrentEnvelope{1}, z; fetch=0)

Recover the elevation envelope in metres at the time nodes by undoing
the action-flux scaling of [Ruban (2011)](@cite:Ruban2011a). After advancing
to `x` metres, use `envelope(p, z; fetch=x)`. The spatial phase is retained.
Supply the same `fetch=x` to `surface_elevation`, `steepness` and
`conserved_quantities`. Omitting it uses the inlet scale.

```jldoctest
julia> using WaveEnvelopes

julia> p = CurrentEnvelope(period=20π, waves=10, modes=7, gravity=1, current=x -> -0.15tanh(x/10));

julia> z = coefficients(p, 0.01); evolve!(z, p, (0, 50); step=0.5);

julia> maximum(abs, envelope(p, z; fetch=50)) ≈ 0.01540449248
true
```
"""
function envelope(p::CurrentEnvelope{1}, a; fetch=0)
    checkstate(p,a)
    s = current_carrier(p,fetch)
    return sqrt(p.inlet.flux/s.flux) .* band_field(p.grid,a)
end
function surface_elevation(p::CurrentEnvelope{1}, a; fetch=0)
    z = envelope(p,a; fetch) .* cis.(-p.ω .* surface_nodes(p))
    return real.(z .+ current_carrier(p,fetch).bound .* z.^2)
end
function steepness(p::CurrentEnvelope{1}, a; fetch=0)
    return current_carrier(p,fetch).k*maximum(abs,envelope(p,a; fetch))
end
function conserved_quantities(p::CurrentEnvelope{1}, a; fetch=0)
    checkstate(p,a)
    flux = p.inlet.flux*sum(abs2,a)
    return (action_flux=flux, action=flux/current_carrier(p,fetch).flux)
end
function frequency(p::CurrentEnvelope{1,T}, k, A; fetch=0) where T
    s = current_carrier(p,fetch)
    h = parameter(T,:k,k)-s.k
    return p.ω+(s.velocity+s.α*h)*h+s.β*abs2(parameter(T,:A,A))
end

"""
    sideband_growth(p::CurrentEnvelope{1}, Ω, a; fetch=0)

Return the local spatial growth rate in 1/m at an angular separation Ω in
rad/s and a real amplitude a in metres. The local dispersion and group speed
are frozen at the station `fetch=x` in metres. For a varying current the rate
changes along the reach, as in the collinear setting of
[Hjelmervik and Trulsen (2009)](@cite:Hjelmervik2009).

```jldoctest
julia> using WaveEnvelopes

julia> p = CurrentEnvelope(period=20π, waves=10, modes=7, gravity=1, current=x -> -x/200);

julia> sideband_growth(p, 0.05, 0.1; fetch=10) > 0
true
```
"""
function sideband_growth(p::CurrentEnvelope{1,T}, K, A; fetch=0) where T
    s = current_carrier(p,fetch)
    d = s.α*parameter(T,:K,K)^2/s.velocity^3
    return sqrt(max(zero(T),-d*(d+2s.β*abs2(parameter(T,:A,A))/s.velocity)))
end
function band_rhs!(du, w, p::CurrentEnvelope{1}, a, x)
    s = current_carrier(p,x)
    A = lift(w,a)
    β = s.β*p.inlet.flux/(s.velocity*s.flux)
    @. A = -im*β*abs2(A)*A
    project_band!(du,w,A)
    q = only(p.grid.q)
    du .-= im .* (fetch_symbol.(Ref(s),q) .- p.linear.ω) .* a
    return nothing
end
function band_tables(p::CurrentEnvelope{2}, n)
    b = p.grid
    U = [current_value(p.current,b.lengths[2]*j/n[2]) for j in 0:n[2]-1]
    ky = pad_frequencies(b,n)[2]
    ky[n[2]÷2+1] = 0
    Uy = p.shear == :full ? real.(bfft(im .* ky .* fft(U))) ./ n[2] : zero(U)
    return (; U=permutedims(U), Uy=permutedims(Uy))
end
function band_rhs!(du, w, p::CurrentEnvelope{2}, a, t)
    A = lift(w,a)
    x,y = p.grid.q
    D = lift(w,(carrier(p) .+ x) .* a)
    U = w.tables.U
    @. A = -im*(p.β*abs2(A)*A+U*D)
    if p.shear == :full
        A .-= w.tables.Uy .* lift(w,permutedims(y) .* a) ./ (2carrier(p))
    end
    return project_band!(du,w,A)
end
function conserved_quantities(p::CurrentEnvelope{2}, a)
    checkstate(p,a)
    return (action=sum(abs2,a),)
end
function surface_elevation(p::CurrentEnvelope{2}, a)
    x, _ = surface_nodes(p)
    z = envelope(p,a) .* cis.(carrier(p) .* x)
    return real.(z .+ p.bound .* z.^2)
end
