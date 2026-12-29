# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

function capillary_fluid(T, surface_tension, density)
    σ = parameter(T,:surface_tension,something(surface_tension,water_surface_tension(T)))
    ρ = parameter(T,:density,something(density,fresh_water_density(T)))
    σ >= 0 && ρ > 0 || throw(ArgumentError("give nonnegative surface tension and positive density"))
    return σ,ρ
end
function capillary_wave(k, d, g, τ)
    s = tanh(k*d)
    r = isinf(d) ? zero(k) : d*sech(k*d)^2
    G = g+τ*k^2
    ω = sqrt(G*k*s)
    c = ((g+3τ*k^2)*s+G*k*r)/(2ω)
    α = (3τ*k*s+(g+3τ*k^2)*r-(isinf(d) ? zero(k) : G*k*d*r*s)-c^2)/(2ω)
    return (; ω,c,α,J=G/(2ω))
end
function capillary_detuning(b,τ)
    return capillary_wave(2b.κ,b.depth,b.gravity,τ).ω-2capillary_wave(b.κ,b.depth,b.gravity,τ).ω
end
function capillary_nonlinearity(b, τ, w)
    k, d, g = b.κ, b.depth, b.gravity
    s = tanh(k*d)
    r, cp, c = sech(k*d)^2, w.ω/k, w.c
    t = τ*k^2
    G, Δ = g+t, g*s^2-t*(3-s^2)
    iszero(Δ) && throw(RegimeValidityError("The second harmonic is singular. Use WiltonRipple."))
    gap = g*d-c^2
    iszero(gap) && throw(RegimeValidityError("The mean flow is singular. Use LongShortResonance."))
    # Eliminate the mean potential directly between (2.12) and (2.13).
    # The quadratic term in the resulting square carries a factor one quarter.
    S = (g*r*(9-s^2)+t*(3-s^2)*(7-s^2))/Δ + 8s^2 - 3s^2*t/G
    mean = isinf(d) ? zero(k) : 8*(cp^2*g/G+cp*c*r+d*G*r^2/4)/gap
    β = w.ω*k^2*(S-mean)/(16s^2)
    bound = k*G*(3-s^2)/(4s*Δ)
    return β,bound
end

"""
    CapillaryGravityNLS(; length, waves, modes, depth=Inf, surface_tension=nothing,
                          density=nothing, dispersion=2, gravity=nothing, damping=0,
                          growth=0, noise=0, points=nothing, regime_check=:strict)

Follow an elevation envelope in metres on water of density in kg/m³ and surface
tension in N/m. Defaults are fresh water and 0.0728 N/m. Use quadratic dispersion
or `dispersion=:exact`. The group coefficient `p.β` includes the induced long
wave. The elimination in [Djordjevic and Redekopp (1977)](@cite:Djordjevic1977),
pp. 706–707, needs the mass flux in (2.12) and a factor 1/4 in the final
mean term of (2.17). The deep limit agrees with [Hogan (1985)](@cite:Hogan1985),
pp. 363–364, equation (2.20). For `abs(ω(2k)/ω(k) − 2) < 0.05` use
`WiltonRipple`. For `abs(cg²/(gd) − 1) < 0.05` use `LongShortResonance`.

```jldoctest
julia> using WaveEnvelopes

julia> p = CapillaryGravityNLS(length=20π, waves=10, modes=7, surface_tension=0);

julia> sideband_growth(p,0.1,0.1) > 0
true
```
"""
struct CapillaryGravityNLS{T,F} <: SingleBand{1,T}
    grid::BandGrid{1,T}
    linear::F
    surface_tension::T
    density::T
    dispersion::Union{Symbol,Int}
    ω::T
    cg::T
    α::T
    β::T
    bound::T
end
function CapillaryGravityNLS(; length, waves, modes, depth=Inf, surface_tension=nothing, density=nothing,
                               dispersion=2, gravity=nothing, damping=0, growth=0, noise=0,
                               points=nothing, regime_check=:strict)
    length isa Real || throw(ArgumentError("give a single length in metres"))
    b = band_grid(length,waves,modes,depth,gravity,points,regime_check)
    k, d, g = b.κ, b.depth, b.gravity
    T = typeof(k)
    σ,ρ = capillary_fluid(T,surface_tension,density)
    τ = σ/ρ
    dispersion in (2,:exact) || throw(ArgumentError("give dispersion = 2 or :exact"))
    w = capillary_wave(k,d,g,τ)
    band_guard(b.regime_check, abs(capillary_detuning(b,τ)) < w.ω/20,
        "The second harmonic is within five percent of resonance. Use WiltonRipple.")
    band_guard(b.regime_check, abs(w.c^2/(g*d)-1) < T(1)/20,
        "The group and long waves nearly coincide. Use LongShortResonance.")
    checkdepth(k*d,b.regime_check)
    β,bound = capillary_nonlinearity(b,τ,w)
    q = only(b.q)
    ω = dispersion == 2 ? @.(w.ω+(w.c+w.α*q)*q) : [capillary_wave(k+x,d,g,τ).ω for x in q]
    return CapillaryGravityNLS(b,band_linear(ω,k .+ q,damping,growth,noise),σ,ρ,dispersion,w.ω,w.c,w.α,β,bound)
end
function band_frequency(p::CapillaryGravityNLS, q)
    b = p.grid
    return p.dispersion == 2 ? p.ω+(p.cg+p.α*q)*q :
        capillary_wave(b.κ+q,b.depth,b.gravity,p.surface_tension/p.density).ω
end
function band_curvature(p::CapillaryGravityNLS, h)
    abs(h) < carrier(p) || throw(ArgumentError("both sidebands must run forward"))
    p.dispersion == 2 && return p.α*h^2
    return exact_even_frequency(carrier(p),h,p.grid.depth,p.grid.gravity,p.surface_tension/p.density)
end

"""
    wilton_wavenumber(depth=Inf; surface_tension=nothing, density=nothing, gravity=nothing)

Return the positive resonant wavenumber in rad/m. Give depth in metres to
solve the finite-depth condition of [Djordjevic and Redekopp (1977)](@cite:Djordjevic1977),
equation (2.10). A positive root requires `g d² > 3σ/ρ`. The deep root is
that of [McGoldrick (1970)](@cite:McGoldrick1970), equation (2.8).

```jldoctest
julia> using WaveEnvelopes

julia> 259 < wilton_wavenumber() < 260
true
```
"""
function wilton_wavenumber(depth=Inf; surface_tension=nothing, density=nothing, gravity=nothing)
    depth isa Real && depth > 0 || throw(ArgumentError("give a positive depth or Inf"))
    d = float(depth)
    T = typeof(d)
    σ,ρ = capillary_fluid(T,surface_tension,density)
    g = gravity === nothing ? standard_gravity(T) : parameter(T,:gravity,gravity)
    σ > 0 && g > 0 || throw(ArgumentError("give positive surface tension and gravity"))
    τ = σ/ρ
    hi = sqrt(g/(2τ))
    isinf(d) && return hi
    g*d^2 > 3τ || throw(RegimeValidityError("No positive Wilton resonance exists at this depth."))
    # The left side increases from 3/d². Division by tanh removes the zero root.
    f(k) = 3*(k/tanh(k*d))^2-k^2-g/τ
    return band_bisect(f,zero(T),hi)
end

"""
    WiltonRipple(; length, waves, modes, depth=Inf, surface_tension=nothing,
                   density=nothing, detuning=0, gravity=nothing, damping=0,
                   points=nothing, regime_check=:strict)

Propagate the fundamental and second harmonic of [McGoldrick (1970)](@cite:McGoldrick1970),
equation (2.10), using their full surface amplitudes in metres. The two
columns include their fast temporal phases. The second frequency includes
any additional `detuning` in rad/s. Use `wilton_wavenumber` to choose the
period. At finite depth the coupling is the resonant part of the cubic
energy of [Krasitskii (1994)](@cite:Krasitskii1994), equation (4.7).
Pass the fields separately as `z = coefficients(p, A0, B0)` and recover
`A, B = envelope(p, z)`. The returned `manley_rowe` weights the second
intensity by `p.weight = 2J₂/J₁`, where `J` converts squared amplitude to
wave action per unit density. The two entries of `p.coupling` are `2λ/J₁`
and `λ/J₂` in 1/(m s). A finite exchange period needs simple turning points.

```jldoctest
julia> using WaveEnvelopes

julia> p = WiltonRipple(length=20π/wilton_wavenumber(), waves=10, modes=5);

julia> conserved_quantities(p, coefficients(p,0.0,0.001)).manley_rowe ≈ 2e-6
true
```
"""
struct WiltonRipple{T,F} <: CoupledBands{1,T}
    grid::BandGrid{1,T}
    linear::F
    surface_tension::T
    density::T
    detuning::T
    ω::NTuple{2,T}
    cg::NTuple{2,T}
    coupling::NTuple{2,T}
    weight::T
end
function WiltonRipple(; length, waves, modes, depth=Inf, surface_tension=nothing, density=nothing,
                        detuning=0, gravity=nothing, damping=0, points=nothing, regime_check=:strict)
    length isa Real || throw(ArgumentError("give a single length in metres"))
    b = band_grid(length,waves,modes,depth,gravity,points,regime_check)
    k,d,g = b.κ,b.depth,b.gravity
    T = typeof(k)
    σ,ρ = capillary_fluid(T,surface_tension,density)
    σ > 0 || throw(ArgumentError("Wilton ripples require surface tension"))
    δ = parameter(T,:detuning,detuning)
    u,v = capillary_wave(k,d,g,σ/ρ),capillary_wave(2k,d,g,σ/ρ)
    band_guard(b.regime_check,abs(v.ω+δ-2u.ω) >= u.ω/20,
        "The harmonic detuning exceeds the Wilton range. Use CapillaryGravityNLS or change the carrier.")
    G,H = vertical(k,d), vertical(2k,d)
    # The coefficient of A₁² conj(A₂) and its conjugate in the cubic energy.
    λ = (u.J^2*(k^2+G^2)+2u.J*v.J*(2k^2-G*H))/4
    q = only(b.q)
    ω = hcat(u.ω .+ u.c .* q, v.ω+δ .+ v.c .* q)
    linear = band_linear(ω,hcat(k .+ q,2k .+ q),damping)
    return WiltonRipple(b,linear,σ,ρ,δ,(u.ω,v.ω+δ),(u.c,v.c),(2λ/u.J,λ/v.J),2v.J/u.J)
end

function band_rhs!(du, w, p::WiltonRipple, a, t)
    A,B = lift(w,component(a,1)), lift(w,component(a,2))
    c₁,c₂ = p.coupling
    project_band!(component(du,1),w,@. -im*c₁*conj(A)*B)
    project_band!(component(du,2),w,@. -im*c₂*A^2)
    return nothing
end
function band_energy(p::WiltonRipple, w, a)
    A,B = lift(w,component(a,1)), lift(w,component(a,2))
    H = component(p.linear.ω,1) .* abs2.(component(a,1))
    H .+= (p.weight/2) .* component(p.linear.ω,2) .* abs2.(component(a,2))
    return sum(H)+p.coupling[1]*real(dot(B,A.^2))/length(A)
end
function momentum(p::WiltonRipple,a)
    checkstate(p,a)
    q,k = only(p.grid.q),carrier(p)
    return sum((k .+ q) .* abs2.(component(a,1))) + p.weight/2*sum((2k .+ q) .* abs2.(component(a,2)))
end
function conserved_quantities(p::WiltonRipple,a)
    checkstate(p,a)
    E = sum(abs2,component(a,1))+p.weight*sum(abs2,component(a,2))
    return (manley_rowe=E, momentum=momentum(p,a), energy=energy(p,a))
end
function steepness(p::WiltonRipple,a)
    A,B = envelope(p,a)
    return carrier(p)*maximum(abs.(A) .+ 2 .* abs.(B))
end
function surface_elevation(p::WiltonRipple,a)
    A,B = envelope(p,a)
    z = cis.(carrier(p) .* surface_nodes(p))
    return @. real(z*(A+z*B))
end

"""
    LongShortResonance(; length, waves, modes, depth, surface_tension=nothing,
                         density=nothing, gravity=nothing, damping=0, points=nothing,
                         regime_check=:strict)

Couple a short complex amplitude to a real long elevation, both in metres,
in the short-wave group frame. Pass `z = coefficients(p, A0, L0)` with real
`L0` and recover `A, L = envelope(p, z)`. The second Fourier column must be
Hermitian. The short wave has its carrier oscillation removed. Supply elapsed
seconds to `surface_elevation(p,z; time=t)`.

Read the speed mismatch `p.drift = √(gd) − c` in m/s, the dispersion
`p.α = ω″/2` in m²/s, the short-wave coupling `p.γ = gE/c` in 1/(m s)
and the long-wave drive `p.μ = JE/2` in 1/s. Here `c = p.cg`,
`J = (g + σk²/ρ)/(2ω)` and `E = k + c k² sech²(kd) J/g`.

Projecting mass conservation and Bernoulli's equation onto the forward long
wave restores the Stokes transport `kJ/2` omitted from the drive in
[Djordjevic and Redekopp (1977)](@cite:Djordjevic1977), p. 711, equations
(4.10) and (4.13). At matching the product `p.γ * p.μ` equals the limit of
`−p.drift * β` from the scalar cubic. Small detuning retains relative
transport as in [Benney (1977)](@cite:Benney1977), equations (3.8) and (3.9).
The equations
have the form of [Yajima and Oikawa (1976)](@cite:Yajima1976), also given by
[Ablowitz and Segur (1981)](@cite:Ablowitz1981), equation (2.1.16).

```jldoctest
julia> using WaveEnvelopes

julia> p = LongShortResonance(length=20π, waves=10, modes=5, depth=2, gravity=1, density=1, surface_tension=0.9);

julia> conserved_quantities(p,coefficients(p,0.01,0.001)).mass ≈ 0.001
true
```
"""
struct LongShortResonance{T,F} <: CoupledBands{1,T}
    grid::BandGrid{1,T}
    linear::F
    surface_tension::T
    density::T
    ω::T
    cg::T
    α::T
    γ::T
    μ::T
    drift::T
end
function LongShortResonance(; length, waves, modes, depth, surface_tension=nothing, density=nothing,
                              gravity=nothing, damping=0, points=nothing, regime_check=:strict)
    length isa Real && depth isa Real && isfinite(depth) ||
        throw(ArgumentError("give one length and a finite depth in metres"))
    b = band_grid(length,waves,modes,depth,gravity,points,regime_check)
    k,d,g = b.κ,b.depth,b.gravity
    T = typeof(k)
    σ,ρ = capillary_fluid(T,surface_tension,density)
    σ > 0 || throw(ArgumentError("give a positive surface tension for long-short resonance"))
    w = capillary_wave(k,d,g,σ/ρ)
    band_guard(b.regime_check, abs(w.c^2/(g*d)-1) >= T(1)/20,
        "The squared group speed must be within five percent of gd. Use CapillaryGravityNLS away from resonance.")
    band_guard(b.regime_check, abs(capillary_detuning(b,σ/ρ)) < w.ω/20,
        "The second harmonic also resonates. A single short band is insufficient.")
    r = sech(k*d)^2
    # The forward long wave carries both the Stokes flux and the Bernoulli source.
    E = k+w.c*k^2*r*w.J/g
    γ, μ = E*g/w.c, w.J*E/2
    isfinite(γ) && isfinite(μ) && μ > 0 || throw(RegimeValidityError("The long-wave forcing is unresolved at this depth."))
    drift = sqrt(g*d)-w.c
    q = only(b.q)
    linear = band_linear(hcat(w.α .* q.^2, drift .* q),hcat(k .+ q,abs.(q)),damping)
    loss = component(linear.damping,2)
    loss == reverse(loss) || throw(ArgumentError("give even damping for the real long wave"))
    return LongShortResonance(b,linear,σ,ρ,w.ω,w.c,w.α,γ,μ,drift)
end
function hermitian_band!(v)
    for j in 1:cld(length(v),2)
        k = length(v)+1-j
        v[j] = (v[j]+conj(v[k]))/2
        v[k] = conj(v[j])
    end
    return v
end

"""
    coefficients(p::LongShortResonance, A0, L0)

Return the short band and a Hermitian long band in two columns. Give a
complex short envelope and a real long elevation in metres, in the group
frame of [Benney (1977)](@cite:Benney1977). Use `A, L = envelope(p, z)` to
recover the physical fields. Only the short carrier rotation is removed.

```jldoctest
julia> using WaveEnvelopes

julia> p = LongShortResonance(length=0.4, waves=60, modes=63, depth=0.015);

julia> z = coefficients(p, 1e-5, 0.0);

julia> A, L = envelope(p, z);

julia> A[1] ≈ 1e-5 && isreal(L)
true
```
"""
function coefficients(p::LongShortResonance,A,L)
    return hcat(band_samples(p.grid,A), hermitian_band!(band_samples(p.grid,L; real_only=true)))
end
function checkstate(p::LongShortResonance{T},a) where T
    invoke(checkstate,Tuple{EnvelopeBand,Any},p,a)
    L = component(a,2)
    maximum(abs,L .- conj.(reverse(L))) <= 128eps(T)*maximum(abs,L) ||
        throw(ArgumentError("give Hermitian Fourier coefficients for the real long wave"))
    return nothing
end
function envelope(p::LongShortResonance,a)
    checkstate(p,a)
    return band_field(p.grid,component(a,1)), real.(band_field(p.grid,component(a,2)))
end
function band_rhs!(du,w,p::LongShortResonance,a,t)
    A,L = lift(w,component(a,1)),lift(w,component(a,2))
    project_band!(component(du,1),w,@. -im*p.γ*real(L)*A)
    v = component(du,2)
    project_band!(v,w,complex.(abs2.(A)))
    v .*= (-im*p.μ) .* only(p.grid.q)
    hermitian_band!(v)
    return nothing
end
function momentum(p::LongShortResonance,a)
    checkstate(p,a)
    return dot(only(p.grid.q),abs2.(component(a,1))) + p.γ/(2p.μ)*sum(abs2,component(a,2))
end
function band_energy(p::LongShortResonance,w,a)
    A,L = lift(w,component(a,1)),lift(w,component(a,2))
    H = dot(component(p.linear.ω,1),abs2.(component(a,1))) + p.drift*p.γ/(2p.μ)*sum(abs2,component(a,2))
    return H + p.γ*dot(real.(L),abs2.(A))/length(A)
end
function conserved_quantities(p::LongShortResonance,a)
    checkstate(p,a)
    return (action=sum(abs2,component(a,1)), mass=real(a[cld(size(a,1),2),2]),
            momentum=momentum(p,a), energy=energy(p,a))
end
function steepness(p::LongShortResonance,a)
    A,L = envelope(p,a)
    return max(carrier(p)*maximum(abs,A), maximum(abs,L)/p.grid.depth)
end
function surface_elevation(p::LongShortResonance,a; time=0)
    A,L = envelope(p,a)
    phase = carrier(p) .* surface_nodes(p) .+ (carrier(p)*p.cg-p.ω)*time
    return @. real(A*cis(phase))+L
end
function domain(p::Union{CapillaryGravityNLS,WiltonRipple,LongShortResonance})
    b = p.grid
    return PeriodicBoxDomain(b.lengths,b.points; depth=b.depth,gravity=b.gravity,density=p.density)
end
