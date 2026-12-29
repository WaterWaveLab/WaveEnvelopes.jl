# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

"""
    ViscousWindDysthe(; length, waves, modes, depth=Inf, order=4, viscosity=0,
                        wind_speed=0, sheltering=0.5, air_density=1.225,
                        water_density=nothing, dispersion=:exact, gravity=nothing,
                        points=nothing, regime_check=:strict)

Evolve an elevation envelope in metres with kinematic viscosity in m²/s,
wind speed in m/s and densities in kg/m³. The deep-water fourth order is
the time equation (7) of [Carter and Govan (2016)](@cite:Carter2016).
The symbol `2νk²` retains their selective damping and its quadratic remainder.
The cubic limit follows [Dias et al. (2008)](@cite:Dias2007) and
[Segur et al. (2005)](@cite:Segur2005), pp. 231–233, equations (2.1) to (2.11b).
Finite depth uses cubic order only.

The slope pressure of [Manna et al. (2014)](@cite:Manna2014) supplies the wind
input above phase speed. Below it the input is switched off. This choice of
sheltering replaces the wind-profile calculation in
[Kharif et al. (2010)](@cite:KHARIF2010), reproduced in
[Thomas (2012)](@cite:Thomas2012a). The amplitude convention follows
[Onorato and Proment (2012)](@cite:Onorato2012). Use `budget` to distinguish
linear filtering from nonlinear redistribution. A sideband growth rate is
instantaneous because the carrier amplitude itself changes. Use
`sideband_growth(p,K,a)` with offset K in rad/m and amplitude a in metres
for this rate in 1/s. A finite-time shift of the mean wavenumber alone
does not establish a permanent downshift.

```jldoctest
julia> using WaveEnvelopes

julia> p = ViscousWindDysthe(length=100, waves=10, modes=7, viscosity=1e-6);

julia> budget(p,coefficients(p,0.01)).action < 0
true
```
"""
struct ViscousWindDysthe{T,F} <: SingleBand{1,T}
    grid::BandGrid{1,T}
    linear::F
    order::Int
    viscosity::T
    wind_speed::T
    sheltering::T
    air_density::T
    water_density::T
    series::Vector{T}
    ω::T
    cg::T
    α::T
    β::T
    bound::T
end

function shelter_growth(k, d, g, speed, strength)
    ω = free_frequency(k,d,g)
    return strength*ω*max(zero(k),speed*k/ω-1)^2
end
function ViscousWindDysthe(; length, waves, modes, depth=Inf, order=4, viscosity=0, wind_speed=0,
                             sheltering=1//2, air_density=49//40, water_density=nothing,
                             dispersion=:exact, gravity=nothing, points=nothing, regime_check=:strict)
    length isa Real || throw(ArgumentError("give a single length in metres"))
    b = band_grid(length,waves,modes,depth,gravity,points,regime_check)
    κ, d, g = b.κ, b.depth, b.gravity
    T = typeof(κ)
    order in (3,4) || throw(ArgumentError("give order = 3 or 4"))
    order == 4 && isfinite(d) && throw(RegimeValidityError("The viscous Dysthe equation requires deep water. Use order = 3."))
    dispersion == :exact || dispersion isa Integer && 2 <= dispersion <= 20 ||
        throw(ArgumentError("give dispersion = :exact or an integer from 2 to 20"))
    checkdepth(κ*d,b.regime_check)
    ν = parameter(T,:viscosity,viscosity)
    U = parameter(T,:wind_speed,wind_speed)
    s = parameter(T,:sheltering,sheltering)
    ρ = parameter(T,:water_density,something(water_density,fresh_water_density(T)))
    ρa = parameter(T,:air_density,air_density)
    ν >= 0 && 0 <= s <= 1 && ρ > 0 && ρa >= 0 ||
        throw(ArgumentError("give nonnegative viscosity and air density, positive water density and 0 ⩽ sheltering ⩽ 1"))
    r = shear_coefficients(κ,d,g,zero(T))
    k = κ .+ only(b.q)
    series = dispersion == :exact ? T[] : dispersion_series(κ,d,g,Int(dispersion))
    ω = [isempty(series) ? free_frequency(x,d,g) : evalpoly(x-κ,series) for x in k]
    γ = shelter_growth.(k,d,g,U,s*ρa/(2ρ))
    linear = band_linear(ω,k, 2ν .* k.^2,γ)
    return ViscousWindDysthe(b,linear,Int(order),ν,U,s,ρa,ρ,series,r.ω,r.c,r.α,r.β,r.bound)
end
conservative(p::ViscousWindDysthe) = p.order == 3
function domain(p::ViscousWindDysthe)
    b = p.grid
    return PeriodicBoxDomain(b.lengths,b.points; depth=b.depth,gravity=b.gravity,density=p.water_density)
end
band_tables(p::ViscousWindDysthe,n) = abs.(only(pad_frequencies(p.grid,n)))
function band_rhs!(du, w, p::ViscousWindDysthe, a, t)
    A = lift(w,a)
    if p.order == 4
        κ = carrier(p)
        D = lift(w,only(p.grid.q) .* a)
        mean_flow = real.(filtered(w,abs2.(A),w.tables))
        @. A = -im*p.β*(abs2(A)*(A+3D/κ) - A^2*conj(D)/(2κ) - A*mean_flow/κ)
    else
        @. A = -im*p.β*abs2(A)*A
    end
    return project_band!(du,w,A)
end
function band_frequency(p::ViscousWindDysthe, q)
    b = p.grid
    return isempty(p.series) ? free_frequency(b.κ+q,b.depth,b.gravity) : evalpoly(q,p.series)
end
function frequency(p::ViscousWindDysthe{T}, k, A) where T
    q = parameter(T,:k,k)-carrier(p)
    q > -carrier(p) || throw(ArgumentError("give a positive wavenumber"))
    factor = p.order == 4 ? 1+5q/(2carrier(p)) : one(T)
    return band_frequency(p,q)+p.β*factor*abs2(parameter(T,:A,A))
end

"""
    spectral_mean(p::ViscousWindDysthe, a)

Return the action-weighted absolute wavenumber in rad/m. This is the temporal
model counterpart of the frequency diagnostic of
[Carter and Govan (2016)](@cite:Carter2016), equations (14) to (17).
The mean is undefined for a flat surface.

```jldoctest
julia> using WaveEnvelopes

julia> p = ViscousWindDysthe(length=20π, waves=10, modes=5);

julia> spectral_mean(p,coefficients(p,0.02)) ≈ 1
true
```
"""
function spectral_mean(p::ViscousWindDysthe, a)
    checkstate(p,a)
    m = sum(abs2,a)
    iszero(m) && throw(ArgumentError("the zero state has no spectral mean"))
    return carrier(p)+dot(only(p.grid.q),abs2.(a))/m
end
function conserved_quantities(p::ViscousWindDysthe, a)
    checkstate(p,a)
    action = sum(abs2,a)
    return p.order == 4 ? (; action) : (; action, momentum=momentum(p,a), energy=energy(p,a))
end

"""
    budget(p::ViscousWindDysthe, a)

Separate instantaneous wind, viscous and nonlinear contributions to action
and mean wavenumber as in [Carter and Govan (2016)](@cite:Carter2016).
The viscous contribution is linear and selective. The nonlinear contribution
can have either sign and contains no viscosity coefficient. Losses under
`damping` are positive magnitudes. The signed sum is `spectral_mean` in rad/(m s).
A flat surface has zero action rates and an undefined mean rate.

```jldoctest
julia> using WaveEnvelopes

julia> p = ViscousWindDysthe(length=100, waves=10, modes=5, wind_speed=12);

julia> budget(p,coefficients(p,0.1)).growth.action > 0
true
```
"""
function budget(p::ViscousWindDysthe{T}, a) where T
    checkstate(p,a)
    P = abs2.(a)
    m, q = sum(P), only(p.grid.q)
    N = similar(a)
    interaction_term(p)(N,a,0)
    qmean = iszero(m) ? T(NaN) : dot(q,P)/m
    rate(v) = (action=sum(v), spectral_mean=iszero(m) ? T(NaN) : dot(q .- qmean,v)/m)
    growth = rate(2 .* p.linear.growth .* P)
    damping = rate(2 .* p.linear.damping .* P)
    nonlinear = rate(2 .* real.(conj.(a) .* N))
    return (action=growth.action-damping.action, growth, damping, nonlinear,
            spectral_mean=growth.spectral_mean-damping.spectral_mean+nonlinear.spectral_mean)
end

function sideband_growth(p::ViscousWindDysthe{T}, K, A) where T
    κ, d, g = carrier(p), p.grid.depth, p.grid.gravity
    h = abs(parameter(T,:K,K))
    h < κ || throw(ArgumentError("both sidebands must run forward"))
    γ(k) = shelter_growth(k,d,g,p.wind_speed,p.sheltering*p.air_density/(2p.water_density))-2p.viscosity*k^2
    a = p.β*abs2(parameter(T,:A,A))
    upper, lower = γ(κ+h), γ(κ-h)
    x = p.order == 4 ? h/κ : zero(T)
    # Freeze the amplitude but follow its rotating phase. Odd dispersion
    # and the diagonal self-steepening enter only the imaginary trace.
    even = isempty(p.series) ? exact_even_frequency(κ,h,d,g,zero(T)) : h^2*evalpoly(h^2,p.series[3:2:end])
    s = a*(1-x)
    root = sqrt(complex((upper-lower)/2,-even-s)^2 + (s+a*x/2)*(s-a*x/2))
    return (upper+lower)/2 + real(root)
end
