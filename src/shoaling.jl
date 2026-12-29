# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

struct ShoalingDysthe{T<:AbstractFloat,D} <: FetchWaves{T}
    period::T
    waves::Int
    modes::UnitRange{Int}
    points::Int
    depth::D
    gravity::T
    order::Int
    regime_check::Symbol
    ω::Vector{T}
    damping::Vector{T}
    reference::SpatialDysthe{T}
end

function bed_depth(T,depth,x)
    d = depth isa Real ? depth : depth(x)
    d isa Real && T(d) > 0 || throw(ArgumentError("give a positive water depth at fetch $x m (got $d)"))
    return T(d)
end

"""
    ShoalingDysthe(; period, waves, modes, depth, order=4, gravity=nothing,
                     damping=0, points=nothing, regime_check=:strict)

Follow a group over a gently varying bed. Supply `depth(x)` in metres for
fetch `x` in metres, or a constant positive depth. The time window `period`
is in seconds. The inlet is at zero unless the initial fetch is specified.
The state `B = √c_g A` absorbs the shoaling term of
[Djordjević and Redekopp (1978)](@cite:Djordjevic1978), Eqs. (2.14)–(2.20).
Use `order=3` for quadratic inverse dispersion and the cubic equation of
[Zeng and Trulsen (2012)](@cite:Zeng2012), Eqs. (7)–(16). Order four
uses local Hamiltonian Dysthe coefficients and exact local linear phases.
Both choices neglect reflection, breaking and independent free long waves.
Use caution on steep shoals. The cubic model underestimates the peaks in
surface skewness and kurtosis in the experiments of
[Trulsen et al. (2019)](@cite:Trulsen2019), Figs. 4 and 5. Compare also
the simulations of [Lawrence et al. (2021)](@cite:Lawrence2021b), Fig. 8.

The local depth and slope are checked at the integration stages. Resolve
short bed features with `max_step`. The default undamped integration on a
variable bed uses the norm relaxation of [Ketcheson (2019)](@cite:Ketcheson2019),
Eq. (2.1), to enforce action flux. The undamped equation also conserves
momentum flux. Use `x` when reconstructing the envelope or the elevation
downstream. The horizontal interval returned by `domain`
describes the time record and reports the depth at the origin.

```jldoctest
julia> using WaveEnvelopes

julia> p = ShoalingDysthe(period=40, waves=10, modes=5, depth=x -> 6 - tanh(x/100));

julia> a = coefficients(p,0.01);

julia> evolve!(a,p,(0,5));

julia> maximum(abs,envelope(p,a; x=5)) ≈ 0.01 * shoaling_factor(p,0,5)
true
```
"""
function ShoalingDysthe(; period, waves, modes, depth, order=4, gravity=nothing, damping=0,
                          points=nothing, regime_check=:strict)
    P, _, g, mode = fetch_parameters(period,Inf,gravity,regime_check)
    T = typeof(P)
    depth isa Real || applicable(depth,zero(T)) || throw(ArgumentError("give a depth in metres or a function d(x)"))
    d = bed_depth(T,depth,zero(T))
    ref = SpatialDysthe(; period=P,waves,modes,depth=d,order,gravity=g,damping,points,regime_check=mode)
    p = ShoalingDysthe(P,ref.waves,ref.modes,ref.points,depth isa Real ? d : depth,
                       g,ref.order,mode,ref.ω,ref.damping,ref)
    shoal_slope(p,zero(T),d,ref.band.s.κ)
    return p
end
Base.show(io::IO,p::ShoalingDysthe) = print(io,"ShoalingDysthe on ",p.period," s, harmonics ",p.modes,
    ", depth at the origin ",p.reference.depth," m")
domain(p::ShoalingDysthe) = domain(p.reference)
function capabilities(p::ShoalingDysthe)
    free = closed(p) && p.depth isa Real
    return SolverCapabilities(horizontal_dimension=1,domain_type=PeriodicBoxDomain,surface=EnvelopeSurface(),
        variable_bed=true,arbitrary_precision=true,time_reversible=free,
        conserves_energy=false,conserves_momentum=false)
end

"""
    bathymetry(p::ShoalingDysthe, x)

Return the positive depth in metres at fetch `x` in metres. The bottom
elevation is its negative as in [Zeng and Trulsen (2012)](@cite:Zeng2012),
Fig. 2.

```jldoctest
julia> using WaveEnvelopes

julia> p = ShoalingDysthe(period=40, waves=10, modes=5, depth=x -> 8 - x/100);

julia> bathymetry(p,100)
7.0
```
"""
bathymetry(p::ShoalingDysthe{T},x) where T = bed_depth(T,p.depth,parameter(T,:x,x))

"""
    local_wavenumber(p::ShoalingDysthe, x)

Solve the linear dispersion relation at the fixed carrier frequency
and the depth at `x`. The returned phase gradient is in rad/m as in
[Djordjević and Redekopp (1978)](@cite:Djordjevic1978), section 2.

```jldoctest
julia> using WaveEnvelopes

julia> p = ShoalingDysthe(period=40, waves=10, modes=5, depth=x -> 8 - x/100);

julia> local_wavenumber(p,100) > local_wavenumber(p,0)
true
```
"""
local_wavenumber(p::ShoalingDysthe,x) = solve_wavenumber(carrier(p),bathymetry(p,x),p.gravity)

function shoal_slope(p::ShoalingDysthe{T},x,d,k; warned=false) where T
    (p.regime_check == :off || p.depth isa Real || isinf(d)) && return false
    δ = cbrt(eps(T))*max(one(T),abs(x),inv(k))
    slope = abs(bathymetry(p,x+δ)-bathymetry(p,x-δ))/(2δ*k*d)
    if slope > T(1)/10
        if !warned || p.regime_check == :strict
            regime_limit(p.regime_check,"The relative bed slope |d′|/(k d) exceeds 0.1 at fetch $x m. Use a milder slope or resolve reflected waves.")
        end
        return true
    end
    return false
end

function shoal_band(p::ShoalingDysthe{T},x) where T
    d = bathymetry(p,x)
    d == p.reference.depth && return p.reference.band
    k = solve_wavenumber(carrier(p),d,p.gravity)
    checkdepth(k*d,p.regime_check)
    return fetch_band(k,d,p.gravity,p.order,:hamiltonian)
end

"""
    shoaling_factor(p::ShoalingDysthe, x₀, x₁)

Return the linear amplitude ratio `√(c_g(x₀)/c_g(x₁))` at fixed frequency
without attenuation. The group speed varies with the bed as in
[Djordjević and Redekopp (1978)](@cite:Djordjevic1978), Eq. (2.15).

```jldoctest
julia> using WaveEnvelopes

julia> p = ShoalingDysthe(period=40, waves=10, modes=5, depth=5);

julia> shoaling_factor(p,0,100)
1.0
```
"""
shoaling_factor(p::ShoalingDysthe,x₀,x₁) = shoal_band(p,x₀).scale/shoal_band(p,x₁).scale

"""
    coefficients(p::ShoalingDysthe, A; x=0, signal=:auto)

Project the inlet record in metres onto increasing positive frequency
indices at fetch `x` in metres. For a complex envelope use
`coefficients(p, A; x=x0, signal=:envelope)`. For a real wavemaker
record use `signal=:real`. The automatic choice compares the powers in
the carrier band and the modulation band for real data.

The returned amplitudes include the factor `√c_g(x)` from the action
balance of [Djordjević and Redekopp (1978)](@cite:Djordjevic1978),
Eq. (2.15). Use the same starting fetch in `evolve!`.

```jldoctest
julia> using WaveEnvelopes

julia> p = ShoalingDysthe(period=40, waves=10, modes=5, depth=x -> 6 - tanh(x/100));

julia> a = coefficients(p, 0.04; x=20, signal=:envelope);

julia> a ≈ coefficients(p, t -> 0.04cospi(t/2); x=20, signal=:real)
true
```
"""
coefficients(p::ShoalingDysthe,A; x=0,signal=:auto) = fetch_coefficients(p,A,shoal_band(p,x).scale,signal)

"""
    envelope(p::ShoalingDysthe, a; x=0)

Return the complex elevation envelope in metres at the time nodes.
After advancing to fetch `x1` in metres, use `envelope(p, a; x=x1)` to
divide by the local `√c_g(x1)` of
[Djordjević and Redekopp (1978)](@cite:Djordjevic1978), Eq. (2.15).
Omitting `x` uses the group speed at the origin. The spatial phase
is retained and the carrier time factor is removed.

```jldoctest
julia> using WaveEnvelopes

julia> p = ShoalingDysthe(period=40, waves=10, modes=5, depth=x -> 6 - tanh(x/100));

julia> a = coefficients(p, 0.04; x=20, signal=:envelope);

julia> evolve!(a, p, (20, 60));

julia> maximum(abs, envelope(p, a; x=60)) ≈ 0.04 * shoaling_factor(p, 20, 60)
true
```
"""
function envelope(p::ShoalingDysthe,a; x=0)
    checkstate(p,a)
    return fetch_field(p,a ./ shoal_band(p,x).scale)
end
surface_elevation(p::ShoalingDysthe,a; x=0,level=p.order == 3 ? :zeng : :bernoulli) =
    fetch_surface(p,a,shoal_band(p,x),level)
function random_sea(p::ShoalingDysthe,F; x=0, rng=TaskLocalRNG(),gaussian=true)
    return fetch_random(p,F,shoal_band(p,x).scale,rng,gaussian)
end
function shoal_phases!(k,p,b)
    d, g = b.s.depth, p.gravity
    series = inverse_dispersion(b.s.κ,d,g,p.reference.dispersion)
    ω₀ = carrier(p)
    for j in eachindex(k)
        k[j] = fetch_dispersion(p.ω[j],ω₀,d,g,series)
        isfinite(k[j]) && k[j] > 0 || throw(ArgumentError("the local wavenumber is not positive and finite"))
    end
    return k
end
function steepness(p::ShoalingDysthe,a; x=0)
    checkstate(p,a)
    b = shoal_band(p,x)
    k = shoal_phases!(similar(p.ω),p,b)
    return maximum(abs,fetch_field(p,k .* a ./ b.scale))
end
"""
    conserved_quantities(p::ShoalingDysthe, a; x=0)

Return the period average `action_flux = Σ|B_j|²` in m³/s. The call
`conserved_quantities(p, a; x=x1)` uses the stored flux amplitudes directly,
so the station does not rescale the result.

The undamped equation conserves both action flux and momentum flux
`Σω_j|B_j|²`. Only action flux is returned and enforced by the default
variable-bed relaxation of [Ketcheson (2019)](@cite:Ketcheson2019),
Eq. (2.1). The spatial Hamiltonian can vary with depth.

```jldoctest
julia> using WaveEnvelopes

julia> p = ShoalingDysthe(period=40, waves=10, modes=5, depth=x -> 6 - tanh(x/100));

julia> a = coefficients(p, 0.04; x=20, signal=:envelope);

julia> q = conserved_quantities(p, a; x=20);

julia> evolve!(a, p, (20, 60));

julia> conserved_quantities(p, a; x=60).action_flux ≈ q.action_flux
true
```
"""
function conserved_quantities(p::ShoalingDysthe,a; x=0)
    checkstate(p,a)
    return (action_flux=sum(abs2,a),)
end
function reverse_flow!(a,p::ShoalingDysthe)
    p.depth isa Real || throw(ArgumentError("on a variable bed reverse the fetch interval to retrace the same depths"))
    return reverse_flow!(a,p.reference)
end

# Keep a fixed linear part in the integrating factor. Its difference from
# the local symbol enters the stage at the same fetch as the local cubic.
mutable struct ShoalInteraction{P,W,B,V}
    model::P
    work::W
    band::B
    k::V
    depth_warning::Bool
    slope_warning::Bool
end
function interaction_term(p::ShoalingDysthe)
    return ShoalInteraction(p,interaction_term(p.reference).work,p.reference.band,copy(p.reference.k),false,false)
end
Base.deepcopy_internal(c::ShoalInteraction, dict::IdDict) = interaction_term(Base.deepcopy_internal(c.model,dict))

function (c::ShoalInteraction)(du,a,x)
    p = c.model
    u = oftype(p.period,x)
    d = bathymetry(p,u)
    if d != c.band.s.depth
        k = solve_wavenumber(carrier(p),d,p.gravity)
        if p.regime_check != :off && k*d < 1
            if !c.depth_warning || k*d < 1/2 && p.regime_check == :strict
                checkdepth(k*d,p.regime_check)
                c.depth_warning = true
            end
        end
        c.band = fetch_band(k,d,p.gravity,p.order,:hamiltonian)
        shoal_phases!(c.k,p,c.band)
        fetch_weights!(c.work,c.band,length(a))
    end
    c.slope_warning |= shoal_slope(p,u,d,c.band.s.κ; warned=c.slope_warning)
    fetch_cubic!(du,a,c.band,c.work)
    @. du = im*((c.k-p.reference.k)*a-du)
    return nothing
end

function problem(p::ShoalingDysthe)
    L = DiagonalLinear(complex.(-p.damping,p.reference.k))
    return SemilinearProblem(interaction_term(p),L; energy=a -> sum(abs2,a),model=p)
end
method_for(p::ShoalingDysthe) = !closed(p) ? LawsonDP54() :
    p.depth isa Real ? LawsonVerner(8) : Relaxation(LawsonVerner(8))

"""
    evolve!(a, p::ShoalingDysthe, (x₀,x₁); kwargs...)
    evolve!(a, p::ShoalingDysthe, distance; start_time=0, kwargs...)

Advance the flux amplitudes from `x₀` to `x₁` or by a distance in metres.
The keyword `start_time` is the starting fetch. Depth and phase are evaluated
at each stage as required by the variable coefficients of
[Zeng and Trulsen (2012)](@cite:Zeng2012), Eq. (10).

```jldoctest
julia> using WaveEnvelopes

julia> p = ShoalingDysthe(period=40, waves=10, modes=5, depth=5);

julia> a = coefficients(p,0.02; x=10);

julia> evolve!(a,p,2; start_time=10).time
12.0
```
"""
function evolve!(a,p::ShoalingDysthe,distance; kwargs...)
    checkstate(p,a)
    if p.regime_check != :off
        x = distance isa Tuple ? first(distance) : distance isa EvolutionRestart ? distance.time.t : get(kwargs,:start_time,0)
        steepness(p,a;x) > STEEPEST && regime_limit(p.regime_check,"The initial steepness exceeds $STEEPEST. Use gentler waves.")
    end
    return run_fetch!(a,p,distance;kwargs...)
end
