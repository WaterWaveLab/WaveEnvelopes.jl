# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

# Each integration owns its plans. A product of three modes reaches 3K,
# so its aliases miss the retained band [-K,K] when the padded size exceeds 4K.
struct Cubic{T,F,B}
    sea::Sea{T}
    values::Vector{Complex{T}}
    transfer::Vector{Complex{T}}
    forward::F
    backward::B
end
function Cubic(p::Sea{T}) where T
    transforms(T)
    n = length(p.k)
    v = zeros(Complex{T}, nextpow(2, 2n-1))
    return Cubic(p, v, similar(v, n), plan_fft!(v), plan_bfft!(v))
end
Base.deepcopy_internal(c::Cubic, dict::IdDict) = Cubic(Base.deepcopy_internal(c.sea, dict))

@inline place(j, n, m) = j <= n÷2+1 ? j : j+m-n
function field!(c, a)
    v, s = c.values, c.sea.s
    fill!(v, 0)
    @inbounds for j in eachindex(a)
        v[place(j,length(a),length(v))] = s[j]*a[j]
    end
    mul!(v, c.backward, v)
    return v
end

function (c::Cubic)(du::Vector, a::Vector, t)
    if iszero(c.sea.λ)
        fill!(du, 0)
        return nothing
    end
    v = field!(c, a)
    @. v = abs2(v)*v
    mul!(v, c.forward, v)
    p = c.sea
    @inbounds for j in eachindex(a)
        du[j] = -im*p.λ*p.s[j]*(v[place(j,length(a),length(v))]/length(v))
    end
    return nothing
end

# Arrays without host indexing use two bulk transfers per nonlinear evaluation.
function (c::Cubic)(du, a, t)
    b = copyto!(c.transfer, a)
    c(b, b, t)
    copyto!(du, b)
    return nothing
end

interaction_term(p::Sea) = Cubic(p)
function problem(p::Waves)
    L = DiagonalLinear(complex.(p.growth .- p.damping, .-p.ω))
    noise = all(iszero,p.noise) ? nothing : WhiteNoise(p.noise)
    cubic = interaction_term(p)
    return SemilinearProblem(cubic, L; noise, energy=a -> hamiltonian(cubic, host(a)), model=p)
end

method_for(p::Sea) = all(iszero,p.noise) ? GeneralizedLawson(LawsonDP54(), 2) : LawsonDP54()
method_for(p::Train) = all(iszero,p.noise) && all(iszero,p.damping) ? LawsonVerner(8) : LawsonDP54()
function TimeStepper(p::Waves, a; method=nothing, kwargs...)
    checkstate(p, a)
    return TimeStepper(problem(p), a; method=something(method, method_for(p)), kwargs...)
end

"""
    evolve!(a, p, duration; start_time = 0, method = nothing, rtol = 1e-6, atol = nothing,
            first_step = nothing, max_step = nothing, controller = nothing,
            saveat = nothing, observe = nothing, stop_after = nothing,
            max_steps = 10^9, rng = Random.default_rng())
    evolve!(a, p, duration; step, start_time = 0, method = nothing, saveat = nothing,
            observe = nothing, stop_after = nothing, max_steps = 10^9,
            rng = Random.default_rng())
    evolve!(a, p, (t₀, t₁); options...)
    evolve!(a, p, restart; until = restart.final.t, options...)

Return an `Evolution` after advancing the Fourier coefficients `a` in place by a duration, over two times or from a restart.
The first call chooses the steps from a tolerance and the second takes equal steps. The other two
accept the same options but `start_time`. A restart keeps those of its run. The library chooses an
option left at `nothing`, and the help of WaveTimeSteppers explains each of them.
The default method is `GeneralizedLawson(LawsonDP54(), 2)` (combining [Lawson (1967)](@cite:Lawson1967), p. 372, [Dormand and Prince (1980)](@cite:Dormand1980), p. 23, and [Krogstad (2005)](@cite:Krogstad2005), pp. 80–82, Eqs. (57)–(59)), and `LawsonVerner(8)` ([Lawson (1967)](@cite:Lawson1967); [Verner (1978)](@cite:Verner1978), pp. 786–789) for the equations in metres. With noise,
supply a fixed positive `step`. The default then becomes `LawsonDP54()`, which also serves damped waves in metres.

The equations in metres hold for gentle waves. Their run refuses a [`steepness`](@ref) above 0.35 at the start (well below the deep-water limiting steepness near 0.44 of [Williams (1981)](@cite:Williams1981), p. 140) and warns when a
wave passes this limit later. At finite depth it also refuses an initial ratio of bound to free
root mean square elevation above 0.175. Set `regime_check=:warn` when constructing the equation
to warn at either limit. Both modes reject nonfinite initial diagnostics.

```jldoctest
julia> using WaveEnvelopes

julia> p = CubicSchroedinger(points=15);

julia> a = coefficients(p, x -> 1);

julia> evolve!(a, p, 1.0; step=1/32).accepted
32
```
"""
function evolve!(a, p::Waves, time; kwargs...)
    checkstate(p,a)
    return run!(a, p, time; kwargs...)
end
function run!(a, p, time; method=nothing, kwargs...)
    q = problem(p)
    time isa EvolutionRestart && return evolve!(a, q, time; method, kwargs...)
    time isa Union{Real,Tuple{Real,Real}} || throw(ArgumentError("give a duration, a pair of times or a restart"))
    if q.noise !== nothing && get(kwargs, :step, nothing) === nothing
        throw(ArgumentError("noise needs equal steps, give a positive step with evolve!"))
    end
    return evolve!(a, q, time; method=something(method, method_for(p)), kwargs...)
end

"""
    reverse_flow!(a, p)

Return `a` after reversing unforced, undamped motion in place. This uses the time-reversal symmetry of the conservative Hamiltonian wave equations ([Zakharov (1968)](@cite:Zakharov1968), p. 190; [Majda, McLaughlin, and Tabak (1997)](@cite:Majda1997), p. 11). For the dimensionless equations,
conjugate the spatial field by interchanging opposite wavenumbers and conjugating their coefficients.
For one-way waves in metres, conjugate the coefficients in place, which also reflects the spatial
field to keep the direction of propagation.

```jldoctest
julia> using WaveEnvelopes

julia> p = CubicSchroedinger(points=7);

julia> a = coefficients(p, x -> cis(x));

julia> reverse_flow!(a, p)[end] ≈ 1
true
```
"""
function reverse_flow!(a, p::Waves)
    checkstate(p,a)
    closed(p) || throw(ArgumentError("for reversal set noise and net growth to zero"))
    b = host(a)
    mirror!(b, p)
    return b === a ? a : copyto!(a,b)
end
mirror!(b, ::Sea) = conj!(reverse!(b,2,length(b)))
mirror!(b, ::Train) = conj!(b)                      # the field at −x

# The equations of water waves hold for gentle waves. A run looks at the steepness at its start and at every fourth step.
mutable struct Watch{P,F}
    const train::P
    const observe::F
    steps::Int
    largest::Float64
    time::Float64
end
function (w::Watch)(a, t)
    w.observe === nothing || w.observe(a, t)
    w.steps += 1
    if w.steps % 4 == 0
        s = Float64(steepness(w.train, a))
        s > w.largest && ((w.largest, w.time) = (s, Float64(t)))
    end
    return nothing
end

const STEEPEST = 0.35
function evolve!(a, p::Train, time; observe=nothing, kwargs...)
    checkstate(p, a)
    p.regime_check == :off && return run!(a, p, time; observe, kwargs...)
    refuse(text) = p.regime_check == :strict ? throw(RegimeValidityError(text * " Pass regime_check = :warn to run it all the same.")) : @warn text
    s = Float64(steepness(p, a))
    isfinite(s) || throw(RegimeValidityError("The initial steepness is not finite. Check the amplitudes and the working precision."))
    s > STEEPEST && refuse("The steepness is $(round(s, digits=2)), above the limit $STEEPEST of these equations. Waves near 0.44 break. " *
                           "Use a solver of the full equations of water.")
    r = isinf(p.depth) ? 0.0 : Float64(bound_share(p, a))
    isfinite(r) || throw(RegimeValidityError("The bound wave amplitude ratio is not finite. Check the depth and the working precision."))
    r > STEEPEST/2 && refuse("The bound waves carry $(round(r, digits=2)) of the amplitude of the free ones, above the limit $(STEEPEST/2). " *
                             "The water is too shallow for waves of this height. Use an equation of long waves or a solver of the full equations.")
    watch = Watch(p, observe, 0, s, 0.0)
    result = run!(a, p, time; observe=watch, kwargs...)
    s <= STEEPEST < watch.largest && @warn "The steepness reached $(round(watch.largest, digits=2)) at t = $(round(watch.time, sigdigits=4)) s, " *
        "above the limit $STEEPEST of these equations. Compare with a solver of the full equations of water."
    return result
end
