# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

"""
    breather(p; steepness, wavenumber)

Compute a packet of the unforced projected equation that keeps its form. The result is `(a, velocity, frequency)`, obtained by Petviashvili's stabilized fixed-point iteration with cubic exponent `3/2`, analysed in [Pelinovsky and Stepanyants (2004)](@cite:Pelinovsky2004), pp. 1111–1112 and 1116, Eqs. (1.8)–(1.9) and Theorem 2.8, and [Lakoba and Yang (2007)](@cite:Lakoba2007), pp. 1668–1669.
The packet is centred at `x = 0` modulo the period. Its amplitudes at time `t` are
`a .* cis.(-(frequency .+ velocity .* p.k) .* t)` to the accuracy of the stationary iteration.

The `velocity` is the group speed at the given `wavenumber`, by default that of the carrier of a Dysthe equation. The frequency at this
wavenumber exceeds that of a free wave by the fraction `steepness²/4`, as for the envelope soliton of the cubic Schrödinger equation whose
highest wave has this steepness ([Zakharov and Shabat (1972)](@cite:Zakharov1972), p. 62; [Peregrine (1983)](@cite:Peregrine1983), p. 24, Eq. (5.2)). Long-lived deep-water packets of this kind are studied in [Dyachenko and Zakharov (2008)](@cite:Dyachenko2008), Section 5, [Dyachenko, Kachulin, and Zakharov (2013)](@cite:Dyachenko2013a), p. 3208, and [Slunyaev et al. (2013)](@cite:Slunyaev2013b), pp. 067105-12 to 067105-13. For a Dysthe problem, measure the peak with `steepness(p, b.a)` after
`b = breather(p; steepness=ε)`. It can differ from the input `ε`, especially at finite depth. The validity
checks in `evolve!` apply to the returned waves and can reject a packet even if the iteration converges.
The iteration can also approach a uniform train. It throws an `ArgumentError` if the other modes cannot
be resolved. Try a longer period with more modes at the same bandwidth, or deeper water.

```jldoctest
julia> using WaveEnvelopes

julia> p = DyachenkoZakharov(length=2000, modes=10:80);

julia> b = breather(p; wavenumber=p.k[31], steepness=0.15);

julia> a = copy(b.a);

julia> evolve!(a, p, 100; rtol=1e-9);

julia> isapprox(a, b.a .* cis.(-(b.frequency .+ b.velocity .* p.k) .* 100); rtol=1e-6)
true
```
"""
function breather(p::Train{T}; steepness, wavenumber=nothing) where T
    conservative(p) || no_energy()
    κ = wavenumber === nothing ? carrier(p) : parameter(T, :wavenumber, wavenumber)
    first(p.k) < κ < last(p.k) || throw(ArgumentError("give a wavenumber between $(first(p.k)) and $(last(p.k)) (got $κ)"))
    ε = parameter(T, :steepness, steepness)
    0 < ε <= STEEPEST || throw(ArgumentError("give a steepness between 0 and $STEEPEST (got $steepness)"))
    velocity = isempty(p.series) ? group_speed(p, κ) : evalpoly(κ - carrier(p), p.series[2:end] .* (1:length(p.series)-1))
    frequency = free(p, κ)*(1 + ε^2/4) - velocity*κ
    distance = frequency .+ velocity .* p.k .- p.ω
    all(>(0), distance) || throw(ArgumentError("a free wave of the band runs with the packet, choose a larger steepness or the exact dispersion"))
    φ = complex.(ε/κ .* exp.(-abs.(p.k .- κ) ./ (ε*κ)) ./ metres(p, κ) .* 2T(π) ./ (p.length*ε*κ))
    cubic, F = interaction_term(p), similar(φ)
    limit = 2000
    resolution = sqrt(eps(T))
    for iteration in 1:limit
        cubic!(F, φ, cubic)
        stretch = real(dot(φ, distance .* φ))/real(dot(φ, F))
        stretch > 0 && isfinite(stretch) || break
        next = real.(stretch^(T(3)/2) .* F ./ distance)
        change = norm(next .- φ)
        scale = norm(next)
        φ .= next
        tolerance = iteration == limit ? max(50eps(T), resolution/100) : 50eps(T)
        change < tolerance*scale || continue
        # A single Fourier mode is also a fixed point. Resolve the other modes
        # and check convergence on their scale before accepting a packet.
        _, peak = findmax(abs, φ)
        next[peak] = zero(T)  # φ already holds the full iterate
        rest = norm(next)
        rest > resolution*scale || throw(ArgumentError("no packet was found: only a uniform train is resolved. Try a longer period with more modes or deeper water."))
        change < resolution*rest && return (; a=φ, velocity, frequency)
    end
    throw(ArgumentError("no packet was found for this steepness and depth, a depth above 1.363 over the wavenumber and a wider band help"))
end
function group_speed(p, κ)
    ω, c = dispersion_series(κ, p.depth, p.gravity, 1)
    return c
end
