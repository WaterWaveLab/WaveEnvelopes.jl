# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
using WaveEnvelopes
using LinearAlgebra: eigen, norm
using WaterWaveBase: RegimeValidityError

# Act 1. Separate the two half-angles and measure growth in time.
tut3_box = (length=20π, waves=10, modes=5, gravity=1)
tut3_cross(φ) = CrossingSeas(; tut3_box..., angle=2deg2rad(φ))
function tut3_shifts(φ)
    p = tut3_cross(φ)
    d = (p.linear.ω[4, 1] + p.linear.ω[2, 1] - 2p.ω) / 2
    @assert isapprox(800d, 2 - 3cosd(φ)^2; atol=3e-13)
    (800d, 2p.ζ / p.ξ)
end
tut3_angles = 20:60
function tut3_zero(j, lo, hi)
    while hi - lo > 1e-8
        mid = (lo + hi) / 2
        if sign(tut3_shifts(mid)[j]) == sign(tut3_shifts(lo)[j])
            lo = mid
        else
            hi = mid
        end
    end
    (hi + lo) / 2
end
tut3_sweep = tut3_shifts.(tut3_angles)
tut3_roots = (tut3_zero(1, 35, 36), tut3_zero(2, 46, 47))
@assert all(>(0), tut3_sweep[21])
@assert round.(tut3_roots; digits=3) == (35.264, 46.017)
println("Half-angles in degrees for dispersion and coupling ",
        round.(tut3_roots; digits=3))

# Write the rows for each train in its own rotating phase.
function tut3_growth(p)
    a, b, K = 0.12, 0.08, 0.1
    # At fourth order we specialise to opposition on the common line.
    flow = p.order == 4 ? p.ξ * K : 0.0
    s, t = (p.ξ - flow) .* (a^2, b^2)
    u = (2p.ζ + flow) * a * b
    d, f = p.linear.ω[4, :] .- p.ω
    e, h = p.linear.ω[2, :] .- p.ω
    M = [d+s u s u; u f+t u t; -s -u -e-s -u; -u -t -u -h-t]
    if p.order == 4
        @assert p.angle == Float64(π)
        # Here k = 1, the two velocities have opposite signs, and
        # the cross derivatives project to −3ξ/2 and 3ξ/2.
        v₁ = 3p.ξ * K * (a^2 - b^2)
        v₂ = 3p.ξ * K * a * b
        M += [v₁ 0 0 -v₂; 0 v₁ v₂ 0; 0 -v₂ v₁ 0; v₂ 0 0 v₁]
    end
    E = eigen(M)
    j = argmax(imag.(E.values))
    v = E.vectors[:, j]
    rate = sideband_growth(p, K, (a, b))
    @assert rate > 0 && isapprox(rate, imag(E.values[j]); atol=1e-13)
    z = coefficients(p, a, b)
    z[4, :] = 1e-6 .* v[1:2]
    z[2, :] = 1e-6 .* conj.(v[3:4])
    evolve!(z, p, 20; step=0.25)
    measured = log(norm(z[[2, 4], :]) / 1e-6) / 20
    @assert abs(measured - rate) < 1e-10
    round.((rate, measured); digits=9)
end
println("Growth at 60° in 1/s, predicted and measured ",
        tut3_growth(tut3_cross(30)))
function tut3_shear(Ω)
    p = VorticityEnvelope(; tut3_box..., vorticity=Ω)
    w(k) = sqrt(k + (Ω / 2)^2) - Ω / 2
    h = big"1e-10"
    curvature = (w(1+h) - 2w(one(h)) + w(1-h)) / (2h^2)
    @assert p.α ≈ Float64(curvature)
    sideband_growth(p, 0.1, 0.1)
end
tut3_rates = tut3_shear.((-1.2, 0.0, 1.2))
@assert 0 == tut3_rates[1] < tut3_rates[2] < tut3_rates[3]
println("Growth in 1/s for shear −1.2, 0 and 1.2 ",
        round.(tut3_rates; digits=6))
##
# Act 2. Follow an envelope along a current and a field across a jet.
tut3_record = (period=20π, waves=10, modes=7, gravity=1)
tut3_speed(x) = -0.15tanh(x / 10)
tut3_fetch = CurrentEnvelope(; tut3_record..., current=tut3_speed)
# Remove the carrier oscillation from a gauge trace before this step.
tut3_incident(t) = 0.06 * (1 + 0.1cos(t / 10))
tut3_a = coefficients(tut3_fetch, tut3_incident; fetch=0)
@assert maximum(abs, envelope(tut3_fetch, tut3_a; fetch=0)) ≈ 0.066
tut3_flux = conserved_quantities(tut3_fetch, tut3_a).action_flux
function tut3_station(a, x)
    p = tut3_fetch
    s = current_carrier(p, x)
    A = envelope(p, a; fetch=x)
    I = conserved_quantities(p, a; fetch=x)
    @assert s.velocity > 0 && s.intrinsic + tut3_speed(x) * s.k ≈ 1
    @assert abs(I.action_flux / tut3_flux - 1) < 64eps()
    @assert abs(s.flux * sum(abs2, A) / length(A) / tut3_flux - 1) < 64eps()
    sqrt(I.action * current_carrier(p, 0).flux / tut3_flux)
end
evolve!(tut3_a, tut3_fetch, 50; step=0.5)
tut3_gain = tut3_station(tut3_a, 50)
@assert tut3_gain > 1
println("Root mean square amplitude ratio after 50 m ",
        round(tut3_gain; digits=6))
tut3_jet = (length=(16π, 16π), waves=8, modes=(5, 9), gravity=1,
            current=y -> cos(y / 8) / 8)
tut3_field(x, y) = 0.04 * (1 + 0.4im * cos(y / 8) + 0.1cis(x / 8))
function tut3_change(shear)
    p = CurrentEnvelope(; tut3_jet..., shear)
    a = coefficients(p, tut3_field)
    I = conserved_quantities(p, a).action
    evolve!(a, p, 4; step=0.125)
    conserved_quantities(p, a).action / I - 1
end
tut3_jet_rates = tut3_change.((:doppler, :full))
@assert abs(tut3_jet_rates[1]) < 64eps()
@assert abs(tut3_jet_rates[2]) > 1e-5
println("Relative action changes for Doppler and full jets ",
        round.(tut3_jet_rates; digits=7))
##
# Act 3. Locate the blocking speed and the two envelope limits.
function tut3_limit(f)
    try
        f()
        false
    catch err
        err isa RegimeValidityError || rethrow()
        true
    end
end
tut3_block = CurrentEnvelope(; tut3_record..., current=x -> -x / 200,
                             regime_check=:off)
@assert tut3_limit(() -> current_carrier(tut3_block, 50))
@assert tut3_limit(() -> CrossingSeas(; tut3_box..., angle=1, depth=0.4))
tut3_p = tut3_cross(30)
tut3_high = coefficients(tut3_p, 0.2, 0.2)
@assert tut3_limit(() -> evolve!(tut3_high, tut3_p, 1; step=0.1))
println("The three limits stop evolution at −0.25 m/s, kd = 0.4 and ka = 0.4.")
##
# Act 4. Stay on the forward branch and compare the available orders.
tut3_restart = coefficients(tut3_fetch, tut3_incident; fetch=0)
tut3_gains = map(10:10:50) do x
    evolve!(tut3_restart, tut3_fetch, (x-10, x); step=0.5)
    tut3_station(tut3_restart, x)
end
@assert all(>(0), diff(tut3_gains))
@assert norm(tut3_restart - tut3_a) / norm(tut3_a) < 1e-11
println("Amplitude ratios at 10 m intervals ", round.(tut3_gains; digits=4))
@assert tut3_limit(() -> CrossingSeas(; tut3_box..., angle=π/3,
                                        order=4, depth=2))
function tut3_invariants(order, depth)
    p = CrossingSeas(; tut3_box..., angle=π/3, order, depth)
    z = coefficients(p, x -> 0.08 + 0.02cis(x / 10),
                        x -> 0.06 - 0.01cis(-x / 10))
    initial = conserved_quantities(p, z)
    evolve!(z, p, 20; step=0.25)
    final = conserved_quantities(p, z)
    drift = maximum(abs.(values(final) ./ values(initial) .- 1))
    @assert drift < 1e-12
    drift
end
tut3_drifts = tut3_invariants.((3, 4, 3), (Inf, Inf, 2.0))
println("Relative drift, deep orders 3 and 4, finite 3 ",
        round.(tut3_drifts; sigdigits=2))
##
# Act 5. Approach opposition in the plane before projecting onto a line.
function tut3_vector(δ)
    p = CrossingSeas(length=(20π, 20π), waves=10, modes=(5, 5),
                     gravity=1, angle=π-δ, order=4)
    collect(p.H[1])
end
tut3_limit_H = tut3_vector(0.0)
@assert tut3_limit_H ≈ [0.25, -0.75]
tut3_errors = map(δ -> norm(tut3_vector(δ) - tut3_limit_H), [1e-3, 0.01, 0.1])
@assert all(>(0), diff(tut3_errors))
@assert norm(tut3_vector(1e-9) - tut3_limit_H) < 2e-9
tut3_counter = CrossingSeas(; tut3_box..., angle=π)
println("Cross derivative at opposition in the plane ", tut3_limit_H)
println("Cubic growth in 1/s, predicted and measured ",
        tut3_growth(tut3_counter))
tut3_fourth = CrossingSeas(; tut3_box..., angle=π, order=4)
println("Fourth order in 1/s, predicted and measured ",
        tut3_growth(tut3_fourth))
