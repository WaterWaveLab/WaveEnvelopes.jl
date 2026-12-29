# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
using WaveEnvelopes
using LinearAlgebra: norm
using WaterWaveBase: RegimeValidityError

# Follow Davey and Stewartson (1974), Eqs. (3.7)–(3.9).
# Turn the perturbation across the crests, keeping its x component fixed.
# The real part grows as cosh for two equal, real sidebands.
tut2_ds = DaveyStewartson(length=(20π, 100π/3), waves=10, modes=(5, 5),
                         gravity=1, depth=1.2)
tut2_rate = sideband_growth(tut2_ds, (0.1, 0.06), 0.1)
@assert sideband_growth(tut2_ds, (0.1, 0), 0.1) == 0 < tut2_rate
tut2_seed(x, y) = 0.1 + 2e-6cos(0.1x + 0.06y)
tut2_pair = coefficients(tut2_ds, tut2_seed)
tut2_beat(a) = abs(a[2, 2]*conj(a[1]) + a[1]*conj(a[end, end]))
tut2_start = tut2_beat(tut2_pair)
tut2_before = conserved_quantities(tut2_ds, tut2_pair)
tut2_time = 1000.0
evolve!(tut2_pair, tut2_ds, tut2_time; rtol=1e-11, max_step=5)
tut2_after = conserved_quantities(tut2_ds, tut2_pair)
tut2_gain = tut2_beat(tut2_pair) / tut2_start
tut2_measured = acosh(tut2_gain) / tut2_time
@assert isapprox(tut2_measured, tut2_rate; rtol=1e-6)
@assert abs(tut2_after.action / tut2_before.action - 1) < 1e-10
@assert abs(tut2_after.energy / tut2_before.energy - 1) < 1e-10
@assert all(abs.(tut2_after.momentum .- tut2_before.momentum) .< 1e-15)
println("Collinear growth vanishes. Oblique rates in inverse seconds")
println("Prediction and evolution give ",
        round.((tut2_rate, tut2_measured); sigdigits=7))
##
# Use the spatial equations of Kit and Shemer (2002), Eqs. (2.2)–(2.10),
# and the gauge of Fedele and Dutykh (2011), Eq. (8), at fourth order.
# Compare free waves first. All three have exactly the same inlet signal.
tut2_signal(t) = 0.25 * (1 + 0.4cospi(t/20)) * cospi(t/2)
tut2_tank = (period=40.0, depth=4.0)
tut2_cubic = SpatialDysthe(; tut2_tank..., waves=10, modes=7, order=3)
tut2_fourth = SpatialDysthe(; tut2_tank..., waves=10, modes=7)
tut2_broad = SpatialZakharov(; tut2_tank..., modes=7:13)
function tut2_flume(p)
    a = coefficients(p, tut2_signal; signal=:real)
    q = conserved_quantities(p, a)
    evolve!(a, p, 30.0; rtol=1e-12)
    r = conserved_quantities(p, a)
    drift = maximum(abs(v/u - 1) for (u, v) in zip(q, r))
    t = surface_nodes(p)
    phase = p isa SpatialZakharov ? 1 : cis.(-π/2 .* t)
    return (; wave=envelope(p, a) .* phase, drift)
end
tut2_runs = map(tut2_flume, (tut2_cubic, tut2_fourth, tut2_broad))
tut2_z = tut2_runs[3].wave
tut2_gaps = map(r -> 100norm(r.wave - tut2_z)/norm(tut2_z), tut2_runs)
@assert all(r -> r.drift < 1e-11, tut2_runs)
@assert 0 < tut2_gaps[2] < tut2_gaps[1]/2
println("Relative gaps from spatial Zakharov at 30 m in per cent")
println("Cubic and fourth order give ",
        round.(tut2_gaps[1:2]; sigdigits=5))
##
# Find the obstruction before attempting a propagation.
function tut2_rejected(make, reason)
    try
        make()
    catch err
        err isa RegimeValidityError || rethrow()
        return occursin(reason, sprint(showerror, err))
    end
    return false
end
tut2_bar(x) = 3.55 - 0.45tanh(x/0.5)
tut2_shoal(d) = ShoalingDysthe(period=40, waves=10, modes=7, depth=d)
tut2_badbed = tut2_rejected(() -> tut2_shoal(tut2_bar), "slope")
# The scaled resonance example uses σ/ρ = 900/1000 = 0.9 m³/s².
tut2_cap() = DaveyStewartson(length=(20π, 20π), waves=10, modes=(5, 5),
                           gravity=1, depth=2, surface_tension=900)
tut2_resonant = tut2_rejected(tut2_cap, "LongShortResonance")
@assert tut2_badbed && tut2_resonant
println("The steep slope and the long–short resonance both stop the run.")
##
# Use the flux balance of Djordjević and Redekopp (1978), Eq. (2.15).
# Compare Zeng and Trulsen (2012), Eq. (16), with the pressure correction.
# Spread the depth change over many waves. Use a single wave for shoaling
# and a group to distinguish two reconstructions of the mean surface.
tut2_bed(x) = 3.55 - 0.45tanh((x - 80)/40)
tut2_mild = tut2_shoal(tut2_bed)
tut2_end = 160.0
tut2_kmin = solve_wavenumber(π/2, Inf, 9.80665)
@assert (0.45/40)/(3.1tut2_kmin) < 0.05
tut2_a = coefficients(tut2_mild, 0.1)
tut2_flux(a) = conserved_quantities(tut2_mild, a).action_flux
tut2_q = tut2_flux(tut2_a)
evolve!(tut2_a, tut2_mild, (0, tut2_end); rtol=1e-11)
tut2_wave = envelope(tut2_mild, tut2_a; x=tut2_end)
tut2_ratio = shoaling_factor(tut2_mild, 0, tut2_end)
@assert tut2_ratio > 1
@assert maximum(abs.(abs.(tut2_wave) ./ 0.1 .- tut2_ratio)) < 1e-12
@assert abs(tut2_flux(tut2_a)/tut2_q - 1) < 1e-12
# Only action is enforced by relaxation. Check the frequency moment too.
tut2_ω = (2π / tut2_tank.period) .* (7:13)
tut2_momentum(a) = sum(tut2_ω .* abs2.(a))
tut2_group = coefficients(tut2_mild, tut2_signal; x=0, signal=:real)
tut2_n0 = tut2_flux(tut2_group)
tut2_m0 = tut2_momentum(tut2_group)
evolve!(tut2_group, tut2_mild, tut2_end; rtol=1e-11)
@assert abs(tut2_flux(tut2_group)/tut2_n0 - 1) < 1e-12
@assert abs(tut2_momentum(tut2_group)/tut2_m0 - 1) < 1e-10
tut2_level(s) = surface_elevation(tut2_mild, tut2_group; x=tut2_end,
                                 level=s)
tut2_mm = 1000maximum(abs, tut2_level(:zeng) - tut2_level(:bernoulli))
@assert tut2_mm > 0
println("The amplitude ratio is ", round(tut2_ratio; digits=6))
println("The largest level difference is ", round(tut2_mm; digits=4), " mm.")
##
# Invert the frequency and then remove the slope altogether.
tut2_depths = (0.001, 0.1, 1.0, 10.0, 1000.0, Inf)
tut2_residual = map(tut2_depths) do d
    k = solve_wavenumber(π/2, d, 9.80665)
    abs(9.80665k*tanh(k*d)/(π/2)^2 - 1)
end
@assert maximum(tut2_residual) < 16eps()
tut2_flat = tut2_shoal(4.0)
tut2_out = map((tut2_flat, tut2_fourth)) do p
    a = coefficients(p, tut2_signal; signal=:real)
    evolve!(a, p, 30; step=0.25)
    a
end
@assert tut2_out[1] == tut2_out[2]
println("Largest relative dispersion residual ", maximum(tut2_residual))
println("The flat-bed amplitudes agree bit for bit.")
