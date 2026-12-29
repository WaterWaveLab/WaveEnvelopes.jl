# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
using WaveEnvelopes
using LinearAlgebra: norm
using WaterWaveBase: RegimeValidityError

# Part 1: Hand prediction and baseline on an exact periodic breather
tut1_L = sqrt(2) * π
tut1_nls = CubicSchroedinger(length=tut1_L, points=63)
tut1_rate = sideband_growth(tut1_nls, 0.0, sqrt(2), 1.0)
@assert isapprox(tut1_rate, 1.0; rtol=1e-13)
tut1_exact(x, t) = cis(t) * (-sqrt(2) * sinh(t) + im * cos(sqrt(2) * x)) /
                   (sqrt(2) * cosh(t) - cos(sqrt(2) * x))
tut1_a = coefficients(tut1_nls, x -> tut1_exact(x, -2.0))
tut1_q0 = conserved_quantities(tut1_nls, tut1_a)
evolve!(tut1_a, tut1_nls, (-2.0, 0.0); rtol=1e-10)
tut1_q1 = conserved_quantities(tut1_nls, tut1_a)
tut1_nodes = surface_nodes(tut1_nls)
tut1_psi = envelope(tut1_nls, tut1_a)
tut1_err = maximum(abs.(tut1_psi .- tut1_exact.(tut1_nodes, 0.0)))
@assert isapprox(abs(tut1_psi[1]), 1 + sqrt(2); atol=1e-9, rtol=0)
@assert tut1_err < 1e-10
@assert abs(tut1_q1.action - tut1_q0.action) < 1e-10
@assert abs(tut1_q1.energy - tut1_q0.energy) < 1e-10
println("Hand growth rate (exact 1): ", round(tut1_rate; digits=6))
println("Peak at focus (exact 1+√2): ", round(abs(tut1_psi[1]); digits=6))
println("Max nodal error on 63 pts: ", round(tut1_err; sigdigits=3))
##
# Part 2: Comparing NLS, Dysthe and Zakharov in metres
tut1_len = 2000.0
tut1_m3 = Dysthe(length=tut1_len, waves=40, modes=79, order=3, points=601)
tut1_m4 = Dysthe(length=tut1_len, waves=40, modes=79, order=4, points=601)
tut1_dz = DyachenkoZakharov(length=tut1_len, modes=1:79, points=601)
tut1_zk = Zakharov(length=tut1_len, modes=1:79, points=601)
tut1_k0 = 2π * 40 / tut1_len
tut1_a0 = 0.10 / tut1_k0
tut1_T0 = 2π / sqrt(9.80665 * tut1_k0)
tut1_init = x -> tut1_a0 * (1 + 0.2cos(tut1_k0 * x / 10))
tut1_c3 = coefficients(tut1_m3, tut1_init)
tut1_c4 = coefficients(tut1_m4, tut1_m3, tut1_c3)
tut1_cd = coefficients(tut1_dz, tut1_m3, tut1_c3)
tut1_cz = coefficients(tut1_zk, tut1_m3, tut1_c3)
tut1_e40 = surface_elevation(tut1_m4, tut1_c4)
@assert tut1_e40 ≈ surface_elevation(tut1_zk, tut1_cz)
tut1_tf = 40 * tut1_T0
evolve!(tut1_c3, tut1_m3, tut1_tf; rtol=1e-9)
evolve!(tut1_c4, tut1_m4, tut1_tf; rtol=1e-9)
evolve!(tut1_cd, tut1_dz, tut1_tf; rtol=1e-9)
evolve!(tut1_cz, tut1_zk, tut1_tf; rtol=1e-9)
tut1_e3 = surface_elevation(tut1_m3, tut1_c3)
tut1_e4 = surface_elevation(tut1_m4, tut1_c4)
tut1_ed = surface_elevation(tut1_dz, tut1_cd)
tut1_ez = surface_elevation(tut1_zk, tut1_cz)
tut1_d3 = 100 * norm(tut1_e3 - tut1_ez) / norm(tut1_ez)
tut1_d4 = 100 * norm(tut1_e4 - tut1_ez) / norm(tut1_ez)
tut1_dd = 100 * norm(tut1_ed - tut1_ez) / norm(tut1_ez)
@assert tut1_d4 < tut1_d3 / 5 && tut1_dd < tut1_d3 / 5
println("40-period elevation gap vs Zakharov (%):")
println("  Cubic NLS: ", round(tut1_d3; digits=2),
        ", Dysthe: ", round(tut1_d4; digits=2),
        ", Super-compact: ", round(tut1_dd; digits=4))
##
# Part 3: Depth guard, steepness limit and silent band cutoff
tut1_shallow_caught = try
    Dysthe(length=2000.0, waves=40, modes=31, depth=3.0)
    false
catch err
    err isa RegimeValidityError
end
@assert tut1_shallow_caught
tut1_steep_caught = try
    p_tmp = Dysthe(length=2000.0, waves=40, modes=31)
    a_tmp = coefficients(p_tmp, 0.40 / tut1_k0)
    evolve!(a_tmp, p_tmp, 10.0)
    false
catch err
    err isa RegimeValidityError
end
@assert tut1_steep_caught
tut1_wide = Zakharov(length=tut1_len, modes=1:160, points=1201)
tut1_cut = Zakharov(length=tut1_len, modes=1:79, points=1201)
tut1_g0 = x -> (0.50 + 0.10cos(4 * 2π * x / tut1_len)) *
               cis(40 * 2π * x / tut1_len) + 0.04cis(100 * 2π * x / tut1_len)
tut1_sea0 = coefficients(tut1_wide, tut1_g0)
tut1_eta0 = surface_elevation(tut1_wide, tut1_sea0)
tut1_psi0 = surface_potential(tut1_wide, tut1_sea0)
tut1_c_cut = coefficients(tut1_cut, tut1_eta0, tut1_psi0)
tut1_miss0 = 100 * norm(surface_elevation(tut1_cut, tut1_c_cut) - tut1_eta0) /
             norm(tut1_eta0)
@assert tut1_miss0 > 5.0
println("Shallow κd < 0.5 caught: ", tut1_shallow_caught)
println("Steepness > 0.35 caught: ", tut1_steep_caught)
println("Silent band-cut RMS error at t = 0 (%): ", round(tut1_miss0; digits=2))
##
# Part 4: Raising the upper cutoff and checking the surface round trip
tut1_rec = Zakharov(length=tut1_len, modes=1:120, points=1201)
tut1_c_rec = coefficients(tut1_rec, tut1_eta0, tut1_psi0)
tut1_rt = 100 * norm(surface_elevation(tut1_rec, tut1_c_rec) - tut1_eta0) /
          norm(tut1_eta0)
@assert tut1_rt < 1e-6
tut1_full = copy(tut1_sea0)
tut1_q_rec0 = conserved_quantities(tut1_rec, tut1_c_rec)
evolve!(tut1_full, tut1_wide, 20 * tut1_T0; rtol=1e-9)
evolve!(tut1_c_rec, tut1_rec, 20 * tut1_T0; rtol=1e-9)
tut1_q_rec1 = conserved_quantities(tut1_rec, tut1_c_rec)
tut1_eta_full = surface_elevation(tut1_wide, tut1_full)
tut1_eta_rec = surface_elevation(tut1_rec, tut1_c_rec)
tut1_gap20 = 100 * norm(tut1_eta_rec - tut1_eta_full) / norm(tut1_eta_full)
@assert tut1_gap20 < 0.1
tut1_de = abs(tut1_q_rec1.energy - tut1_q_rec0.energy)
@assert tut1_de / abs(tut1_q_rec0.energy) < 1e-9
println("Initial round-trip error with modes 1:120 (%): ",
        round(tut1_rt; sigdigits=3))
println("20-period elevation error with modes 1:120 (%): ",
        round(tut1_gap20; digits=4))
##
# Part 5: Continuous growth diagnostic across the finite-depth threshold
tut1_kd_vals = (1.0, 1.30, 1.45, 2.5, Inf)
tut1_rates = map(tut1_kd_vals) do kd
    d = isinf(kd) ? Inf : kd / tut1_k0
    p = Zakharov(length=tut1_len, modes=32:48, depth=d)
    sideband_growth(p, tut1_k0, 0.015 * tut1_k0, 0.08 / tut1_k0) /
        sqrt(9.80665 * tut1_k0 * (isinf(d) ? 1.0 : tanh(kd)))
end
@assert tut1_rates[1] == 0.0 && tut1_rates[2] == 0.0
@assert tut1_rates[3] > 0.0 && tut1_rates[5] > tut1_rates[4] > tut1_rates[3]
println("Continuous growth g_s / ω at K = 0.015κ across κd:")
println("  ", round.(collect(tut1_rates); sigdigits=4))
