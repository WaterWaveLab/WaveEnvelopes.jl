# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
using WaveEnvelopes
using LinearAlgebra: norm
using WaterWaveBase: RegimeValidityError

# Act 1. Compare a measured moment change with its spectral budget.
tut4_box = (length=20π, waves=10, modes=7, gravity=1)
tut4_field(x) = 0.03 + 0.01cis(x / 10) + 0.02im * cis(-x / 10)
function tut4_wind(U)
    p = ViscousWindDysthe(; tut4_box..., viscosity=0.002, wind_speed=U)
    a = coefficients(p, tut4_field)
    b = budget(p, a)
    j = spectral_mean(p, a)
    I = sum(abs2, a)
    @assert abs(b.nonlinear.action) < 1e-19
    @assert b.damping.spectral_mean > 0
    @assert b.spectral_mean ≈ b.growth.spectral_mean -
            b.damping.spectral_mean + b.nonlinear.spectral_mean
    function slopes(h)
        z = copy(a)
        evolve!(z, p, h; step=h)
        [(sum(abs2, z) - I) / h, (spectral_mean(p, z) - j) / h]
    end
    measured = 2slopes(0.0005) - slopes(0.001)
    rates = [b.action, b.spectral_mean]
    @assert all(isapprox.(measured, rates; rtol=2e-6))
    evolve!(a, p, 40; step=0.25)
    (gain=b.growth.action, ratio=sum(abs2, a) / I,
     shift=spectral_mean(p, a) - j, error=maximum(abs, measured - rates))
end
tut4_weak, tut4_strong = tut4_wind.((0.7, 6.0))
@assert tut4_weak.gain == 0 < tut4_strong.gain
@assert tut4_weak.ratio < 1 < tut4_strong.ratio
@assert tut4_weak.shift < 0 < tut4_strong.shift
println("Action ratios for slow and fast wind ",
        round.((tut4_weak.ratio, tut4_strong.ratio); digits=5))
println("Changes of mean wavenumber in rad/m ",
        round.((tut4_weak.shift, tut4_strong.shift); digits=7))
println("Largest absolute rate discrepancies for each wind ",
        round.((tut4_weak.error, tut4_strong.error); sigdigits=2))
##
# Act 2. Recover the gravity limit and predict the harmonic return time.
function tut4_cubic(d)
    p = CapillaryGravityNLS(; tut4_box..., depth=d, surface_tension=0)
    q = Dysthe(; tut4_box..., depth=d, order=3)
    # Both differences in this quartet are nonzero.
    β = interaction(q, 1.1, 0.9, 1.0) / (2p.ω)
    @assert isapprox(p.β, β; atol=1e-14)
    @assert sideband_growth(p, 0.05, 0.1) ≈ sideband_growth(q, 1, 0.05, 0.1)
    p.β
end
tut4_cubics = tut4_cubic.((1.2, 1.6, 2.0))
@assert tut4_cubics[1] < 0 < tut4_cubics[2]
println("Gravity coefficients at three depths ",
        round.(tut4_cubics; digits=6))
tut4_cap = CapillaryGravityNLS(; tut4_box..., depth=2, surface_tension=0.1,
                              density=1)
@assert tut4_cap.ω^2 ≈ 1.1tanh(2.0)
@assert tut4_cap.β > tut4_cubics[3]
println("Cubic coefficient with tension at depth 2 ",
        round(tut4_cap.β; digits=6))
tut4_water = (surface_tension=0.0728, density=1000)
tut4_k = wilton_wavenumber(; tut4_water...)
tut4_match = (; length=16π / tut4_k, waves=8, modes=5, tut4_water...)
tut4_pair = WiltonRipple(; tut4_match...)
tut4_a = 0.05 / tut4_k
tut4_z = coefficients(tut4_pair, tut4_a, tut4_a / sqrt(40))
tut4_E = conserved_quantities(tut4_pair, tut4_z)
@assert tut4_E.manley_rowe ≈ 21tut4_a^2 / 20
tut4_K = π / 256 * sum(0:127) do j
    inv(sqrt(1 - 5sinpi(j / 128)^2 / 8))
end
tut4_half = tut4_K / (tut4_a * tut4_pair.coupling[1] * sqrt(3 / 5))
function tut4_exchange(z)
    p = tut4_pair
    evolve!(z, p, tut4_half; step=tut4_half / 256)
    E = conserved_quantities(p, z)
    @assert maximum(abs.(values(E) ./ values(tut4_E) .- 1)) < 1e-12
    abs2.(z[3, :]) ./ tut4_a^2
end
tut4_minimum = tut4_exchange(tut4_z)
tut4_return = tut4_exchange(tut4_z)
@assert isapprox(tut4_minimum, [1/4, 2/5]; rtol=1e-11)
@assert isapprox(tut4_return, [1, 1/40]; rtol=1e-11)
println("Wilton wavelength in cm and intensity period in seconds ",
        round.((200π / tut4_k, 2tut4_half); digits=5))
println("Intensities at the first minimum and return ",
        round.(tut4_minimum; digits=4), " and ", round.(tut4_return; digits=4))
##
# Act 3. Identify which of the two denominators is small.
function tut4_refusal(args, name)
    try
        CapillaryGravityNLS(; args...)
        false
    catch err
        err isa RegimeValidityError || rethrow()
        occursin(name, sprint(showerror, err))
    end
end
# Solve the squared speed equation at k = 1 and depth 2.
tut4_s = tanh(2.0)
tut4_slope = 2sech(2.0)^2
tut4_u, tut4_v = tut4_s + tut4_slope, 3tut4_s + tut4_slope
tut4_b = 2tut4_u * tut4_v - 8tut4_s
tut4_c = tut4_u^2 - 8tut4_s
tut4_τ = (sqrt(tut4_b^2 - 4tut4_v^2 * tut4_c) - tut4_b) / (2tut4_v^2)
tut4_group(τ) = (length=288π, waves=144, modes=287, points=1024,
                 density=1, gravity=1, depth=2, surface_tension=τ)
@assert tut4_refusal(tut4_match, "WiltonRipple")
@assert tut4_refusal(tut4_group(tut4_τ), "LongShortResonance")
println("The harmonic matches at ", round(tut4_k; digits=3), " rad/m.")
println("The speeds match for σ/ρ = ",
        round(tut4_τ; digits=7), " m³/s² in the scaled example.")
##
# Act 4. Keep the resonant field and follow a travelling depression.
tut4_d = 0.01
tut4_kw = wilton_wavenumber(tut4_d; tut4_water...)
tut4_finite = WiltonRipple(; tut4_match..., depth=tut4_d,
                           length=16π / tut4_kw)
@assert tut4_finite.ω[2] ≈ 2tut4_finite.ω[1]
@assert tut4_finite.weight ≈ 1 + tanh(tut4_kw * tut4_d)^2
println("Second intensity weight at 1 cm depth ",
        round(tut4_finite.weight; digits=6))
function tut4_pulse(τ, q)
    p = LongShortResonance(; tut4_group(τ)...)
    V, b, centre = 2p.α * q, 0.065, 144π
    @assert p.α > 0 && V < p.drift
    # Project mass transport and the Bernoulli source at k = g = 1.
    J₀ = sqrt((1 + τ) / tut4_s) / 2
    μ = J₀ / 2 + p.cg * sech(2.0)^2 * J₀^2 / 2
    @assert p.μ ≈ μ
    a = b * sqrt(2p.α * (p.drift - V) / (p.γ * μ))
    f(x, t) = sech(b * (x - centre - V * t))
    A(x, t) = a * f(x, t) * cis(q * (x - centre) + p.α * (b^2 - q^2) * t)
    L(x, t) = -2p.α * b^2 / p.γ * f(x, t)^2
    z = coefficients(p, x -> A(x, 0), x -> L(x, 0))
    I = conserved_quantities(p, z)
    evolve!(z, p, 10; step=0.25)
    J = conserved_quantities(p, z)
    @assert I.mass == J.mass
    @assert maximum(abs.(values(J) ./ values(I) .- 1)) < 1e-12
    X, Y = envelope(p, z)
    x = surface_nodes(p)
    short = norm(X - A.(x, 10)) / norm(X)
    long = norm(Y - L.(x, 10)) / norm(Y)
    @assert max(short, long) < 2e-9
    (mismatch=p.drift, speed=V, peak=a, errors=(short, long))
end
tut4_moving = tut4_pulse(tut4_τ, -3 / 144)
@assert abs(tut4_moving.mismatch) < 1e-14 && tut4_moving.speed < 0
@assert 7.77 < 1000tut4_moving.peak < 7.78
println("Travelling short-wave peak in mm ",
        round(1000tut4_moving.peak; digits=4))
println("Travelling pulse errors in the two profiles ",
        round.(tut4_moving.errors; sigdigits=3))
##
# Act 5. Stop the pulse by giving the two waves different speeds.
tut4_still = tut4_pulse(0.88, 0.0)
@assert tut4_still.speed == 0 < tut4_still.mismatch
@assert tut4_moving.speed < tut4_still.speed
println("Stationary pulse errors in the two profiles ",
        round.(tut4_still.errors; sigdigits=3))
println("Stationary mismatch and matched speed in m/s ",
        round.((tut4_still.mismatch, tut4_moving.speed); digits=6))
