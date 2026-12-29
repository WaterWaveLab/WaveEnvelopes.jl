# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
using WaveEnvelopes
using LinearAlgebra

include("examples/tut_ocean.jl")
include("examples/tut_resonances.jl")

function record_ocean(name, columns, rows)
    path = joinpath(@__DIR__, "data", name * ".csv")
    mkpath(dirname(path))
    open(path, "w") do io
        println(io, "# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)")
        println(io, columns)
        for row in rows
            @assert all(isfinite, row)
            println(io, join(row, ','))
        end
    end
end

function crossing_current()
    # The endpoints are directional limits along the bisector.
    angles = map(0:0.5:90) do φ
        d, e = φ == 0 ? (-1.0, 2.0) : φ == 90 ? (2.0, -2.0) : tut3_shifts(φ)
        (φ, d, e)
    end
    record_ocean("trackB_angles", "half_deg,dispersion,coupling", angles)
    p = CurrentEnvelope(; tut3_record..., current=x -> -x / 400)
    inlet = current_carrier(p, 0)
    gain = map(0:95) do x
        s = current_carrier(p, x)
        (x / 100, sqrt(inlet.flux / s.flux))
    end
    record_ocean("trackB_current", "fraction,amplitude", gain)
end

function harmonic_exchange()
    # Evaluate the two linear gaps continuously across both singularities.
    s = tanh(2.0)
    gaps = map(0:0.005:1.2) do T
        ω = sqrt((1 + T) * s)
        ω₂ = sqrt(2 * (1 + 4T) * tanh(4.0))
        c = ((1 + 3T) * s + (1 + T) * tut4_slope) / (2ω)
        (T, ω₂ / ω - 2, c^2 / 2 - 1)
    end
    record_ocean("trackB_gaps", "tension,frequency,speed", gaps)
    p = tut4_pair
    z = coefficients(p, tut4_a, tut4_a / sqrt(40))
    rows = map(0:128) do n
        if n > 0
            evolve!(z, p, tut4_half / 64; step=tut4_half / 256)
        end
        a, b = abs2.(z[3, :]) ./ tut4_a^2
        @assert abs(a + 2b - 21/20) < 1e-12
        (n / 128, a, 2b)
    end
    @assert abs(rows[65][2] - 0.25) < 1e-11
    record_ocean("trackB_exchange", "cycle,fundamental,second_weighted", rows)
end

function shear_and_jet()
    shear = map(-1.5:0.01:1.5) do Ω
        (Ω, tut3_shear(Ω))
    end
    record_ocean("tut_ocean_shear", "shear_s_inv,growth_s_inv", shear)
    function history(shear)
        p = CurrentEnvelope(; tut3_jet..., shear)
        z = coefficients(p, tut3_field)
        initial = conserved_quantities(p, z).action
        map(0:32) do n
            n > 0 && evolve!(z, p, 0.125; step=0.125)
            conserved_quantities(p, z).action / initial - 1
        end
    end
    a, b = history(:doppler), history(:full)
    @assert maximum(abs, a) < 64eps()
    @assert abs(b[end] - tut3_jet_rates[2]) < 1e-13
    record_ocean("tut_ocean_jet", "time_s,doppler,full", zip(0:0.125:4, a, b))
end

function wind_and_pulse()
    function shift(speed)
        p = ViscousWindDysthe(; tut4_box..., viscosity=0.002, wind_speed=speed)
        z = coefficients(p, tut4_field)
        initial = spectral_mean(p, z)
        map(0:80) do n
            n > 0 && evolve!(z, p, 0.5; step=0.25)
            spectral_mean(p, z) - initial
        end
    end
    slow, fast = shift(0.7), shift(6.0)
    @assert abs(slow[end] - tut4_weak.shift) < 1e-13
    @assert abs(fast[end] - tut4_strong.shift) < 1e-13
    record_ocean("tut_resonances_wind", "time_s,slow,fast", zip(0:0.5:40, slow, fast))

    p = LongShortResonance(; tut4_group(tut4_τ)...)
    q, b, centre = -3 / 144, 0.065, 144π
    V = 2p.α * q
    a = tut4_moving.peak
    @assert a ≈ b * sqrt(2p.α * (p.drift - V) / (p.γ * p.μ))
    h = -2p.α * b^2 / p.γ
    f(x) = sech(b * (x - centre))
    z = coefficients(p, x -> a * f(x) * cis(q * (x - centre)), x -> h * f(x)^2)
    evolve!(z, p, 10; step=0.25)
    X, Y = envelope(p, z)
    x = surface_nodes(p)
    @assert 7.77 < 1000maximum(abs, X) < 7.78
    @assert norm(abs.(X) - a * f.(x .- 10V)) < 2e-9 * norm(X)
    @assert norm(Y - h * f.(x .- 10V).^2) < 2e-9 * norm(Y)
    rows = zip(x .- centre .- 10V, abs.(X), Y)
    record_ocean("tut_resonances_pulse", "distance_m,short_m,long_m", rows)
end

crossing_current()
harmonic_exchange()
shear_and_jet()
wind_and_pulse()
