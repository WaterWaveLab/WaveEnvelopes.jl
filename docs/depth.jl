# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
using WaveEnvelopes

# A long group in water of the depth d, compared with the same group on deep water, for q = κd.
# Hasimoto and Ono (1972), p. 807, Eqs. (4.6) and (4.7), with the units g = κ = 1.
function ratios(q)
    σ = tanh(q)
    p = 1 - σ^2
    s = σ + p*q
    dispersion = ((σ - p*q)^2 + 4p*(q*σ)^2) / (σ*sqrt(σ))
    focusing = ((9 - 10σ^2 + 9σ^4)/2σ^2 - (4σ + 2p*s + q*p^2)/(q - s^2/4σ)) / (4σ*sqrt(σ))
    (; speed=sqrt(σ), dispersion, focusing)
end

function record(write_rows, name, header)
    open(joinpath(@__DIR__, "data", name*".csv"), "w") do io
        println(io, "# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)")
        println(io, header)
        write_rows((args...) -> println(io, join(args, ',')))
    end
end

record("depth", "depth,speed,dispersion,focusing") do row
    for q in sort([1.5, 2, 3, 5, 10, 20, (10.0 .^ range(log10(1.2), log10(50); length=121))...])
        row(q, ratios(q)...)
    end
end

# The disturbance of the cover, with the coefficients that belong to each depth. The units of
# length and time stay those of deep water.
record("shallower", "time,deep,ten,five,three,two") do row
    times = 0:0.1:16
    crests = map([Inf, 10, 5, 3, 2]) do q
        r = isinf(q) ? (; dispersion=1.0, focusing=1.0) : ratios(q)
        p = CubicSchroedinger(points=127, dispersion=r.dispersion/2, λ=-r.focusing)
        run = evolve!(coefficients(p, x -> 1 + 0.01cos(x)), p, last(times); rtol=1e-9, saveat=times)
        [maximum(abs, envelope(p, a)) for a in run.samples]
    end
    for (j, t) in enumerate(times)
        row(t, (c[j] for c in crests)...)
    end
end
