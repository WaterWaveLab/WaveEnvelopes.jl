# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

using WaveEnvelopes, LinearAlgebra

# Follow the encounter in the frame midway between the two group velocities.
# In the units of this example a length of one metre gives g = 1 m/s².
function encounter(modes, rtol)
    p = DyachenkoZakharov(; length=2π, gravity=1, modes, form=:compact, points=3072)
    first = breather(p; wavenumber=64, steepness=sqrt(0.04/8))
    second = breather(p; wavenumber=81, steepness=sqrt(0.04/9))
    a = first.a .* cis.(-π/2 .* p.k) + second.a .* cis.(-3π/2 .* p.k)
    action = sum(abs2, a)
    speed = (first.velocity + second.velocity)/2
    times = range(0, 288π, length=181)
    samples = evolve!(a, p, last(times); rtol, saveat=collect(times)).samples
    @assert length(samples) == length(times)
    drift = maximum(abs(sum(abs2, b)/action - 1) for b in samples)
    fields = [envelope(p, b .* cis.(p.k .* (speed*t))) for (t, b) in zip(times, samples)]
    return (; times, x=surface_nodes(p) .- π, fields, drift)
end

function measure_encounter()
    main, wide, tight = fetch.([Threads.@spawn encounter(m, tol)
        for (m, tol) in ((256, 1e-9), (384, 1e-9), (256, 1e-11))])
    change(r) = maximum(norm(a-b)/norm(b) for (a,b) in zip(main.fields, r.fields))
    dir = joinpath(@__DIR__, "data")
    credit = "# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)"
    open(joinpath(dir, "encounter.csv"), "w") do io
        println(io, credit, "\ntime,amplitude at equally spaced nodes from minus pi")
        for (t, f) in zip(main.times, main.fields)
            println(io, t, ',', join(abs.(f[1:6:end]), ','))
        end
    end
    open(joinpath(dir, "encounter_checks.csv"), "w") do io
        println(io, credit, "\nband,tolerance,action")
        println(io, join((change(wide), change(tight), main.drift), ','))
    end
    @show change(wide) change(tight) main.drift
end

abspath(PROGRAM_FILE) == (@__FILE__) && measure_encounter()
