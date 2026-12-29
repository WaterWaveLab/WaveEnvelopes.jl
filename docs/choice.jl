# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

# Compare elevations at the same physical nodes, with no adjustment of phase or position.
include(joinpath(@__DIR__, "..", "comparisons", "euler.jl"))
using .FullEquations, WaveEnvelopes, LinearAlgebra, Random

const L, κ, g = 2000.0, 2π/50, 9.80665
const header = "# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)"
relative(x, y) = norm(x - y)/norm(y)

function initial(p, sea, ε)
    if !sea
        return coefficients(p, x -> ε/κ * cis(κ*x) * (1 + 0.2cos(2π*4x/L)))
    end
    # Fix a spectrum in wavenumber and use the very same phases at both depths.
    function density(k)
        r = k/κ
        width = r < 1 ? 0.07 : 0.09
        return r^(-3) * exp(-1.25/r^2) * 3.3^exp(-0.5*((sqrt(r) - 1)/width)^2)
    end
    q = Zakharov(length=L, depth=p.depth, modes=12:79)
    a = random_sea(q, density; rng=Xoshiro(1), gaussian=false)
    σ = norm(envelope(q, a))/sqrt(2q.points)
    return coefficients(p, q, a .* (ε/(κ*σ)))
end

function reference(p, a, times, points, rtol)
    water = FullEquations.Water(length=L, depth=p.depth, points=points)
    s = FullEquations.state(water, surface_elevation(p, a), surface_potential(p, a))
    energy = FullEquations.energy(water, s)
    now = 0.0
    return map(times) do t
        if t > now
            s, _ = FullEquations.evolve(water, s, (now, t); rtol)
            now = t
        end
        η, _ = FullEquations.surface(water, s, surface_nodes(p))
        (; η, drift=abs(FullEquations.energy(water, s)/energy - 1))
    end
end

function equations(p)
    group = (; length=L, depth=p.depth, waves=40, modes=79, points=p.points)
    list = Pair{String,Any}["Zakharov" => p, "Dysthe" => Dysthe(; group...),
        "Cubic exact" => Dysthe(; group..., order=3, dispersion=:exact),
        "Schrödinger" => Dysthe(; group..., order=3), "Linear" => nothing]
    if isinf(p.depth)
        for (name, form) in (("Compact", :compact), ("Super compact", :supercompact))
            push!(list, name => DyachenkoZakharov(length=L, modes=p.modes, points=p.points, form=form))
        end
        push!(list, "Elevation" => Dysthe(; group..., form=:elevation))
    end
    return list
end

function elevations(q, p, a, times; rtol)
    if isnothing(q)
        return [surface_elevation(p, a .* cis.(-p.ω .* t)) for t in times]
    end
    @assert q.modes == p.modes && q.points == p.points
    b = coefficients(q, p, a)
    now = 0.0
    return map(times) do t
        t > now && evolve!(b, q, (now, t); rtol)
        now = t
        surface_elevation(q, b)
    end
end

function compare(name, depth, sea, ε)
    p = Zakharov(length=L, depth=depth, modes=1:79, points=601)
    a = initial(p, sea, ε)
    periods = collect(0:10:(sea ? 40 : 70))
    times = periods .* (2π/p.ω[40])
    water = [Threads.@spawn reference(p, a, times, n, tol)
             for (n, tol) in ((2048, 1e-8), (4096, 1e-8), (4096, 1e-10))]
    runs = map(equations(p)) do (label, q)
        Threads.@spawn begin
            η = elevations(q, p, a, times; rtol=1e-9)
            @assert relative(first(η), surface_elevation(p, a)) < 1e-11
            check = elevations(q, p, a, times; rtol=1e-11)
            (; label, η, change=maximum(relative.(η, check)))
        end
    end
    # All reconstructions below use twice the original surface grid. Sampling
    # every second node returns to the same physical positions, with no filter.
    extended = [Threads.@spawn begin
        wide = Zakharov(length=L, depth=depth, modes=1:m, points=2p.points)
        b = coefficients(wide, p, a)
        evolve!(b, wide, last(times); rtol=1e-9)
        (; m, η=surface_elevation(wide, b)[1:2:end])
    end for m in (79, 99, 120, 160, 200)]
    coarse, fine, truth = fetch.(water)
    solutions = fetch.(runs)
    refined = fetch.(extended)
    surface = relative(last(first(solutions).η), first(refined).η)
    band = [(; w.m, error=relative(w.η, last(truth).η), change=relative(w.η, last(refined).η)) for w in refined]
    println(name, " steepness ", steepness(p, a))
    for r in solutions
        println("  ", r.label, " ", relative(last(r.η), last(truth).η), "  Δt ", r.change)
    end
    space = maximum(relative(c.η, f.η) for (c, f) in zip(coarse, fine))
    time = maximum(relative(f.η, t.η) for (f, t) in zip(fine, truth))
    drift = maximum(t.drift for t in truth)
    println("  water Δx ", space, "  Δt ", time, "  energy ", drift, "  band ", band)
    flush(stdout)
    return (; name, p, periods, truth, solutions, space, time, drift, surface, band)
end

function measure()
    cases = [("Gentle", Inf, false, 0.06), ("Steep", Inf, false, 0.10),
             ("Sea", Inf, true, 0.03), ("Bed", 16.0, true, 0.03)]
    runs = [compare(case...) for case in cases]
    open(joinpath(@__DIR__, "data", "choice.csv"), "w") do io
        println(io, header, "\ncase,equation,periods,relative error")
        for r in runs, q in r.solutions, (j, t) in enumerate(r.periods)
            println(io, join((r.name, q.label, t, relative(q.η[j], r.truth[j].η)), ','))
        end
    end
    open(joinpath(@__DIR__, "data", "resolution.csv"), "w") do io
        println(io, header, "\ncase,water grid,water tolerance,water energy,model tolerance,Zakharov reconstruction")
        for r in runs
            println(io, join((r.name, r.space, r.time, r.drift, maximum(q.change for q in r.solutions), r.surface), ','))
        end
    end
    open(joinpath(@__DIR__, "data", "cutoff.csv"), "w") do io
        println(io, header, "\ncase,modes,relative error,relative change from 200 modes")
        for r in runs, b in r.band
            println(io, join((r.name, b.m, b.error, b.change), ','))
        end
    end
    open(joinpath(@__DIR__, "data", "profiles.csv"), "w") do io
        r = runs[2]
        println(io, header, "\nperiods,x,water,Zakharov,Dysthe,Schrödinger")
        for (j, t) in enumerate(r.periods)
            t in (0, 40, 70) || continue
            fields = [only(q.η[j] for q in r.solutions if q.label == name)
                      for name in ("Zakharov", "Dysthe", "Schrödinger")]
            for row in zip(surface_nodes(r.p), r.truth[j].η, fields...)
                println(io, t, ',', join(row, ','))
            end
        end
    end
end

abspath(PROGRAM_FILE) == (@__FILE__) && measure()
