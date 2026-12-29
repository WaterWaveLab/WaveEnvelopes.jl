# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
# Use the same initial states and numerical checks as the four worked examples.
using WaveEnvelopes
using LinearAlgebra: norm

for name in ("focusing", "flume", "ocean", "resonances")
    include(joinpath(@__DIR__, "..", "examples", "tut_$name.jl"))
end

function record(dir, name, columns...)
    open(joinpath(dir, "$name.csv"), "w") do io
        println(io, "# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)")
        for row in eachrow(hcat(columns...))
            @assert all(isfinite, row)
            println(io, join(row, ','))
        end
    end
end

function trajectory(p, a, times; kwargs...)
    run = evolve!(a, p, (first(times), last(times)); saveat=times, kwargs...)
    @assert run.sample_times ≈ times
    run.samples
end

function breathers(dir)
    # Peregrine (1983), p. 27, Eq. (6.7), with t' = t/2. The rational
    # solution lives on the line. Check the whole displayed window for
    # errors from joining its tails in the long periodic box.
    rational(x, t) = cis(t) * (1 - 4(1 + 2im*t)/(1 + 4x^2 + 4t^2))
    times = range(-2.0, 2.0; length=161)
    isolated = CubicSchroedinger(length=96.0, points=2047)
    for (name, p, solution) in (("periodic", tut1_nls, tut1_exact),
                                ("isolated", isolated, rational))
        z = coefficients(p, x -> solution(rem(x, p.length, RoundNearest), first(times)))
        states = trajectory(p, z, times; rtol=1e-10)
        dx = surface_nodes(p)[2]
        n = ceil(Int, 6/dx)
        x = (-n:n) .* dx
        indices = mod.(-n:n, length(z)) .+ 1
        field = stack(envelope(p, a)[indices] for a in states)
        gap = maximum(abs, field - solution.(x, times'))
        println(name, " maximum complex error in the displayed window ", gap)
        @assert gap < (p === isolated ? 1e-6 : 1e-8)
        record(dir, name, x, abs.(field))
    end
    record(dir, "times", times)
end

function focusing(dir)
    periods = 0:40
    z = coefficients(tut1_m3, tut1_init)
    for (name, p, final) in (("nls", tut1_m3, tut1_e3), ("dysthe", tut1_m4, tut1_e4),
                              ("zakharov", tut1_zk, tut1_ez))
        a = coefficients(p, tut1_m3, z)
        states = trajectory(p, a, periods .* tut1_T0; rtol=1e-9)
        η = stack(surface_elevation(p, b) for b in states)
        @assert norm(η[:, end] - final) < 1e-6norm(final)
        record(dir, name, surface_nodes(p), η)
    end
    # Compare both reconstructions of the very same measurements.
    z120 = coefficients(tut1_rec, tut1_eta0, tut1_psi0)
    recovered = surface_elevation(tut1_rec, z120)
    @assert norm(recovered - tut1_eta0) < 1e-12norm(tut1_eta0)
    record(dir, "cutoff", surface_nodes(tut1_wide), tut1_eta0,
           surface_elevation(tut1_cut, tut1_c_cut), recovered)
end

function flume(dir)
    # Increase only the number of display nodes, retaining the 5 by 5 band.
    p = DaveyStewartson(length=(20π, 100π/3), waves=10, modes=(5, 5),
                        gravity=1, depth=1.2, points=(180, 300))
    x, y = surface_nodes(p)
    a = coefficients(p, tut2_seed)
    record(dir, "basin_start", abs.(envelope(p, a)))
    evolve!(a, p, tut2_time; rtol=1e-11, max_step=5)
    @assert norm(a - tut2_pair) < 1e-10
    record(dir, "basin_end", abs.(envelope(p, a)))
    record(dir, "basin_extent", [x[2]*length(x), y[2]*length(y)])

    # Sample a periodic time record at each station, then take simultaneous
    # readings across the flume. The spatial phase is already in the state.
    tank = ShoalingDysthe(period=40, waves=10, modes=7, depth=tut2_bed, points=200)
    group = coefficients(tank, tut2_signal; x=0, signal=:real)
    stations = 0:0.25:tut2_end
    states = trajectory(tank, group, stations; rtol=1e-11)
    @assert norm(group - tut2_group) < 1e-8
    at = 1:4:tank.points
    η = stack(surface_elevation(tank, b; x=s, level=:bernoulli)[at]
              for (s,b) in zip(stations, states))
    A = stack(abs.(envelope(tank, b; x=s)[at]) for (s,b) in zip(stations, states))
    @assert η[1, end] ≈ tut2_level(:bernoulli)[1]
    record(dir, "flume", stations, -bathymetry.(Ref(tank), stations), η', A')
    record(dir, "clock", surface_nodes(tank)[at])
end

function ocean(dir)
    # Reconstruct the two carriers in the plane before adding sidebands.
    p = CrossingSeas(length=(20π, 20π), waves=10, modes=(5, 5), angle=π/3,
                     gravity=1, points=(600, 600))
    x, y = surface_nodes(p)
    η = surface_elevation(p, coefficients(p, 0.12, 0.08))
    record(dir, "crossing", x[1:241], η[1:241, 1:241])
    record(dir, "angles", tut3_angles, stack(tut3_sweep)')

    # Only the bounded current transports the gauge record. The linear
    # current has a limiting velocity of zero at 50 m and no state there.
    q = CurrentEnvelope(; tut3_record..., current=tut3_speed, points=400)
    a = coefficients(q, tut3_incident; fetch=0)
    stations = 0:1:50
    states = trajectory(q, a, stations; step=0.5)
    @assert norm(a - tut3_a) < 1e-11
    V = [current_carrier(q, s).velocity for s in stations]
    W = [current_carrier(tut3_block, s).velocity for s in stations[1:end-1]]
    @assert all(>(0), W) && all(>(0), V)
    record(dir, "speeds", stations, V, [W; 0.0])
    ηg = stack(surface_elevation(q, b; fetch=s) for (s,b) in zip(stations, states))
    A = stack(abs.(envelope(q, b; fetch=s)) for (s,b) in zip(stations, states))
    @assert norm(A[:, end])/norm(A[:, 1]) ≈ tut3_gain
    record(dir, "gauge", surface_nodes(q), ηg, A)
end

function resonances(dir)
    times = 0:1:40
    function wind(speed, expected)
        p = ViscousWindDysthe(; tut4_box..., viscosity=0.002, wind_speed=speed)
        z = coefficients(p, tut4_field)
        states = trajectory(p, z, times; step=0.25)
        k = p.grid.κ .+ only(p.grid.q)
        shift = spectral_mean.(Ref(p), states) .- spectral_mean(p, first(states))
        @assert abs(shift[end] - expected.shift) < 1e-12
        (k=k, initial=abs2.(first(states)), rate=p.linear.growth - p.linear.damping, shift=shift)
    end
    slow = wind(0.7, tut4_weak)
    fast = wind(6.0, tut4_strong)
    record(dir, "wind", slow.k, slow.initial, slow.rate, fast.rate)

    # Sample one intensity cycle. Remove only the linear carrier rotation
    # before reconstructing the surface in the frame of its phase speed.
    p = WiltonRipple(; tut4_match..., points=800)
    z = coefficients(p, tut4_a, tut4_a / sqrt(40))
    seconds = range(0, 2tut4_half; length=length(times))
    states = trajectory(p, z, seconds; step=tut4_half/260)
    a = [abs2(b[3, 1])/tut4_a^2 for b in states]
    b = [p.weight*abs2(b[3, 2])/tut4_a^2 for b in states]
    @assert maximum(abs, a + b .- 21/20) < 1e-11
    @assert a[21] ≈ 1/4 && a[end] ≈ 1
    record(dir, "exchange", times, slow.shift, fast.shift, seconds, a, b)
    η = stack(surface_elevation(p, state .* cis.(p.ω[1]*t .* [1 2]))
              for (t,state) in zip(seconds, states))
    record(dir, "ripple", 100surface_nodes(p)[1:201], 1000η[1:201, :])
end

function samples(dir)
    breathers(dir)
    focusing(dir)
    flume(dir)
    ocean(dir)
    resonances(dir)
end

if abspath(PROGRAM_FILE) == @__FILE__
    mktempdir() do dir
        samples(dir)
        run(`$ARGS -B $(joinpath(@__DIR__, "tutorials.py")) $dir`)
    end
end
