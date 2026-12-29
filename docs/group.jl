# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

# Groups of waves of 50 m in the full equations of water and in the equations of the library. First a compact group on deep water after
# a hundred periods. Then the level beneath a group on finite depth and the phase of its first harmonic. Last the groups that keep their
# shape, each carried by the water for a hundred periods. Threads share the runs.
include(joinpath(@__DIR__, "..", "comparisons", "euler.jl"))
using .FullEquations, WaveEnvelopes, FFTW, LinearAlgebra

const g, L, κ = 9.80665, 2000.0, 2π/50
const header = "# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)"

bell(x; width=200.0) = exp(-(rem(x, L, RoundNearest)/width)^2/2)
metres(p) = sqrt.(2p.ω ./ g)
amplitude(p, b, y) = [abs(sum(metres(p) .* b .* cis.(p.k .* x))) for x in y]
function carried(p, b, t; points=2048)                     # the free waves after the time t in the full equations
    w = FullEquations.Water(; length=L, depth=p.depth, points)
    s, _ = FullEquations.evolve(w, FullEquations.state(w, surface_elevation(p, b), surface_potential(p, b)), t; rtol=1e-8)
    η, ψ = FullEquations.surface(w, s, surface_nodes(p))
    return coefficients(p, η, ψ), η
end
relative(a, b) = norm(a - b)/norm(b)

function front(; ε=0.1, periods=100)
    p = Zakharov(; length=L, modes=1:79)
    options = (; length=L, waves=40, modes=79)
    ω = sqrt(g*κ)
    t, b = 2π*periods/ω, coefficients(p, x -> ε/κ*cis(κ*x)*bell(x))
    x = range(-L/2, L/2, length=801)
    y = x .+ ω/2κ*t
    runs = map((nothing, Dysthe(; options...), Dysthe(; options..., order=3))) do q
        Threads.@spawn if q === nothing
            amplitude(p, carried(p, b, t)[1], y)
        else
            c = coefficients(q, p, b)
            evolve!(c, q, t; rtol=1e-9)
            amplitude(p, coefficients(p, q, c), y)
        end
    end
    water, dysthe, schroedinger = fetch.(runs)
    open(joinpath(@__DIR__, "data", "front.csv"), "w") do io
        println(io, header, "\nposition,start,water,Dysthe,Schrödinger")
        foreach(row -> println(io, join(row, ',')), zip(x, ε/κ .* bell.(x), water, dysthe, schroedinger))
    end
    return relative(dysthe, water), relative(schroedinger, water)
end

function beneath(; ε=0.08, periods=40, x=2.0)
    d, σ = x/κ, tanh(x)
    p = Zakharov(; length=L, modes=20:60, depth=d, points=1200)
    ω = p.ω[21]
    c, ω_d = ω/2κ*(1 + x*(1-σ^2)/σ), g*κ^2*(1-σ^2)/2ω
    t = 2π*periods/ω
    b, η = carried(p, coefficients(p, x -> ε/κ*cis(κ*x)*bell(x)), t)
    nodes, n = surface_nodes(p), p.points
    k = 2π/L .* [j <= n÷2 ? j : j-n for j in 0:n-1]
    long = 0 .< abs.(k) .< 9.5*2π/L
    B = [sum(b .* cis.((p.k .- κ) .* x)) for x in nodes]
    N = fft(abs2.(B))
    D = [iszero(m) ? d : tanh(abs(m)*d)/abs(m) for m in k]
    level = real(ifft(@. ifelse(long, -(c*κ + D*ω_d)/(g*D - c^2)*N, 0.0im)))
    turning = -(c*κ + d*ω_d)*(g*κ + c*ω_d)/(g*d - c^2)^2
    phase = real(ifft(@. ifelse(long, turning*N/(im*k), 0.0im)))
    band = p.k[1] - 1e-9 .<= k .<= p.k[end] + 1e-9
    first_harmonic = 2ifft(ifelse.(band, fft(η), 0.0im)) .* cis.(-κ .* nodes)
    free = [sum(metres(p) .* b .* cis.((p.k .- κ) .* x)) for x in nodes]
    inwater = real(ifft(ifelse.(long, fft(η), 0.0im)))
    position = rem.(nodes .- c*t, L, RoundNearest)
    open(joinpath(@__DIR__, "data", "beneath.csv"), "w") do io
        println(io, header, "\nposition,elevation,level in the water,level,phase in the water,phase,amplitude")
        for i in sortperm(position)
            println(io, join((position[i], η[i], inwater[i], level[i], angle(first_harmonic[i]/free[i]), phase[i], abs(free[i])), ','))
        end
    end
end

function steady(ε, name; periods=100)
    # Prepare all three packets on the same band. The water may subsequently
    # populate modes above 79, so measure its returned packet through mode 160.
    q = name == "Super compact" ? DyachenkoZakharov(; length=L, modes=1:79) : Dysthe(; length=L, waves=40, modes=79, order=name == "Dysthe" ? 4 : 3)
    p = Zakharov(; length=L, modes=1:160)
    f = breather(q; steepness=ε, wavenumber=κ)
    b, t = coefficients(p, q, f.a), 2π*periods/sqrt(g*κ)
    e, _ = carried(p, b, t; points=ε > 0.16 ? 4096 : 2048)
    x = range(-L/2, L/2, length=801)
    start = amplitude(p, b, x)
    speeds = f.velocity .* range(0.99, 1.04, length=501)
    ends = [amplitude(p, e, x .+ v*t) for v in speeds]
    change, i = findmin(a -> relative(a, start), ends)
    return (; ε, name, peak=steepness(q, f.a), change, faster=speeds[i]/f.velocity - 1,
            x, start, stop=ends[argmin(abs.(speeds .- f.velocity))])
end

groups, flow = Threads.@spawn(front()), Threads.@spawn(beneath())
cases = [(ε, name) for name in ("Schrödinger", "Dysthe", "Super compact") for ε in (0.1, 0.15, 0.2)]
runs = fetch.([Threads.@spawn steady(case...) for case in cases])
println("Errors of the group for Dysthe and Schrödinger: ", fetch(groups))
fetch(flow)
open(joinpath(@__DIR__, "data", "steady.csv"), "w") do io
    println(io, header, "\nequation,epsilon,peak steepness,change of the shape,excess of the speed")
    foreach(r -> println(io, join((r.name, r.ε, r.peak, r.change, r.faster), ',')), runs)
end
open(joinpath(@__DIR__, "data", "steadyshape.csv"), "w") do io
    println(io, header, "\nposition,Schrödinger at the start,after a hundred periods,Dysthe at the start,after a hundred periods")
    s, d = runs[2], runs[5]
    foreach(row -> println(io, join(row, ',')), zip(s.x, s.start, s.stop, d.start, d.stop))
end
