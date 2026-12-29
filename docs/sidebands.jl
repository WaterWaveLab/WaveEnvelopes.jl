# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

# How fast do the neighbours of a uniform wave grow in the water itself? Twenty waves of the steepness ε fill the box, and one neighbour gets
# a thousandth of their amplitude, first the shorter wave and then the longer one. The full equations carry the surface over many periods.
# The two runs give the linear map of the pair over this time, whose largest eigenvalue is the growth. Threads share the runs.
include(joinpath(@__DIR__, "..", "comparisons", "euler.jl"))
using .FullEquations, WaveEnvelopes, LinearAlgebra

const waves, κ = 20, 2π/50
const L = 2π*waves/κ

function measured(depth, ε, j; periods=30, δ=1e-3)
    p = Zakharov(; length=L, modes=waves-12:waves+12, depth, points=405, regime_check=:off)
    w = FullEquations.Water(; length=L, depth, points=1024)
    ω = p.ω[13]
    carrier = ε/κ*sqrt(9.80665/2ω)
    columns = map((j, -j)) do shift
        b = zeros(ComplexF64, 25)
        b[13], b[13+shift] = carrier, δ*carrier
        s, _ = FullEquations.evolve(w, FullEquations.state(w, surface_elevation(p, b), surface_potential(p, b)), periods*2π/ω; rtol=1e-9)
        c = coefficients(p, FullEquations.surface(w, s, surface_nodes(p))...)
        turn = c[13]/abs(c[13])
        [c[13+j]/turn, conj(c[13-j]/turn)] ./ (δ*carrier)
    end
    return log(maximum(abs, eigvals(hcat(columns...))))/(2π*periods)          # over the frequency of the carrier
end

cases = [(x, ε, j) for x in (Inf, 2.0), ε in (0.05, 0.1), j in 1:12 if ε == 0.1 || j <= 6]
rates = zeros(length(cases))
Threads.@threads :dynamic for i in eachindex(cases)
    x, ε, j = cases[i]
    rates[i] = measured(x/κ, ε, j)
end
const names = ("Zakharov", "Dysthe", "Schrödinger")
function equations(x)
    options = (; length=L, waves, modes=39, depth=x/κ, regime_check=:off)
    return (Zakharov(; length=L, modes=1:39, depth=x/κ, regime_check=:off), Dysthe(; options...), Dysthe(; options..., order=3))
end
predicted(family, ε, r) = [sideband_growth(p, κ, r*κ, ε/κ)/p.ω[20] for p in family]
families = Dict(x => equations(x) for x in (Inf, 2.0))
open(joinpath(@__DIR__, "data", "sidebands.csv"), "w") do io
    println(io, "# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)")
    println(io, "depth,steepness,separation,water,", join(names, ','))
    for ((x, ε, j), rate) in zip(cases, rates)
        println(io, join((x, ε, j/waves, rate, predicted(families[x], ε, j/waves)...), ','))
    end
end
open(joinpath(@__DIR__, "data", "sidecurves.csv"), "w") do io
    println(io, "# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)")
    println(io, "depth,separation,", join(names, ','))
    for x in (Inf, 2.0), r in range(0, 0.4, length=241)
        println(io, join((x, r, predicted(families[x], 0.1, r)...), ','))
    end
end
