# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

using WaveTimeSteppers
import WaterWaveBenchmarks as WB
include("sea.jl")

# Count the actual nonlinear calls, including work on rejected steps.
function counted(p, a, t, name, x)
    counter = WB.Evaluations()
    q = WaveEnvelopes.problem(p)
    counted! = function(du,u,t)
        counter[] += 1
        q.nonlinear!(du,u,t)
    end
    prob = SemilinearProblem(counted!,q.linear)
    return WB.BenchmarkWave(name, string(name), string(p), "WaveEnvelopes", (; damped=any(!iszero,p.damping)),
        x, p.k, prob, a, t, nothing, u -> conserved_quantities(p,u), counter)
end

function trial(name)
    if name == :driven
        p = band()
        rows = readlines(joinpath(@__DIR__,"state.txt"))[3:end]
        a = [complex(parse.(Float64,split(row))...) for row in rows]
        w = counted(p, a, 5.0, name, surface_nodes(p))
        return w, WB.reference(w)
    end
    b = WB.wave(name)
    n = length(b.x)
    if name in (:breather,:soliton)
        p = CubicSchroedinger(points=n, length=b.parameters.L)
    else
        J = b.parameters.largest
        drag(k) = iszero(k) ? 0.0 : 1/(20abs(k)) + (k/J)^8
        p = MajdaMcLaughlinTabak(points=n, damping=b.parameters.damped ? drag : 0)
    end
    # Retain the origin and phases of each public wave.
    return counted(p,b.initial,b.duration,name,b.x), WB.reference(b)
end

function compare_methods(name)
    w, ref = trial(name)
    println(name, " reference difference ", ref.difference)
    @assert ref.difference < 1e-8
    methods = (GeneralizedLawson(LawsonDP54(),2), GeneralizedLawson(LawsonDP54(),1),
               LawsonDP54(), ETDRK43(), Krogstad43())
    # Include the nonmonotone breather trial at 5e-6 on every sweep.
    settings = [c*10.0^(-j) for j in 4:8 for c in (10,8,6,5,4,3,2,1.5,1.25)]
    push!(settings,1e-8)
    table = WB.compare(w, methods...; errors=(1e-6,), settings, repeats=0, target=ref.state)
    for m in unique(r.method for r in table)
        final = filter(r -> r.method == m, table)[end-1:end]
        @assert all(r -> r.error <= 1e-6, final)
    end
    for row in WB.cost_at(table,1e-6)
        println(name," ",row.method," ",row[3])
    end
    for r in table
        println("trial ",name," ",r.method," ",r.setting," ",r.error," ",r.evaluations," ",r.failure)
    end
end
foreach(compare_methods, Symbol.(ARGS))
