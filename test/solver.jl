# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

using GenericFFT

# At a short time, truncation on these grids is below double precision.
# Use longer runs separately for the space and time refinement checks.
for (name,n) in ((:plane_wave,15),(:soliton,767),(:breather,95))
    function make(T)
        w = WB.wave(name,n;T)
        p = name == :plane_wave ? MajdaMcLaughlinTabak(points=n,length=2T(π)) :
            CubicSchroedinger(points=n,length=w.parameters.L)
        return p,w.initial
    end
    exact(T,t) = WB.exact_solution(WB.wave(name,n;T),t)
    report = check_solver(make;times=[1//65536,1//32768],atol=T->T(1)/10^11,exact)
    println(name," ",report)
    for r in report
        r.name == :precision && haskey(r.data,:errors) && println("Precision ",Float64.(r.data.errors))
    end
    @test passed(report)
    @test all(q -> any(r -> r.name == q,report), (:precision,:reversal,:solution,
        Symbol("conservation.energy"),Symbol("conservation.momentum"),Symbol("conservation.action")))
end

let p = CubicSchroedinger(points=31), a = coefficients(p,x -> 0.1cis(x)+sin(2x))
    b = copy(a)
    run = evolve!(a,p,(2.0,3.0);step=1/64,stop_after=10,saveat=[2.5],method=LawsonRK4())
    @test run.time == 2+10/64
    done = evolve!(a,p,run.restart)
    full = evolve!(b,p,(2.0,3.0);step=1/64,saveat=[2.5],method=LawsonRK4())
    @test a == b && done.samples == full.samples
    @test done.stepper.method == LawsonRK4()
    @test evolve!(a,p,0.01).stepper.method == GeneralizedLawson(LawsonDP54(),2)
end

# The calls as the help prints them, with every option written out.
let common = (; method=nothing, saveat=nothing, observe=nothing, stop_after=nothing, max_steps=10^9, rng=Random.default_rng())
    adaptive = (; rtol=1e-6, atol=nothing, first_step=nothing, max_step=nothing, controller=nothing, common...)
    for noise in (0, 0.1), (short, printed) in (((;), adaptive), ((; step=1/32), (; step=1/32, common...)))
        noise > 0 && isempty(short) && continue
        p = CubicSchroedinger(; points=31, noise)
        method = noise > 0 ? LawsonDP54() : GeneralizedLawson(LawsonDP54(), 2)
        a, b, c = (coefficients(p, x -> 0.5cis(2x) + 0.3cis(-3x)) for _ in 1:3)
        Random.seed!(5); evolve!(a, p, 1.0; short...)
        Random.seed!(5); evolve!(b, p, 1.0; start_time=0, printed...)
        Random.seed!(5); pause = evolve!(c, p, (0.0, 1.0); merge(printed, (; stop_after=3))...).restart
        run = evolve!(c, p, pause; until=pause.final.t, merge(common, (; rng=nothing))...)
        @test a == b == c && run.stepper.method == TimeStepper(p, c; method=nothing).method == method
    end
end

# A restart belongs to its sea. An equal one goes on bit for bit, any other is refused.
let sea(; changes...) = MajdaMcLaughlinTabak(; points=31, changes...), p = sea()
    a = coefficients(p, x -> 0.5cis(2x) + 0.3cis(-3x))
    b = copy(a)
    pause = evolve!(a, p, 1.0; step=1/32, stop_after=5).restart
    @test p == sea() && hash(p) == hash(sea())
    for change in ((; λ=-1), (; β=0), (; length=4π), (; damping=0.5), (; noise=0.1))
        @test p != sea(; change...)
        @test_throws "began with another equation" evolve!(copy(a), sea(; change...), pause)
    end
    evolve!(a, sea(), pause)
    evolve!(b, p, 1.0; step=1/32)
    @test a == b
end
