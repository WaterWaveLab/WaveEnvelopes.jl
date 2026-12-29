# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

using GenericFFT

# The checks shared by all libraries, on a uniform wave
let κ(T) = 2T(π)*20/1000
    make(T) = (p = Zakharov(length=T(1000), modes=16:24, depth=T(30)); (p, coefficients(p, x -> cis(κ(T)*x))))
    exact(T, t) = ((p, a) = make(T); a .* cis(-frequency(p, κ(T), 1)*T(t)))
    report = check_solver(make; times=[1//4, 1//2], atol=T -> T(1)/10^9, exact)
    println(report)
    @test passed(report)
    @test all(q -> any(r -> r.name == q, report), (:precision, :reversal, :solution,
        Symbol("conservation.energy"), Symbol("conservation.momentum"), Symbol("conservation.action")))
end

# A restart goes on bit for bit, and any other equation is refused.
let make(; more...) = Zakharov(; length=1000, modes=12:28, depth=25, more...), p = make()
    a = coefficients(p, x -> 0.5cis(2π*20x/1000) + 0.2cis(2π*23x/1000))
    b = copy(a)
    pause = evolve!(a, p, 10.0; rtol=1e-8, stop_after=3).restart
    @test p != make(modes=12:29)
    for change in ((; depth=26), (; gravity=9.7), (; damping=1e-3), (; points=301))
        @test p != make(; change...)
        @test_throws "began with another equation" evolve!(copy(a), make(; change...), pause)
    end
    evolve!(a, make(), pause)
    run = evolve!(b, p, 10.0; rtol=1e-8)
    @test a == b && run.stepper.method == LawsonVerner(8)
end
