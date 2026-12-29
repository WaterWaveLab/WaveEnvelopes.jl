# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

using GenericFFT

# The checks shared by all libraries, on a packet of constant form
for build in (T -> DyachenkoZakharov(length=T(1000), modes=8:36), T -> Dysthe(length=T(1000), waves=20, modes=21, depth=T(25)))
    known = Dict()
    solution(T) = get!(known, T) do
        p = build(T)
        p, breather(p; wavenumber=2T(π)*20/1000, steepness=T(3)/20)
    end
    make(T) = ((p, b) = solution(T); (p, copy(b.a)))
    exact(T, t) = ((p, b) = solution(T); b.a .* cis.(-(b.frequency .+ b.velocity .* p.k) .* T(t)))
    report = check_solver(make; times=[1//4, 1//2], atol=T -> T(1)/10^9, exact)
    println(report)
    @test passed(report)
    @test all(q -> any(r -> r.name == q, report), (:precision, :reversal, :solution,
        Symbol("conservation.energy"), Symbol("conservation.momentum"), Symbol("conservation.action")))
end
