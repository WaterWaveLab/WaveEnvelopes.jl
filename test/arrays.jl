# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

using JLArrays

JLArrays.allowscalar(false)
for T in (Float32,Float64)
    p = MajdaMcLaughlinTabak(points=31,length=2T(π))
    a = coefficients(p,x -> 0.1cis(x)+sin(2x))
    b = JLArray(a)
    @test envelope(p,b) == envelope(p,a)
    @test budget(p,b) == budget(p,a)
    evolve!(a,p,1;step=1/32)
    run = evolve!(b,p,1;step=1/32,saveat=[0.5])
    @test only(run.samples) isa JLArray
    @test norm(Array(b)-a) <= 64eps(T)
    @test conserved_quantities(p,b).action ≈ sum(abs2,a)
    @test Array(reverse_flow!(b,p)) ≈ reverse_flow!(a,p)
end
