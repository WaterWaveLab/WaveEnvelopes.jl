# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

using GenericFFT, DoubleFloats

# A single mode exercises the transform pair and the rotating nonlinear term.
for T in (Float32,Float64,Double64,BigFloat)
    p = MajdaMcLaughlinTabak(points=9,length=2T(π))
    a = coefficients(p,x -> T(1)/4*cis(2x))
    @test eltype(a) == Complex{T}
    roundtrip = maximum(abs,envelope(p,a) .- cis.(2 .* surface_nodes(p))./4)
    @test roundtrip < 512eps(T)
    @test conserved_quantities(p,a).energy isa T
    exact(t) = cis(-(sqrt(T(2))+T(1)/32)*t)/4
    h = T(1)/1000
    evolve!(a,p,4h; step=h)
    err = abs(a[3]-exact(4h))
    println(T," round trip ",roundtrip," wave ", err)
    # Roundoff and the sixth-order local defect both contribute.
    @test err < 512eps(T) + h^6
end

function allocations(T)
    p = MajdaMcLaughlinTabak(points=127,length=2T(π))
    a = coefficients(p,x -> cis(x) * (1 + cos(2x)/4))
    s = TimeStepper(p,a)
    h = T(1)/128
    step!(a,s,h)
    step!(a,s,h)
    return @allocated step!(a,s,h)
end
for T in (Float32,Float64)
    bytes = allocations(T)
    println(T," step bytes ",bytes)
    @test iszero(bytes)
end
