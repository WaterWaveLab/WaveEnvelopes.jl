# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
using WaveEnvelopes, WaveTimeSteppers, Random

function trials(io)
    for focus in (true,false)
        if focus
            p = CubicSchroedinger(points=127)
            start = coefficients(p, x -> 1+0.01cos(x))
            time, reference = 5.95, LawsonVerner(8)
        else
            p = MajdaMcLaughlinTabak(points=63, β=0, damping=k -> iszero(k) ? 0.0 : 0.05+1e-4*k^4)
            start = random_sea(p, k -> 1 <= abs(k) <= 12 ? 0.01 : 0.0; rng=Xoshiro(7))
            time, reference = 10.0, LawsonDP54()
        end
        target = copy(start)
        evolve!(target,p,time; method=reference, rtol=1e-12)
        for rtol in (focus ? (1e-6,1e-9) : (1e-6,))
            row = Any[focus ? "Focus" : "Sea", rtol]
            for method in (nothing,LawsonDP54(),ETDRK43(),LawsonVerner(8))
                !focus && method isa LawsonVerner && (append!(row, ("","")); continue)
                a = copy(start)
                run = evolve!(a,p,time; method,rtol)
                err = maximum(abs,envelope(p,a) - envelope(p,target))
                push!(row,run.evaluations,err)
            end
            println(io,join(row,','))
        end
    end
end

function direct(q,h,a)
    s(x) = abs(x)^(-one(x)/4)
    Ω = sqrt(q)+s(q)^4*a^2
    diagonal(k) = sqrt(k)-Ω+2s(q)^2*s(k)^2*a^2
    d = (diagonal(q+h)+diagonal(q-h))/2
    b = s(q)^2*s(q+h)*s(q-h)*a^2
    return sqrt(max(b^2-d^2,zero(b)))
end

function pairsurvey(io)
    p = MajdaMcLaughlinTabak(points=15)
    for v in ((1e4,1e-3,1e-2),(1e6,1e-2,1e-2),(1e4,1e-4,1e-3))
        rate, ref = sideband_growth(p,v...), direct(BigFloat.(v)...)
        @assert abs(rate-ref) <= eps(rate)
        println(io,join((v...,direct(v...),rate),','))
    end
end

function comparisons(io)
    record(name,x) = println(io,name,",",Float64(x))
    p = MajdaMcLaughlinTabak(points=31)
    a = coefficients(p,x -> cis(4x)/2)
    evolve!(a,p,5;rtol=1e-11)
    record("carrierError",abs(a[5]-cis(-5*BigFloat(33)/16)/2))
    z = coefficients(p,x -> cis(3x)+cis(4x+1)/2+cis(5x)/3)
    r = transfer(p,z)
    record("exchange",maximum(abs,r))
    record("remainder",abs(sum(r)))
    p = CubicSchroedinger(points=255,length=40.0)
    a = coefficients(p,x -> sech(x-20))
    evolve!(a,p,4;rtol=1e-10)
    record("packetError",maximum(abs,envelope(p,a)-[sech(BigFloat(x)-20)*cis(big"2.0") for x in surface_nodes(p)]))
    p = CubicSchroedinger(points=63,length=sqrt(2)*π)
    function focus(x,t)
        y = sqrt(oftype(x,2))
        z = cos(y*x)
        cis(t)*complex(-y*sinh(t),z)/(y*cosh(t)-z)
    end
    a = coefficients(p,x -> focus(x,-2.0))
    evolve!(a,p,2;rtol=1e-10)
    record("breatherError",maximum(abs,envelope(p,a)-[focus(BigFloat(x),big"0.0") for x in surface_nodes(p)]))
    p = CubicSchroedinger(points=63)
    start = coefficients(p,x -> 1+0.01cos(x))
    a = copy(start)
    for _ in 1:2
        evolve!(a,p,5.95;rtol=1e-10)
        reverse_flow!(a,p)
    end
    record("returnError",maximum(abs,envelope(p,a)-envelope(p,start)))
    p = CubicSchroedinger(points=7,λ=0,damping=0.5,growth=0.1,noise=0.4)
    powers = map(1:400) do seed
        a = coefficients(p,0)
        evolve!(a,p,2;step=1/64,rng=Xoshiro(seed))
        abs2(Complex{BigFloat}(a[2]))
    end
    n = length(powers)
    avg = sum(powers)/n
    record("samplePower",avg)
    record("powerError",sqrt(sum(x -> (x-avg)^2,powers)/(n*(n-1))))
    record("exactPower",-expm1(-BigFloat(8)/5)/5)
end

if abspath(PROGRAM_FILE) == @__FILE__
    setprecision(256) do
        for (name,header,run) in (
            ("trials","wave,tolerance,generalized,error,plain,error,exponential,error,verner,error",trials),
            ("pairs","q,K,A,direct,stable",pairsurvey), ("examples","quantity,value",comparisons))
            open(joinpath(@__DIR__,"data",name*".csv"),"w") do io
                println(io,"# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)")
                println(io,header)
                run(io)
            end
        end
    end
end
