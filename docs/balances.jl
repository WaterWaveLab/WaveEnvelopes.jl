# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
using WaveEnvelopes, Random

function experiment(h,seed)
    driven(k) = 2 <= abs(k) <= 3
    p = MajdaMcLaughlinTabak(points=31, β=0, growth=k->driven(k) ? 0.025 : 0,
        damping=k->0.15+(k/10)^4, noise=k->driven(k) ? 0.11 : 0)
    a = coefficients(p,0)
    times = 0:0.25:100
    run = evolve!(a,p,100;step=h,rng=Xoshiro(seed),saveat=times)
    @assert length(run.samples)==length(times)
    data = map(run.samples) do b
        v = conserved_quantities(p,b)
        r = budget(p,b)
        outside = 2sum(p.damping[j]*abs2(b[j]) for j in eachindex(b) if !driven(p.k[j]))
        [v.action, v.energy, r.noise.action+r.growth.action, r.damping.action,
         r.noise.energy+r.growth.energy, r.damping.energy, outside]
    end
    reduce(hcat,data)
end

open(joinpath(@__DIR__,"data","balance.csv"),"w") do io
    println(io, "# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)")
    println(io, "step,seed,start,action,energy,inA,outA,inH,outH,outside,dA,dH")
    for h in (1/16,1/32), seed in 1:32
        m = experiment(h,seed)
        for t in 0:10:90
            i, j = 1+4t, 1+4(t+10)
            avg = (sum(m[:,i+1:j-1],dims=2)[:] + (m[:,i]+m[:,j])/2)/40
            slope = (m[1:2,j]-m[1:2,i])/10
            println(io,join((h,seed,t,avg...,slope...),','))
        end
    end
end
