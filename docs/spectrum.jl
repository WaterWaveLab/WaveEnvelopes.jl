# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
using WaveEnvelopes, Random

# A smaller experiment with the short-wave sink moved to the new cutoff.
function spectrum(λ, seed)
    J = 255
    ν = λ > 0 ? 5.39e-48 : 2.1e-47
    γ(k) = iszero(k) ? 1000.0 : 196.61/abs(k)^8 + ν*(1024k/J)^16
    p = MajdaMcLaughlinTabak(; points=2J+1, α=1//2, β=0, λ, damping=γ,
                             growth=k -> 6 <= abs(k) <= 9 ? 0.2 : 0)
    a = random_sea(p, 0.0025/(2J+1); rng=Xoshiro(seed))
    times = 200.25:0.25:400
    run = evolve!(a, p, last(times); rtol=1e-6, saveat=times)
    @assert length(run.samples) == length(times)
    d = joinpath(@__DIR__, "data", "spectrum$(λ)_$seed.csv")
    open(d,"w") do io
        println(io, "# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)")
        println(io, "block,k,power,transfer")
        for (i,block) in enumerate(Iterators.partition(run.samples,200))
            n = sum(b -> abs2.(b),block)/length(block)
            r = sum(b -> transfer(p,b),block)/length(block)
            @assert abs(sum(r)) < 1e-10
            for j in eachindex(n)
                println(io, join((i, p.k[j], n[j], r[j]), ','))
            end
        end
    end
    println((; λ, seed, steps=run.accepted))
end
spectrum(parse(Int,ARGS[1]),parse(Int,ARGS[2]))
