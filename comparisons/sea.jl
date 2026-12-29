# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

using WaveEnvelopes, Random

function band()
    p = MajdaMcLaughlinTabak(points=127, growth=k -> 3 <= abs(k) <= 6 ? 0.06 : 0.0,
        damping=k -> 0.005 + 0.3/(1+k^6) + (k/40)^8)
    return p
end

function driven()
    p, blocks, width = band(), 10, 100.0
    a = 0.03 .* cispi.(2rand(Xoshiro(100),127))
    a[1] = 0
    for i in 1:blocks
        run = evolve!(a,p,width; rtol=1e-7, saveat=0.25:0.25:width)
        q = [conserved_quantities(p,b) for b in run.samples]
        r = [budget(p,b) for b in run.samples]
        avg(f,v) = sum(f,v)/length(v)
        println((; time=i*width, action=avg(x->x.action,q), energy=avg(x->x.energy,q),
            input=avg(x->x.growth.action,r), loss=avg(x->x.damping.action,r),
            drift=avg(x->x.action,r), steps=run.accepted))
        flush(stdout)
    end
    return p,a
end

# Store the actual comparison state because the developed sea is chaotic.
if abspath(PROGRAM_FILE) == @__FILE__
    _, state = driven()
    open(joinpath(@__DIR__,"state.txt"),"w") do io
        println(io, "# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)")
        println(io, "# Real and imaginary parts of the Fourier coefficients at t = 1000")
        foreach(z -> println(io,real(z)," ",imag(z)), state)
    end
end
