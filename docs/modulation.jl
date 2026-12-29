# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
using WaveEnvelopes, LinearAlgebra

# Two evolutions supply the columns of the perturbation map in the carrier frame.
function measured(p, j, m, A, δ, steps)
    slot(l) = mod(l,length(p.k))+1
    function column(l)
        a = zeros(ComplexF64,length(p.k))
        a[slot(j)], a[slot(l)] = A, δ
        evolve!(a,p,1.0; step=1/steps)
        phase = conj(a[slot(j)])/abs(a[slot(j)])
        [phase*a[slot(j+m)], conj(phase*a[slot(j-m)])] / δ
    end
    log(maximum(abs,eigvals(hcat(column(j+m),column(j-m)))))
end

function record(write_rows, name, header)
    open(joinpath(@__DIR__, "data", name*".csv"), "w") do io
        println(io,"# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)")
        println(io,header)
        write_rows((args...) -> println(io,join(args,',')))
    end
end

record("growth","model,K,prediction,measured,refined") do row
    for model in 1:2
        n, L = 127, 16π
        p = model == 1 ? CubicSchroedinger(points=n,length=L) :
            MajdaMcLaughlinTabak(points=n,length=L)
        j, A = model == 1 ? (0,1.0) : (32,0.4)
        for m in 1:24
            K = p.k[m+1]
            exact = sideband_growth(p,p.k[j+1],K,A)
            r = measured(p,j,m,A,1e-5,128)
            s = measured(p,j,m,A,1e-6,256)
            row(model,K,exact,r,s)
        end
    end
end

initial(x) = 1 + 0.01cos(x)
function focus()
    p = CubicSchroedinger(points=255)
    times = 0:0.05:12
    a = coefficients(p,initial)
    run = evolve!(a,p,12;rtol=1e-11,saveat=times)
    @assert length(times)==length(run.samples)
    record("field","t,modulus in node order") do row
        for (t,b) in zip(times,run.samples)
            row(t,abs.(envelope(p,b))...)
        end
    end
    peaks = [maximum(abs,envelope(p,b)) for b in run.samples]
    t = times[argmax(peaks)]
    println((t, maximum(peaks)))
    record("packet","mode,real,imag") do row
        for (k,z) in zip(p.k,run.samples[argmax(peaks)])
            row(k,real(z),imag(z))
        end
    end
    record("refine","points,tolerance,t,modulus,action,error,tail") do row
        function result(n,tol)
            q = CubicSchroedinger(points=n)
            b = coefficients(q,initial)
            v = conserved_quantities(q,b)
            evolve!(b,q,t;rtol=tol)
            power = abs2.(b)
            tail = sqrt(sum(power[abs.(q.k) .> 0.8maximum(q.k)])/sum(power))
            centre = abs(sum(b))
            drift = abs(conserved_quantities(q,b).action-v.action)
            centre,drift,tail
        end
        ref = first(result(511,1e-12))
        for (n,tol) in [(15,1e-10),(31,1e-10),(63,1e-10),(127,1e-10),(255,1e-10),
                        (127,1e-4),(127,1e-6),(127,1e-8),(255,1e-12)]
            c,d,s = result(n,tol)
            row(n,tol,t,c,d,abs(c-ref),s)
        end
        println("Reference ",ref)
    end
end
focus()

# The breather has a known complex field at the focus.
include("examples/focusing.jl")
record("breather", "fraction of a period,initial modulus,focused modulus") do row
    for s in range(-0.5, 0.5; length=401)
        x = s * sqrt(2)*π
        row(s, abs(pulse(x, -2.0)), abs(pulse(x, 0.0)))
    end
end
record("focus_error", "points,tolerance,largest complex field error") do row
    for n in 15:4:95, tol in (1e-6, 1e-8, 1e-10)
        row(n, tol, focus_error(n, tol))
    end
end
