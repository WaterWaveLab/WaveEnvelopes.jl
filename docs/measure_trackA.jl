# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

# Run from the library with julia --project=. docs/measure_trackA.jl.
# Keep the inlet, wave band and depth identical to the flume example.
using Random: Xoshiro
using WaveTimeSteppers: LawsonVerner
include("examples/tut_flume.jl")

function record(write_rows, key, headings)
    open(joinpath(@__DIR__, "data", key * ".csv"), "w") do io
        println(io, "# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)")
        println(io, headings)
        write_rows((xs...) -> println(io, join(xs, ',')))
    end
end

# Davey and Stewartson (1974), Eqs. (3.7)–(3.9).
function directions()
    record("trackA_oblique", "Kx,Ky,growth_per_s") do row
        for y in 0:0.001:0.18, x in 0:0.001:0.24
            row(x, y, sideband_growth(tut2_ds, (x,y), 0.1))
        end
    end
    # Djordjevic and Redekopp (1977), Eqs. (2.13)–(2.17), with the
    # corrected coefficients derived in the chapter on planar packets.
    record("trackA_capillary", "B,kd,alpha,detuning,growth_per_s") do row
        for d in 0.8:0.01:2.6, B in 0:0.005:1.6
            s = tanh(d)
            ω = sqrt((1+B)*s)
            c = ((1+3B)*s+(1+B)*d*(1-s^2))/(2ω)
            α = 1-c^2/d
            detuning = sqrt(2*(1+4B)*tanh(2d))/ω - 2
            # Omit a neighbourhood of both resonances and the oblique pole.
            growth = if min(abs(detuning),abs(α),abs(α+1)) < 0.05
                NaN
            else
                p = DaveyStewartson(length=(20π,20π), waves=10, modes=(3,3),
                    gravity=1, depth=d, density=1000, surface_tension=1000B,
                    regime_check=:off)
                sideband_growth(p, (0.08,0.08), 0.05)
            end
            row(B,d,α,detuning,growth)
        end
    end
end

function passage()
    record("tut_flume_growth", "time_s,linear_gain,measured_gain") do row
        a = coefficients(tut2_ds, tut2_seed)
        for t in 0:25:1000
            t > 0 && evolve!(a,tut2_ds,25; rtol=1e-11,max_step=5)
            row(t,cosh(tut2_rate*t),tut2_beat(a)/tut2_start)
        end
    end
    record("tut_flume_level","time_s,zeng_m,bernoulli_m,difference_mm") do row
        z, b = tut2_level(:zeng), tut2_level(:bernoulli)
        for (t,u,v) in zip(surface_nodes(tut2_mild),z,b)
            row(t,u,v,1000*(u-v))
        end
    end
    # Measure the three relative drifts for each model separately.
    models = (tut2_cubic,tut2_fourth,tut2_broad)
    function inlet(p)
        a = coefficients(p,tut2_signal; signal=:real)
        return a,conserved_quantities(p,a)
    end
    states = map(inlet,models)
    headings = "x_m,cubic_pct,fourth_pct," * join(
        (name*"_"*field for name in ("cubic","fourth","broad")
                         for field in ("action","momentum","energy")),',')
    record("trackA_flume",headings) do row
        for x in 0:30
            # Each station is an independent propagation from the same inlet.
            result = map(models,states) do p,(a,q)
                b = copy(a)
                x > 0 && evolve!(b,p,x; rtol=1e-12)
                phase = p isa SpatialZakharov ? 1 : cis.(-π/2 .* surface_nodes(p))
                r = conserved_quantities(p,b)
                drift = [abs(v/u-1) for (u,v) in zip(q,r)]
                (wave=envelope(p,b) .* phase,drift=drift)
            end
            z = result[3].wave
            gap(i) = 100norm(result[i].wave-z)/norm(z)
            row(x,gap(1),gap(2),reduce(vcat,[r.drift for r in result])...)
        end
    end
end

# Each record has its own mean and variance. Kurtosis includes the Gaussian 3.
function moments(p,a,x,level)
    y = surface_elevation(p,a; x,level)
    y .-= sum(y)/length(y)
    y ./= sqrt(sum(abs2,y)/length(y))
    return [sum(v -> v^3,y),sum(v -> v^4,y)] ./ length(y)
end

# Zeng and Trulsen (2012), Eqs. (16)–(18) and Figs. 2, 6 and 7.
function ramp(; modes=301, step=0.5, runs=64, rms=0.1, regime=:off)
    bed(x) = 10-9clamp(x/200,0,1)
    p = ShoalingDysthe(period=2π*159, waves=159, modes=modes, depth=bed,
                        order=3, gravity=1, regime_check=regime)
    rng = Xoshiro(822)
    xs = collect(0.0:10:600)
    avg = zeros(2,length(xs))
    # Include each inlet when counting records above the steepness limit.
    peaks = zeros(runs,length(xs))
    ω = 2π/p.period .* (159-modes÷2:159+modes÷2)
    scale = norm(coefficients(p,1.0))
    for r in 1:runs
        phases = rand(Xoshiro(rand(rng,UInt64)),317)[159-modes÷2:159+modes÷2]
        a = exp.(-0.25 .* ((ω .- 1) ./ 0.05).^2) .* cis.(2π .* phases)
        a .*= rms*scale/norm(a)
        left = -300.0
        peak = steepness(p,a; x=left)
        for (j,x) in enumerate(xs)
            evolve!(a,p,(left,x); step,method=LawsonVerner(8))
            peak = max(peak,steepness(p,a; x))
            peaks[r,j] = peak
            avg[:,j] .+= moments(p,a,x,:zeng) ./ runs
            left = x
        end
    end
    return xs,avg,p,peaks
end

function slow_bed()
    xs,avg,p,peaks = ramp()
    _,mild,_,low = ramp(rms=0.04,regime=:strict)
    @assert maximum(low) <= 0.35
    _,wide_step,_,_ = ramp(step=1.0)
    _,few,_,_ = ramp(modes=257)
    record("trackA_ramp","x,depth,amplitude_ratio,skewness,kurtosis," *
           "skewness_dx1,kurtosis_dx1,skewness_257,kurtosis_257," *
           "count_above_035_through_x,max_steepness_through_x," *
           "skewness_rms004,kurtosis_rms004,max_steepness_rms004_through_x") do row
        for (j,x) in enumerate(xs)
            row(x,bathymetry(p,x),shoaling_factor(p,0,x),avg[:,j]...,
                wide_step[:,j]...,few[:,j]...,count(>(0.35),peaks[:,j]),
                maximum(peaks[:,j]),mild[:,j]...,maximum(low[:,j]))
        end
    end
end

# Trulsen, Raustøl, Jorde and Rye (2019), Eq. (2.1), Fig. 2 and Table 1.
# The steep bar of run 3 lies outside the mild-slope assumption.
function bar(row,order,modes; runs=2048,step=0.05)
    bed(x) = 0.53-0.42clamp(min(x,4.8-x)/1.6,0,1)
    p = ShoalingDysthe(period=1.1*64,waves=64,modes=modes,depth=bed,
                       order=order,regime_check=:off)
    function spectrum(ω)
        z = ω/(2π/1.1)
        width = z > 1 ? 0.09 : 0.07
        exp(-1.25/z^4)*3.3^exp(-0.5*((z-1)/width)^2)/z^5
    end
    xs = [-0.4,0.0,1.6,1.9,2.2,2.6,3.2,4.8,5.6]
    rng = Xoshiro(822)
    ω = 2π/p.period .* (64-modes÷2:64+modes÷2)
    scale = norm(coefficients(p,1.0;x=-10.78))
    data = zeros(2,length(xs),2,runs)
    levels = (:zeng,:bernoulli)
    for r in 1:runs
        phases = rand(Xoshiro(rand(rng,UInt64)),127)[64-modes÷2:64+modes÷2]
        a = sqrt.(spectrum.(ω)) .* cis.(2π .* phases)
        a .*= sqrt(2)*0.025/4*scale/norm(a)
        left = -10.78
        for (j,x) in enumerate(xs)
            h = (x-left)/ceil(Int,(x-left)/step)
            evolve!(a,p,(left,x);step=h,method=LawsonVerner(8))
            for (l,level) in enumerate(levels)
                data[:,j,l,r] .= moments(p,a,x,level)
            end
            left = x
        end
    end
    function summary(v)
        μ = sum(v)/runs
        return μ,sqrt(sum(abs2,v .- μ)/(runs*(runs-1)))
    end
    for (l,level) in enumerate(levels), (j,x) in enumerate(xs)
        y = data[:,j,l,:]
        Δ = y - data[:,2,l,:]
        row(order,modes,level,runs,x,summary(y[1,:])...,summary(y[2,:])...,
            summary(Δ[1,:])...,summary(Δ[2,:])...)
    end
end

function steep_bed()
    record("trackA_bar","order,modes,level,runs,x_m,skewness,se_s,kurtosis,se_k," *
           "delta_s,se_delta_s,delta_k,se_delta_k") do row
        bar(row,3,41)
        bar(row,3,49)
        bar(row,4,41)
    end
end

# Enclose the dimensionless gravity coefficients with rational endpoints.
# Use the positive series for exp(2z), with a geometric bound on its tail.
module Angles
const Q = Rational{BigInt}
struct Box
    l::Q
    u::Q
    function Box(l,u=l)
        @assert l <= u
        new(l,u)
    end
end
Base.:+(x::Box,y::Box) = Box(x.l+y.l,x.u+y.u)
Base.:-(x::Box,y::Box) = Box(x.l-y.u,x.u-y.l)
function Base.:*(x::Box,y::Box)
    z = (x.l*y.l,x.l*y.u,x.u*y.l,x.u*y.u)
    Box(minimum(z),maximum(z))
end
function Base.:/(x::Box,y::Box)
    @assert y.l > 0
    x * Box(inv(y.u),inv(y.l))
end
Base.:+(x::Integer,y::Box) = Box(x)+y
Base.:-(x::Integer,y::Box) = Box(x)-y
Base.:*(x::Integer,y::Box) = Box(x)*y
Base.:/(x::Box,y::Integer) = x/Box(y)
Base.:/(x::Integer,y::Box) = Box(x)/y
Base.:^(x::Box,n::Int) = prod(ntuple(_ -> x,n))

function hyperbolic(z)
    v = 2Q(z)
    t = a = one(Q)
    for j in 1:24
        t *= v/j
        a += t
    end
    b = a + t*v/25/(1-v/26)
    unit = big(10)^14
    return floor(BigInt,unit*(a-1)/(a+1))//unit,
           ceil(BigInt,unit*(b-1)/(b+1))//unit
end

function bounds(left,right)
    z = Box(left,right)
    s = Box(first(hyperbolic(left)),last(hyperbolic(right)))
    r = 1-s^2
    a = (s+z*r)/2
    e = 1+a*r/(2s)
    h = (9-12s^2+13s^4-2s^6)/(8s^3)
    f = a^2/s
    t = ((s-z*r)^2/4+z^2*s^2*r)/(s*a)
    da = r*(1-z*s)
    dh = r*(13-27/s^4+12/s^2-6s^2)/8
    df = 2a*da/s-a^2*r/s^2
    de = (da*r/s-2a*r-a*r^2/s^2)/2
    return h*(z-f)-e^2,dh*(z-f)+h*(1-df)-2e*de,h*(z*(1+t)-f)-e^2
end

function verify(n=4096)
    x(j) = 1//2 + 9j//(10n)
    lower = mapreduce((a,b) -> min.(a,b),1:n) do j
        _,v,w = bounds(x(j-1),x(j))
        (v.l,w.l)
    end
    @assert lower[1] > 1//2 && lower[2] > 1//100
    @assert first(bounds(1362782//1000000,1362782//1000000)).u < 0
    @assert first(bounds(1362783//1000000,1362783//1000000)).l > 0
    println("Lower bounds for the derivative and angular separation ",Float64.(lower))
end
end
if abspath(PROGRAM_FILE) == @__FILE__
    Angles.verify()
    directions()
    passage()
    slow_bed()
    steep_bed()
end
