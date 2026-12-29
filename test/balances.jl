# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

let p = MajdaMcLaughlinTabak(points=31), a = randn(Xoshiro(42),ComplexF64,31)/15
    mirror(b) = [b[1]; reverse(b[2:end])]
    start = copy(a)
    q = conserved_quantities(p,a)
    b = mirror(a)
    evolve!(a,p,1;rtol=1e-11)
    evolve!(b,p,1;rtol=1e-11)
    drift = maximum(abs.(values(conserved_quantities(p,a)) .- values(q)))
    reflection = norm(b-mirror(a))
    reverse_flow!(a,p)
    evolve!(a,p,1;rtol=1e-11)
    reversal = norm(reverse_flow!(a,p)-start)
    println((;drift,reflection,reversal))
    @test maximum((drift,reflection,reversal)) < 1e-10
    @test budget(p,start).energy == budget(p,start).action == 0
end

for β in (0,1), λ in (-1,1)
    rates = (; damping=k->0.01k^2, growth=k->k in (1,2) ? 0.1 : 0.0)
    p = MajdaMcLaughlinTabak(;points=11,β,λ,rates...)
    a = randn(Xoshiro(12),ComplexF64,11)/4
    r = budget(p,a)
    function after(t)
        b = copy(a)
        evolve!(b,p,t;step=abs(t),method=LawsonDP54())
        return conserved_quantities(p,b)
    end
    h = 1e-5
    l,u = after(-h),after(h)
    errors = [abs((u[key]-l[key])/(2h)-r[key]) for key in (:action,:energy)]
    println("Budget errors ",errors)
    @test maximum(errors) < 5e-10
    @test !BaseW.capabilities(p).time_reversible
    @test !BaseW.capabilities(p).conserves_energy
    # The conditional Itô term is one quarter of the two real second
    # derivatives per mode. Richardson extrapolation removes the quartic.
    σ = collect(0.1:0.01:0.2)
    noisy = MajdaMcLaughlinTabak(;points=11,β,λ,rates...,noise=σ)
    s = budget(noisy,a)
    @test s.action ≈ r.action + sum(abs2,σ)
    function trace_term(h)
        U(b) = BaseW.energy(noisy,b)
        sum(eachindex(a)) do j
            b = zero(a)
            b[j] = h*σ[j]
            (U(a+b)+U(a-b)+U(a+im*b)+U(a-im*b)-4U(a))/(4h^2)
        end
    end
    ito = (4trace_term(0.05)-trace_term(0.1))/3
    @test s.energy ≈ r.energy + ito atol=5e-11
end

# A small net rate survives between a growth and a damping that cancel, and a single forced mode is the one that moves.
let p = CubicSchroedinger(points=3,length=2f0π,λ=0,growth=[0,1,1],damping=[0,1,0])
    r = budget(p,ComplexF32[0,1,1f-4])
    @test r.action ≈ 2f-8 && r.energy ≈ 1f-8
end
# The transfer of action is the change of |a|² under the cubic term alone, and the bands exchange what they lose.
for β in (-1,0,1), λ in (-1,1)
    p = MajdaMcLaughlinTabak(;points=21,β,λ,c=0)
    a = randn(Xoshiro(7),ComplexF64,21)/5
    r = transfer(p,a)
    h = 1e-3
    after(t) = (b = copy(a); evolve!(b,p,t;step=abs(t),method=LawsonDP54()); abs2.(b))
    slope(h) = (after(h) .- after(-h)) ./ 2h
    @test r ≈ (4slope(h/2) .- slope(h))/3 rtol=1e-9
    @test abs(sum(r)) < 1e-14 && abs(sum(p.k .* r)) < 1e-13
end
let p = CubicSchroedinger(points=5,λ=0,noise=k->k==1), a = zeros(ComplexF64,5)
    evolve!(a,p,0.125;step=0.125,rng=Xoshiro(3))
    @test !iszero(a[2]) && count(!iszero,a) == 1
end

# Seas with a given mean action: exact moduli without `gaussian`, exponentially distributed squares with it.
let p = MajdaMcLaughlinTabak(points=32767), n(k) = 1/(1+abs(k)), a = random_sea(p,n;rng=Xoshiro(5)), b = random_sea(p,n;rng=Xoshiro(5),gaussian=false)
    @test abs2.(b) ≈ n.(p.k)
    ratio = abs2.(a) ./ n.(p.k)
    @test abs(sum(ratio)/length(ratio)-1) < 5/sqrt(length(ratio)) && abs(sum(abs2,ratio)/length(ratio)-2) < 5sqrt(20)/sqrt(length(ratio))
    @test abs(sum(a ./ sqrt.(n.(p.k)))) < 5sqrt(length(a)) && abs(sum(b ./ sqrt.(n.(p.k)))) < 5sqrt(length(a))
    @test eltype(random_sea(MajdaMcLaughlinTabak(points=5,length=1f0),1)) == ComplexF32
    @test_throws "negative for some mode" random_sea(p,k->k)
    q = MajdaMcLaughlinTabak(points=5,length=1f0)
    @test_throws "negative for some mode" random_sea(q,-1e-60)
    @test random_sea(q,1;rng=Xoshiro(2)) == ComplexF32.(random_sea(MajdaMcLaughlinTabak(points=5),1;rng=Xoshiro(2)))
end

let n = 32767, h = 0.1, σ = 0.2
    p = MajdaMcLaughlinTabak(points=n,λ=0,noise=σ)
    a = zeros(ComplexF64,n)
    run = evolve!(a,p,h;step=h,rng=Xoshiro(917))
    @test run.stepper.method == LawsonDP54()
    ratio = sum(abs2,a)/(n*h*σ^2)
    println("Noise variance / predicted ",ratio)
    # For circular normals the squared magnitudes are exponential.
    @test abs(ratio-1) < 6/sqrt(n)
    @test abs(sum(z->z^2,a)) < 6sqrt(2n)*h*σ^2
    @test abs(dot(a[1:end-1],a[2:end])) < 6sqrt(n)*h*σ^2
end

# A restart must neither reuse a kick nor skip one. The two unforced modes
# start at zero and remain there because λ is zero.
let p = CubicSchroedinger(points=5,λ=0,noise=[0,1,2,3,0]), a = zeros(ComplexF64,5)
    b = copy(a)
    whole = evolve!(a,p,1;step=0.125,rng=Xoshiro(712),saveat=0.75)
    split = evolve!(b,p,1;step=0.125,rng=Xoshiro(712),saveat=0.75,stop_after=3)
    resumed = evolve!(b,p,split.restart)
    @test whole.samples == resumed.samples
    @test a == b && a[1] == a[end] == 0
end

# Linear motion has no cubic product, even for an amplitude whose cube overflows.
let p = CubicSchroedinger(points=5, length=1f0, λ=0), a = ComplexF32[2f0^44,0,0,0,0]
    @test conserved_quantities(p,a).energy == 0
    @test budget(p,a).energy == 0
    @test iszero(transfer(p,a))
    b = copy(a)
    @test evolve!(b,p,1; step=0.25).accepted == 4
    @test b == a
end

# The multiplier is 2^40. Its fourth power overflows but the frequency shift is only 2^80.
for λ in (-1,1)
    p = MajdaMcLaughlinTabak(; points=3, length=2f0*Float32(π)/2f0^20, β=-8, λ)
    @test frequency(p,p.k[2],2f0^-40) == λ*2f0^80
end

# The multiplier 2^80 overflows when squared. Apply it to the small amplitudes first.
for λ in (-1,1), σ in (0f0,2f0^-80)
    p = MajdaMcLaughlinTabak(; points=3, length=2f0*Float32(π)/2f0^20, β=-16, c=0, λ, noise=[0,σ,0])
    a = ComplexF32[0,2f0^-80,0]
    @test budget(p,a).noise.energy == (iszero(σ) ? 0 : 2λ)
    @test budget(p,zero(a)).energy == 0
end

# A weak field can keep the drift finite even when the variance of the filtered noise overflows.
let p = MajdaMcLaughlinTabak(points=3, length=2f0*Float32(π)/2f0^20, β=-16, c=0, noise=[0,1,0])
    @test budget(p,zeros(ComplexF32,3)).energy == 0
    @test budget(p,ComplexF32[0,2f0^-100,0]).noise.energy == 2f0^121
end

# The noise variance rounds to zero on its own, but its quadratic energy input is representable.
let p = CubicSchroedinger(points=3, length=2f0*Float32(π)/2f0^20, dispersion=1, noise=[0,2f0^-80,0])
    @test budget(p,zeros(ComplexF32,3)).noise.energy == 2f0^-120
end
