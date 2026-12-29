# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

using GenericFFT, DoubleFloats

@testset "Flat bed, local dispersion and flux" begin
    for T in (Float32,Float64,Double64,BigFloat)
        d = T(3)
        for order in (3,4)
            args = (period=16T(π),waves=8,modes=5,gravity=1,order=order)
            ref = SpatialDysthe(;args...,depth=d)
            flat = ShoalingDysthe(;args...,depth=d)
            constant = ShoalingDysthe(;args...,depth=x -> d)
            @test flat == deepcopy(flat) && hash(flat) == hash(deepcopy(flat))
            @test occursin("ShoalingDysthe",sprint(show,flat))
            @test surface_nodes(flat) == surface_nodes(ref)
            @test all(k -> getfield(BaseW.domain(flat),k) == getfield(BaseW.domain(ref),k),
                      (:lengths,:sizes,:depth,:gravity,:density))
            @test bathymetry(flat,11) == d
            @test local_wavenumber(constant,8) ≈ solve_wavenumber(one(T),d,one(T))
            @test shoaling_factor(flat,2,10) == 1
            @test BaseW.capabilities(flat).arbitrary_precision
            @test BaseW.surface_representation(flat) isa BaseW.EnvelopeSurface
            a = coefficients(flat,t -> (1+cis(-t/8)/5)/T(64))
            @test a == coefficients(ref,t -> (1+cis(-t/8)/5)/T(64))
            @test random_sea(flat,0.01;rng=Xoshiro(17)) == random_sea(ref,0.01;rng=Xoshiro(17))
            @test steepness(flat,a) ≈ steepness(ref,a)
            h = T(1)/256
            b, c = copy(a),copy(a)
            evolve!(a,ref,2h;step=h)
            evolve!(b,flat,2h;step=h)
            evolve!(c,constant,(zero(T),2h);step=h,method=LawsonVerner(8))
            @test b == a
            @test c == a
            @test envelope(flat,b;x=2h) ≈ envelope(ref,a)
            @test surface_elevation(constant,c;x=2h) ≈ surface_elevation(ref,a)
            @test conserved_quantities(flat,b;x=2h).action_flux ≈ sum(abs2,a)
        end

        # Only the phase of a monochromatic flux amplitude evolves.
        p = ShoalingDysthe(period=16T(π),waves=8,modes=5,gravity=1,depth=x -> 3-tanh(x/20))
        @test !BaseW.capabilities(p).conserves_energy
        @test !BaseW.capabilities(p).time_reversible
        @test bathymetry(p,2) isa T
        @test local_wavenumber(p,2) > local_wavenumber(p,1)
        function speed(x)
            k = local_wavenumber(p,x)
            d = bathymetry(p,x)
            return (tanh(k*d)+k*d*sech(k*d)^2)/2
        end
        ratio = sqrt(speed(T(1))/speed(T(2)))
        @test abs(shoaling_factor(p,1,2)-ratio) < 32eps(T)
        A = T(1)/128
        a = coefficients(p,A;x=1)
        b = copy(a)
        flux = conserved_quantities(p,a;x=1).action_flux
        @test flux ≈ speed(T(1))*A^2
        @test norm(envelope(p,a;x=1) .- A) < 512eps(T)
        @test_throws ArgumentError reverse_flow!(a,p)
        r = evolve!(a,p,(1,2);step=T(1)/4)
        evolve!(b,p,1;start_time=1,step=T(1)/4)
        @test r.time == 2
        @test a == b
        @test abs(conserved_quantities(p,a;x=2).action_flux/flux-1) < 64eps(T)
        @test maximum(abs,abs.(envelope(p,a;x=2)) ./ A .- ratio) < 512eps(T)
        @test eltype(surface_elevation(p,a;x=2)) == T
        @test steepness(p,a;x=2) ≈ local_wavenumber(p,2)*A*ratio
    end
end

@testset "Shoal evolution and regime checks" begin
    args = (period=16π,waves=8,modes=5,gravity=1)
    p = ShoalingDysthe(;args...,depth=x -> 3-tanh(x/20))
    a = random_sea(p,1e-4;rng=Xoshiro(1),gaussian=false)
    b = copy(a)
    flux = sum(abs2,a)
    run = evolve!(a,p,(0,12);rtol=1e-10,saveat=[2,4,8])
    @test all(x -> abs(sum(abs2,x)/flux-1) < 1e-13,run.samples)
    @test abs(sum(abs2,a)/flux-1) < 1e-13
    # Independently integrate the unrelaxed non-autonomous equations.
    evolve!(b,p,12;step=0.05,method=LawsonVerner(8))
    @test norm(a-b) < 1e-8norm(b)
    @test BaseW.capabilities(p).variable_bed
    @test TimeStepper(p,a).method == Relaxation(LawsonVerner(8))
    resumed, full = copy(a), copy(a)
    pause = evolve!(resumed,p,(12,13);step=0.125,stop_after=3).restart
    @test evolve!(resumed,p,pause).time == 13
    evolve!(full,p,(12,13);step=0.125)
    @test full == resumed
    @test norm(surface_elevation(p,a;x=12) - surface_elevation(p,a;x=0)) > 1e-5
    @test_throws ArgumentError surface_elevation(p,a;level=:unknown)
    @test_throws ArgumentError ShoalingDysthe(;args...,depth=-2)
    @test_throws ArgumentError ShoalingDysthe(;args...,depth=x -> NaN)
    @test_throws BaseW.RegimeValidityError ShoalingDysthe(;args...,depth=x -> 3-0.5tanh(x))
    @test_logs (:warn,r"slope") ShoalingDysthe(;args...,depth=x -> 3-0.5tanh(x),regime_check=:warn)
    steep = ShoalingDysthe(;args...,depth=x -> 3-0.5tanh(x-4))
    @test_throws BaseW.RegimeValidityError evolve!(copy(a),steep,5;step=0.1)
    shallow = ShoalingDysthe(;args...,depth=x -> max(0.1,1-0.01x))
    @test_throws BaseW.RegimeValidityError coefficients(shallow,0.01;x=88)
    @test_throws BaseW.RegimeValidityError evolve!(coefficients(p,0.4),p,1)
    damped = ShoalingDysthe(;args...,depth=x -> 3-tanh(x/20),damping=0.2)
    evolve!(b,damped,1;step=0.05)
    @test sum(abs2,b)/flux ≈ exp(-0.4) rtol=1e-10
end

# Central moments of individual records, averaged over independent
# phases. The steep tank and the broad random ensemble are comparisons
# beyond the default gentle-wave limits, with no claim of tank accuracy.
function shoal_moments(p,a,x,level)
    η = surface_elevation(p,a;x,level)
    η .-= sum(η)/length(η)
    η ./= sqrt(sum(abs2,η)/length(η))
    return [sum(v -> v^3,η),sum(v -> v^4,η)] ./ length(η)
end

# The tank dimensions, spectrum and wave height are those of Trulsen
# et al. (2019), Eq. (2.1), Fig. 2 and Table 1, run 3. Only the band
# around the peak is retained. The measured maximum lies inside the shoal.
function tank_ensemble(; runs=128, modes=41, step=0.05, level=:zeng, order=3,
                         paired=false, records=false)
    bed(x) = 0.53-0.42*clamp(min(x,4.8-x)/1.6,0,1)
    p = ShoalingDysthe(period=1.1*64,waves=64,modes=modes,depth=bed,order=order,regime_check=:off)
    function spectrum(ω)
        z = ω/(2π/1.1)
        width = z > 1 ? 0.09 : 0.07
        return exp(-1.25/z^4)*3.3^exp(-0.5*((z-1)/width)^2)/z^5
    end
    rng = Xoshiro(822)
    xs = [-0.4,0.0,1.6,1.9,2.2,2.6,3.2,4.8,5.6]
    samples = zeros(2,length(xs),runs)
    for r in 1:runs
        left = -10.78
        if paired
            # Hold phases on the common frequency band when comparing cutoffs.
            phases = rand(Xoshiro(rand(rng,UInt64)),127)[64-modes÷2:64+modes÷2]
            a = sqrt.(spectrum.(p.ω)) .* cis.(2π .* phases)
        else
            a = random_sea(p,spectrum;rng,gaussian=false,x=left)
        end
        a .*= sqrt(2)*0.025/4*p.reference.band.scale/norm(a)
        for (j,x) in enumerate(xs)
            h = (x-left)/ceil(Int,(x-left)/step)
            evolve!(a,p,(left,x);step=h,method=LawsonVerner(8))
            samples[:,j,r] .= shoal_moments(p,a,x,level)
            left = x
        end
    end
    return records ? samples : dropdims(sum(samples,dims=3),dims=3) ./ runs
end

# The mild ramp follows Zeng and Trulsen (2012), Figs. 2, 6 and 7.
# Use a period of 159 carrier cycles and keep the same phases when the
# truncation changes. The incident spectrum follows Eq. (18).
function mild_ensemble(; runs=8, modes=301, step=1.0)
    bed(x) = 10-9clamp(x/200,0,1)
    p = ShoalingDysthe(period=2π*159,waves=159,modes=modes,depth=bed,order=3,gravity=1,regime_check=:off)
    rng = Xoshiro(822)
    xs = [0.0,150.0,200.0,250.0,400.0,500.0,600.0]
    mean = zeros(2,length(xs))
    for _ in 1:runs
        seed = rand(rng,UInt64)
        phases = rand(Xoshiro(seed),317)[159-modes÷2:159+modes÷2]
        a = exp.(-0.25 .* ((p.ω .- 1) ./ 0.05).^2) .* cis.(2π .* phases)
        a .*= 0.1*p.reference.band.scale/norm(a)
        left = -300.0
        for (j,x) in enumerate(xs)
            evolve!(a,p,(left,x);step,method=LawsonVerner(8))
            mean[:,j] .+= shoal_moments(p,a,x,:zeng) ./ runs
            left = x
        end
    end
    return mean
end

@testset "Transient surface statistics" begin
    mild = mild_ensemble()
    @test mild[1,1] > mild[1,3] < mild[1,end]
    @test mild[2,1] > mild[2,3] > mild[2,end]
    tank = tank_ensemble()
    @test tank[1,2] < tank[1,5] > tank[1,8]
    @test tank[2,2] < tank[2,5] > tank[2,8]
    @test maximum(tank[1,:]) < 0.2
    @test maximum(tank[2,:]) < 3.5
    # The local quadratic pressure term changes the skewness on the bar.
    # Keep this failure of the steep-tank comparison visible.
    fourth = tank_ensemble(order=4,level=:bernoulli,paired=true)
    @test fourth[1,5] < fourth[1,2]
    @test fourth[2,2] < fourth[2,5] > fourth[2,8]
end
