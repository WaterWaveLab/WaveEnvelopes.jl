# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

# Keep the same origin as the exact data, including for a centred pulse.
function wave_error(name,n,t,steps)
    w = WB.wave(name,n)
    p = name == :plane_wave ? MajdaMcLaughlinTabak(points=n) : CubicSchroedinger(points=n,length=w.parameters.L)
    a = copy(w.initial)
    evolve!(a,p,t; step=t/steps)
    return WB.relative_error(a,WB.exact_solution(w,t))
end

for (name,n,t,steps) in ((:plane_wave,15,2.0,[8,16,32,64]),
                        (:soliton,511,1.0,[16,32,64,128]),(:breather,95,0.5,[16,32,64,128]))
    errors = [wave_error(name,n,t,m) for m in steps]
    println(name," time ",errors," orders ",log2.(errors[1:end-1]./errors[2:end]))
    @test passed(check_order(steps,errors,5))
end
for (name,points,t,rate) in ((:soliton,[63,95,127,159],0.5,0.04),(:breather,[11,17,23,29],0.25,0.25))
    errors = [wave_error(name,n,t,512) for n in points]
    println(name," space ",errors)
    @test passed(check_resolution(points,errors;rate))
end
for β in (0,1), k in (0,-3,7)
    p = MajdaMcLaughlinTabak(; points=15,β)
    a = coefficients(p,x->0.75cis(k*x))
    evolve!(a,p,2;rtol=1e-11,atol=1e-13)
    ω = sqrt(abs(k)) + (β == 0 ? 0.75^2 : k == 0 ? 0 : 0.75^2/abs(k))
    @test frequency(p,k,0.75) ≈ ω
    @test envelope(p,a) ≈ 0.75cis.(k .* surface_nodes(p) .- 2ω) rtol=1e-10
end
