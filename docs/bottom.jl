# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

# What does a near bottom change? The first table holds the strength with which two waves κ feed the waves κ(1 − q) and κ(1 + q), over κ³,
# for several depths. Its first row belongs to equal waves, q = 0, and the second one to the limit of near neighbours. The second table
# compares the surface of one wave with the full equations of water, as in surface.jl. The third one holds the shape of such a wave. The last
# one follows two waves to the right at the depth where they feed a wave to the left.
include(joinpath(@__DIR__, "surface.jl"))

const depths = (Inf, 5.0, 2.0, 1.363, 1.0)
share(x, ε) = (σ = isinf(x) ? 1.0 : tanh(x); ε*(3 - σ^2)/4σ^3)         # second harmonic over the first one

function write_table(name, header, rows)
    open(joinpath(@__DIR__, "data", name*".csv"), "w") do io
        println(io, "# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)")
        println(io, header)
        foreach(row -> println(io, join(row, ',')), rows)
    end
end

write_table("strength", "separation," * join(("depth $x" for x in depths), ','),
            [(q, (interaction(1.0, 1.0, 1.0 - q; depth=x, gravity=1.0) for x in depths)...) for q in [0; 1e-6; 0.01:0.01:0.8]])

train(x; points=1201) = Zakharov(; length=L, modes=8:last_wave, depth=x/κ, points, regime_check=:off)
write_table("stokes", "depth,steepness,second harmonic,free wave,with bound waves", map(Iterators.product((0.025, 0.05, 0.1), (1.5, 1.0, 0.75))) do (ε, x)
    p = train(x)
    a = coefficients(p, y -> ε/κ*cis(κ*y))
    (x, ε, share(x, ε), difference(p, a, free_waves), difference(p, a, whole))
end)

let p = train(1.0; points=2000), a = coefficients(p, y -> 0.15/κ*cis(κ*y))
    free, bound = first(free_waves(p, a)), surface_elevation(p, a)
    write_table("shape", "position in wavelengths,free wave,surface", [(i/100, κ*free[i+1], κ*bound[i+1]) for i in 0:200])
end

let g = 1.0, points = 135, M = 67
    ω(k, d) = sqrt(g*k*tanh(k*d))
    low, high = 0.05, 1.0
    for _ in 1:80                                                       # ω₉ + ω₁ = 2ω₄
        middle = (low + high)/2
        ω(9, middle) + ω(1, middle) > 2ω(4, middle) ? (low = middle) : (high = middle)
    end
    d = (low + high)/2
    p = Zakharov(; length=2π, modes=1:9, depth=d, gravity=g, points)
    b = zeros(ComplexF64, 9)
    b[4], b[9] = 0.005sqrt(g/2ω(4, d)), 0.002sqrt(g/2ω(9, d))
    water = FullEquations.Water(; length=2π, depth=d, gravity=g, points=256)
    s = FullEquations.state(water, surface_elevation(p, b), surface_potential(p, b))
    rate, period = abs(interaction(9.0, -1.0, 4.0; depth=d, gravity=g)*b[9]*b[4]^2), 2π/ω(4, d)
    k = float.(1:M)
    write_table("back", "periods of the wave 4,wave to the left,formula", map(1:8) do i
        s = first(FullEquations.evolve(water, s, 10period; rtol=1e-11))
        η, ψ = (fft(f)[2:M+1] ./ points for f in FullEquations.surface(water, s, surface_nodes(p)))
        x, y = η ./ 2WaveEnvelopes.elevation_part.(Ref(p), k), im .* ψ ./ 2WaveEnvelopes.potential_part.(Ref(p), k)
        c = WaveEnvelopes.bind!([x .+ y; conj.(x .- y)], p, -1)
        (10i, abs(c[M+1]), 10i*period*rate)
    end)
end
