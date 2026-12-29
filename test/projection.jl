# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

include(joinpath(@__DIR__, "..", "docs", "projection.jl"))

@testset "Compact cubic on the positive part of the signed grid" begin
    J = 24
    grid = ProjectionExperiment.grid(J, true)
    p = DyachenkoZakharov(length=40π, modes=1:20+J, form=:compact, gravity=1)
    a = randn(Xoshiro(31), ComplexF64, length(p.modes))
    indices = mod.(p.modes .- 20, grid.n) .+ 1
    input = zeros(ComplexF64, grid.n)
    input[indices] .= a
    result = ProjectionExperiment.cubic(input, grid)
    @test all(iszero, result[.!grid.keep])
    expected = zero(a)
    for j in p.modes, l in p.modes, m in p.modes
        n = j + l - m
        n in p.modes || continue
        expected[j] += interaction(p, p.k[j], p.k[l], p.k[m]) * conj(a[l]) * a[m] * a[n]
    end
    @test result[indices] ≈ expected
    signed = ProjectionExperiment.cubic(input, ProjectionExperiment.grid(J, false))
    @test signed[indices] ≈ expected
    @test norm(signed[grid.k .<= 0]) > 0
    # Also put nonpositive waves into the products. Evaluate every ordered
    # triple by its derivative multipliers, without transforms or padding.
    g = ProjectionExperiment.grid(J, false)
    input[g.keep] .= randn(Xoshiro(32), ComplexF64, 2J+1)
    direct = zero(input)
    index(j) = mod(j, g.n) + 1
    for l in -J:J, m in -J:J, n in -J:J
        j = m + n - l
        abs(j) <= J || continue
        i, u, v, w = index.((j, l, m, n))
        k, x, y, z = g.k[i], g.k[u], g.k[v], g.k[w]
        weight = (y*z^2 + k*x*z - abs(z-x)*(x*z + k*y))/2
        direct[i] += weight * conj(input[u]) * input[v] * input[w]
    end
    @test ProjectionExperiment.cubic(input, g) ≈ direct
    for project in (true, false)
        r = ProjectionExperiment.stationary(128, 0.4, project)
        @test r.residual < 1e-9
        @test iszero(r.excluded) == project
        @test r.peak ≈ (project ? 0.828892 : 0.827703) atol=1e-6
    end
end
