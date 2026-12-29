# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

# How well does a surface with its bound waves move as the water does? The equation gives the amplitudes a short time before and after, and
# so the rates of the elevation and the potential. The full equations of water give the rates of the same surface without any expansion.
# The table holds the largest relative difference of the two, as root mean squares, for the free waves alone and with bound waves.
include(joinpath(@__DIR__, "..", "comparisons", "euler.jl"))
using .FullEquations, WaveEnvelopes, FFTW, LinearAlgebra, Random

const L, waves, last_wave = 1000.0, 20, 60
const κ = 2π*waves/L

# The rates of η(x) and Ψ(x) at fixed x from those of the conformal variables; the means are left out
function true_rates(w, η, ψ)
    s = FullEquations.state(w, η, ψ)
    n = w.n
    y, p = s[1:n], s[n+1:2n]
    ŷ, q = rfft(y), rfft(p)
    h = w.d + real(ŷ[1])/n
    c, τ = FullEquations.coth_(w, h), FullEquations.tanh_(w, h)
    back(f) = irfft(f, n)
    x_u, y_u = 1 .+ back(w.k .* c .* ŷ), back(im .* w.k .* ŷ)
    η_t = back(w.k .* τ .* q) ./ x_u
    slope, along = y_u ./ x_u, back(im .* w.k .* q) ./ x_u
    ψ_t = -w.g .* y .- along.^2 ./ 2 .+ (η_t .+ slope .* along).^2 ./ (2 .* (1 .+ slope.^2))
    # Fourier coefficients in x, with the measure dx = x_u du
    x = w.L/n .* (0:n-1) .+ back(-im .* c .* ŷ)
    m = 1:3last_wave
    coefficient(f) = [sum(f .* x_u .* cis.(-2π*j/w.L .* x))/n for j in m]
    return coefficient(η_t), coefficient(ψ_t)
end

# Surfaces with the bound waves up to the order 1, 2 or 3 from the series of Lagrange, on deep water
function cut(p, a, order)
    W = WaveEnvelopes
    N, k = p.points, 2π/L .* [j <= p.points÷2 ? j : j - p.points for j in 0:p.points-1]
    place(v) = (f = zeros(ComplexF64, N); f[p.modes .+ 1] .= v; 2real.(bfft(f)))
    F = place(-im .* W.elevation_part.(Ref(p), p.k) .* a)
    G = place(-W.potential_part.(Ref(p), p.k) .* a)
    ∂(f) = real.(ifft(im .* k .* fft(f)))
    back(f) = real.(ifft(im .* sign.(k) .* fft(f)))
    G_x = ∂(G)
    e, u = copy(F), copy(G)
    order >= 2 && (e .+= ∂(F.^2) ./ 2; u .+= F .* G_x)
    order >= 3 && (e .+= ∂(∂(F.^3)) ./ 6; u .+= ∂(F.^2 .* G_x) ./ 2)
    return back(e), back(u)
end
whole(p, a) = (surface_elevation(p, a), surface_potential(p, a))
function free_waves(p, a)
    W = WaveEnvelopes
    place(v) = (f = zeros(ComplexF64, p.points); f[p.modes .+ 1] .= v; 2real.(bfft(f)))
    return place(W.elevation_part.(Ref(p), p.k) .* a), place(-im .* W.potential_part.(Ref(p), p.k) .* a)
end

function difference(p, a, map)
    h = 1e-3*2π/sqrt(9.80665κ)
    moved(t) = (b = copy(a); evolve!(b, p, t; rtol=1e-13); map(p, b))
    before, after = moved(-h), moved(h)
    twice, other = moved(-2h), moved(2h)
    η, ψ = map(p, a)
    M = 3last_wave
    c(f) = (rfft(f) ./ length(f))[2:M+1]
    rate(i) = c((8 .* (after[i] .- before[i]) .- (other[i] .- twice[i])) ./ 12h)
    w = FullEquations.Water(length=L, depth=p.depth, points=2048)
    truth = true_rates(w, η, ψ)
    return maximum(i -> norm(rate(i) - truth[i])/norm(truth[i]), 1:2)
end

spectrum(k) = exp(-1.25*(κ/k)^2)*k^-3
function sea(p, slope)
    a = random_sea(p, spectrum; rng=Xoshiro(1), gaussian=false)
    return a .* (slope/sqrt(sum(abs2, p.k .* WaveEnvelopes.metres.(Ref(p), p.k) .* a)/2))
end

if abspath(PROGRAM_FILE) == @__FILE__
    open(joinpath(@__DIR__, "data", "surface.csv"), "w") do io
        println(io, "# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)")
        println(io, "slope,deep free waves,deep second order,deep third order,deep all orders,2 free waves,2 bound waves,1 free waves,1 bound waves")
        for slope in (0.02, 0.04, 0.08)
            row = map((Inf, 2/κ, 1/κ)) do depth
                p = Zakharov(; length=L, modes=8:last_wave, depth, points=1201, regime_check=:off)
                a = sea(p, slope)
                maps = isinf(depth) ? [(q, b) -> cut(q, b, n) for n in 1:3] : [free_waves]
                [difference(p, a, map) for map in (maps..., whole)]
            end
            println(io, join((slope, Iterators.flatten(row)...), ','))
            flush(io)
        end
    end
end
