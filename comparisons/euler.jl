# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

# The full equations of irrotational water waves in one horizontal dimension, without an expansion in the height of the waves.
# A conformal map z = x + iy takes the strip −h < v < 0 of w = u + iv to the water above the flat bottom y = −d (Dyachenko, Kuznetsov,
# Spector and Zakharov 1996). With K = ∂ᵤ-potential on the surface, that is the symbol |k| tanh(|k|h), and J = |z_u|² the surface obeys
#     z_t = z_u (R + iχ),   χ = (Kψ)/J,   R̂(k) = −i coth(kh) χ̂(k),   ψ_t = −gy + ψ_u R − (ψ_u² − (Kψ)²)/(2J).
# The rate is filtered by exp(−36r¹²) with r = k/kmax. The state is damped at the rate √(g kmax) r¹⁶/2. Check the energy and
# repeat on a finer grid to measure the effect on the resolved waves.
module FullEquations

using FFTW, LinearAlgebra, WaveTimeSteppers

struct Water{P,Q}
    L::Float64
    d::Float64
    g::Float64
    n::Int
    k::Vector{Float64}                              # 0, 1, …, n/2 times 2π/L
    filter::Vector{Float64}
    damping::Vector{Float64}                        # rad/s
    forward::P
    inverse::Q
end
function Water(; length, depth=Inf, gravity=9.80665, points)
    k = 2π/length .* (0:points÷2)
    forward = plan_rfft(zeros(points); flags=FFTW.MEASURE)
    return Water(float(length), float(depth), float(gravity), points, collect(k), (@. exp(-36(k/k[end])^12)),
                 (@. sqrt(gravity*k[end])/2*(k/k[end])^16), forward, inv(forward))
end
coth_(w, h) = [iszero(k) ? 0.0 : isinf(h) ? 1.0 : coth(k*h) for k in w.k]
tanh_(w, h) = [isinf(h) ? 1.0 : tanh(k*h) for k in w.k]
back(w, f) = w.inverse * f

function rate!(du, s, w::Water)
    n, k = w.n, w.k
    y, ψ = s[1:n], s[n+1:2n]
    ŷ, p = w.forward * y, w.forward * ψ
    h = w.d + real(ŷ[1])/n
    c, τ = coth_(w, h), tanh_(w, h)
    x_u, y_u = back(w, k .* c .* ŷ), back(w, im .* k .* ŷ)
    v, ψ_u = back(w, k .* τ .* p), back(w, im .* k .* p)
    x_u .+= 1
    J = x_u.^2 .+ y_u.^2
    χ = v ./ J
    R = back(w, -im .* c .* (w.forward * χ))
    R .+= sum(y_u .* χ .- (x_u .- 1) .* R)/n        # x − u keeps a zero mean
    clean(rate, state) = back(w, w.filter .* (w.forward * rate) .- w.damping .* state)
    du[1:n] = clean(y_u .* R .+ x_u .* χ, ŷ)
    du[n+1:2n] = clean(-w.g .* y .+ ψ_u .* R .- (ψ_u.^2 .- v.^2) ./ 2J, p)
    return nothing
end

function evolve(w::Water, s, t; rtol=1e-10, kwargs...)
    u = copy(s)
    return u, evolve!(u, SemilinearProblem((du, u, τ) -> rate!(du, u, w), NoLinear()), t; method=LawsonVerner(8), rtol, kwargs...)
end

function energy(w::Water, s)
    n = w.n
    y, ψ = s[1:n], s[n+1:2n]
    ŷ = w.forward * y
    h = w.d + real(ŷ[1])/n
    x_u = 1 .+ back(w, w.k .* coth_(w, h) .* ŷ)
    return sum(ψ .* back(w, w.k .* tanh_(w, h) .* (w.forward * ψ)) .+ w.g .* y.^2 .* x_u)/2n
end

# Fourier series Σ c_j exp(i j 2π x/L) of a real field at any points, from its coefficients c_0, c_1, …
function series(c, θ)
    z, power, f = cis.(θ), fill(1.0 + 0im, length(θ)), fill(real(c[1]), length(θ))
    for j in 2:length(c)
        power .*= z
        f .+= 2 .* real.(c[j] .* power)
    end
    return f
end
coefficients(f, M) = (rfft(f) ./ length(f))[1:M+1]

# From the elevation and the potential on equal steps of x to equal steps of u, and back
function state(w::Water, η, ψ)
    M = (length(η) - 1)÷2
    a, b = coefficients(η, M), coefficients(ψ, M)
    u = w.L/w.n .* (0:w.n-1)
    x = collect(u)
    for i in 1:500
        y = series(a, 2π/w.L .* x)
        ŷ = w.forward * y
        next = u .+ back(w, -im .* coth_(w, w.d + real(ŷ[1])/w.n) .* ŷ)
        gap = maximum(abs, next .- x)
        x = next
        gap < 1e-14w.L && return [series(a, 2π/w.L .* x); series(b, 2π/w.L .* x)]
    end
    error("the conformal map of this surface was not found")
end
function surface(w::Water, s, x)
    M = w.n÷2 - 1
    ŷ, p = coefficients(s[1:w.n], M), coefficients(s[w.n+1:2w.n], M)
    h = w.d + real(ŷ[1])
    X = -im .* coth_(w, h)[1:M+1] .* ŷ
    u = collect(float.(x))
    unit = 2π/w.L
    for i in 1:50
        step = (u .+ series(X, unit .* u) .- x) ./ (1 .+ series(im .* w.k[1:M+1] .* X, unit .* u))
        u .-= step
        maximum(abs, step) < 1e-14w.L && return series(ŷ, unit .* u), series(p, unit .* u)
    end
    error("the position on the surface was not found")
end

end
