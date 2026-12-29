# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

# A strength without a product form needs the sum over all quartets. The four waves of a quartet share the sum of two wavenumbers,
# k + k₁ = k₂ + k₃, so that each sum has its own real symmetric matrix between the products b_k b_k₁ and b_k₂ b_k₃.
struct Sums{T,P<:Train{T}}
    train::P
    products::Vector{Complex{T}}
    answers::Vector{Complex{T}}
    transfer::Vector{Complex{T}}
end
function Sums(p::Train{T}) where T
    K = length(p.k)
    return Sums(p, zeros(Complex{T}, K÷2+1), zeros(Complex{T}, K÷2+1), zeros(Complex{T}, K))
end
Base.deepcopy_internal(c::Sums, dict::IdDict) = Sums(Base.deepcopy_internal(c.train, dict))

# The pairs of the retained waves i ⩾ j with i + j = s, counted from the pair of nearest waves
pairs_of(s, K) = cld(s, 2):min(K, s-1)

function sums(k::Vector{T}, d, g) where T
    K, W = length(k), promote_type(T, Float64)
    q, depth, gravity = W.(k), W(d), W(g)
    return map(2:2K) do s
        waves = pairs_of(s, K)
        M = Matrix{T}(undef, length(waves), length(waves))
        for (l, j) in enumerate(waves), i in j:last(waves)
            n = i - j + l
            M[n,l] = M[l,n] = four_waves(q[i], q[s-i], q[j], q[s-j], depth, gravity)
        end
        M
    end
end

function cubic!(du, a, c::Sums)
    K, z, y, tables = length(a), c.products, c.answers, c.train.strength.sums
    fill!(du, 0)
    @inbounds for s in 2:2K
        M, waves = tables[s-1], pairs_of(s, K)
        n, low = length(waves), first(waves) - 1
        for l in 1:n
            i = low + l
            z[l] = 2i == s ? a[i]*a[i] : 2a[i]*a[s-i]
            y[l] = 0
        end
        for l in 1:n
            x = z[l]
            @simd for i in 1:n
                y[i] += M[i,l]*x
            end
        end
        for l in 1:n
            i = low + l
            du[i] += conj(a[s-i])*y[l]
            2i == s || (du[s-i] += conj(a[i])*y[l])
        end
    end
    return du
end
cubic!(du, a, c::Quartets) = cubic!(du, a, c, c.train.strength, c.tables)

const Interaction = Union{Quartets,Sums}
function (c::Interaction)(du::Vector, a::Vector, t)
    cubic!(du, a, c)
    @. du *= -im
    return nothing
end

# Arrays without host indexing use two bulk transfers per nonlinear evaluation.
function (c::Interaction)(du, a, t)
    b, N = Vector(a), c.transfer
    c(N, b, t)
    copyto!(du, N)
    return nothing
end
