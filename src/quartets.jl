# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

# The cubic term of a train is a sum over waves k₁, k₂, k₃ with k₂ + k₃ − k₁ = k. The products are formed on a grid. With K waves
# in a row the index of a product b̄bb runs over 3K − 2 values and aliases miss the K retained ones for 2K − 1 points or more.
# A shift of all indices multiplies the fields by a wave that drops out, so that the first wave may take the index zero.
struct Quartets{T,P<:Train{T},V,W,F,B}
    train::P
    tables::V
    fields::W
    transfer::Vector{Complex{T}}
    forward::F
    backward::B
end

function Quartets(p::Train{T}) where T
    transforms(T)
    K = length(p.k)
    n = nextpow(2, 2K-1)
    tables, count = quartet_tables(p.strength, p, n)
    fields = ntuple(_ -> zeros(Complex{T}, n), count)
    return Quartets(p, tables, fields, zeros(Complex{T}, K), plan_fft!(fields[1]), plan_bfft!(fields[1]))
end
Base.deepcopy_internal(c::Quartets, dict::IdDict) = Quartets(Base.deepcopy_internal(c.train, dict))

# Signed wavenumbers of the products of a field and a conjugate one, in the order of the transform
differences(p, n) = [2oftype(p.length, π)/p.length*(j <= n÷2 ? j : j-n) for j in 0:n-1]

# Weights a of the waves, wavenumbers q for the derivative, and the multipliers of ρ = |b|² and J = 2Im(b̄ b_x) in the two fields that
# multiply b and −i b_x. The strength (S + P + P′)(k̄) of a narrow band and the super compact one √(kk₁k₂k₃) min have this form.
function quartet_tables(s::Narrow{T}, p, n) where T
    m = differences(p, n)
    kept = length(p.k)
    response = [j < kept || n-j < kept ? long_waves(s, m[j+1]) : (zero(T), zero(T)) for j in 0:n-1]
    P, Q = first.(response), last.(response)./4
    return (weight=ones(T, kept), q=p.k .- s.κ, constant=s.scale*s.stokes[1], slope=s.scale*s.stokes[2], shift=s.shift,
            density=(2s.scale/n) .* (P .+ m .* Q), current=(2s.scale/n) .* Q, drift=(4s.scale/n) .* Q), 4
end
function quartet_tables(::SuperCompact, p, n)
    m = differences(p, n)
    none = zero(m)
    return (weight=sqrt.(p.k), q=p.k, constant=zero(p.length), slope=one(p.length), shift=zero(p.length),
            density=abs.(m) ./ -n, current=none, drift=none), 4
end
quartet_tables(::Compact, p, n) = (k=p.k, modulus=abs.(differences(p, n)) ./ n), 4
quartet_tables(::Natural, p, n) = (k=p.k, roots=sqrt.(sqrt.(p.k)), modulus=abs.(differences(p, n)) ./ n), 5

function load!(f, c, v, a)
    fill!(v, 0)
    @inbounds for j in eachindex(a)
        v[j] = f(j)*a[j]
    end
    return mul!(v, c.backward, v)
end
transform!(c, v) = mul!(v, c.forward, v)

function cubic!(du, a, c, ::Union{Narrow,SuperCompact}, s)
    b, d, u, w = c.fields
    load!(j -> s.weight[j], c, b, a)
    load!(j -> s.weight[j]*s.q[j], c, d, a)                                             # −i b_x
    @. u = complex(abs2(b), 2real(conj(b)*d))                                            # ρ + iJ
    transform!(c, u)
    flows = any(!iszero, s.drift)
    n = length(u)
    @inbounds for j in 1:n÷2+1                                                           # separate the two real fields
        i = j == 1 ? 1 : n+2-j
        x, y = u[j], conj(u[i])
        ρ, J = (x + y)/2, (x - y)/2im
        u[j], u[i] = s.density[j]*ρ + s.current[j]*J, s.density[i]*conj(ρ) + s.current[i]*conj(J)
        flows && ((w[j], w[i]) = (s.drift[j]*ρ, s.drift[i]*conj(ρ)))
    end
    mul!(u, c.backward, u)
    flows && mul!(w, c.backward, w)
    @inbounds for j in 1:n
        z = b[j]
        ρ = abs2(z)
        local_part = s.constant*(ρ - s.shift*z*conj(d[j]))
        u[j] = (local_part + u[j])*z + (s.slope*ρ + (flows ? w[j] : zero(z)))*d[j]
    end
    transform!(c, u)
    @inbounds for j in eachindex(a)
        du[j] = s.weight[j]*u[j]/n
    end
    return du
end

function cubic!(du, a, c, ::Compact, s)
    b, d, e, u = c.fields
    load!(j -> one(s.k[j]), c, b, a)
    load!(j -> s.k[j], c, d, a)
    load!(j -> s.k[j]^2, c, e, a)
    @. u = complex(abs2(b), abs2(d))
    transform!(c, u)
    u .*= s.modulus
    mul!(u, c.backward, u)
    n = length(u)
    @inbounds for j in 1:n
        x, y, z = b[j], d[j], e[j]
        e[j] = conj(x)*y*z - x*imag(u[j])
        d[j] = x*abs2(y) - y*real(u[j])
    end
    transform!(c, d)
    transform!(c, e)
    @inbounds for j in eachindex(a)
        du[j] = (e[j] + s.k[j]*d[j])/2n
    end
    return du
end

function cubic!(du, a, c, ::Natural, s)
    p, p′, q, q′, u = c.fields
    load!(j -> s.roots[j]^3, c, p, a)
    load!(j -> s.roots[j]^3*s.k[j], c, p′, a)
    load!(j -> s.roots[j], c, q, a)
    load!(j -> s.roots[j]*s.k[j], c, q′, a)
    @. u = conj(p)*q
    transform!(c, u)
    u .*= s.modulus
    mul!(u, c.backward, u)
    n = length(u)
    @inbounds for j in 1:n
        x, y, v = p[j], q[j], u[j]
        q[j] = y*(conj(x)*q′[j] - v)
        p[j] = x*(conj(y)*p′[j] - conj(v))
    end
    transform!(c, p)
    transform!(c, q)
    @inbounds for j in eachindex(a)
        du[j] = (s.roots[j]^3*q[j] + s.roots[j]*p[j])/2n
    end
    return du
end
