# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

# |q| tanh(|q| d), which gives the vertical velocity of a still surface from the potential there, and the frequency of a free wave
vertical(q, d) = (m = norm(q); iszero(m) ? m : m*tanh(m*d))
free_frequency(k, d, g) = sqrt(g*vertical(k, d))

# Two waves with the wavenumbers κ₁, κ₂ and the frequencies ν₁, ν₂, all negative for a conjugate amplitude, drive the second order
# at q = κ₁ + κ₂ and ν = ν₁ + ν₂. In units of s = √(ω₁ω₂)/2 and of the product of the amplitudes the rate of the elevation is −ix
# and that of the potential is y.
function drive((κ₁, ν₁), (κ₂, ν₂), q, G, g)
    ν = ν₁ + ν₂
    return (; ν, x=dot(q, κ₁/ν₁ + κ₂/ν₂) - G*ν/g, y=-(g*dot(κ₁, κ₂)/(ν₁*ν₂) + ν₁*ν₂/g))
end

# The strength of four waves is the quartic energy of the water and half of what the second order waves of each pair do on the
# other pair. The wave q = 0 is the mean level and the mean current, which stay zero.
function four_waves(k, k₁, k₂, k₃, d, g)
    sizes = map(norm, (k, k₁, k₂, k₃))
    lo, hi = extrema(sizes)
    iszero(lo) && return zero(lo)
    if k == k₁ == k₂ == k₃
        σ = tanh(hi*d)
        return (hi/σ)^3 * ((9σ^4 - 10σ^2 + 9)/8)
    end
    # For a difference wave the frequency subtraction loses about log₂(hi/|q|) bits.
    # On a shallow bed the detuning can cost another two powers of the relative depth.
    # These cutoffs change only the working precision. Only q = 0 omits the response.
    gap = lo
    for r in (norm(k + k₁), norm(k - k₂), norm(k₁ - k₂))
        iszero(r) || (gap = min(gap, r))
    end
    if gap < hi/1024 || lo*d < 1/64
        shallow = isinf(d) ? 0 : max(0, -exponent(lo) - exponent(d))
        lost = exponent(hi) - exponent(gap) + 2shallow
        bits = precision(hi) + lost + 64
        value = setprecision(BigFloat, bits) do
            x, y, z = BigFloat.(k), BigFloat.(k₁), BigFloat.(k₂)
            # Reconstruct the partner before taking either frequency difference.
            water_energy(x, y, z, fourth(x, y, z), BigFloat(d), BigFloat(g))
        end
        return oftype(hi, value + 0)
    end
    return water_energy(k, k₁, k₂, k₃, d, g)
end
function water_energy(k, k₁, k₂, k₃, d, g)
    ω = map(κ -> free_frequency(κ, d, g), (k, k₁, k₂, k₃))
    any(iszero, ω) && return zero(ω[1])
    a, b, c, e = (-k, -ω[1]), (-k₁, -ω[2]), (k₂, ω[3]), (k₃, ω[4])
    return sqrt(ω[1]*ω[2])*sqrt(ω[3]*ω[4])/8 * (exchange(a, b, c, e, d, g) + exchange(a, c, b, e, d, g) + exchange(a, e, b, c, d, g))
end
function exchange(a, b, c, e, d, g)
    bend((κ₁, ν₁), (κ₂, ν₂)) = dot(κ₂, κ₂)*ν₁/ν₂ + dot(κ₁, κ₁)*ν₂/ν₁
    quartic = (bend(a, b) + bend(c, e))/g
    q = a[1] + b[1]
    iszero(q) && return quartic
    G = vertical(q, d)
    A, B = drive(a, b, q, G, g), drive(c, e, -q, G, g)
    work(A, B) = (g*A.x*B.x - G*A.y*B.y + A.ν*(A.x*B.y - B.x*A.y))/2(g*G - A.ν^2)
    return quartic - G*A.ν*B.ν/g^2 + work(A, B) + work(B, A)
end
