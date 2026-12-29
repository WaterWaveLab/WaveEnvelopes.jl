# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

# A band contains the slow Fourier modes, in increasing order about the carrier.
# The transform grid for products is independent of the grid for drawing the surface.
abstract type EnvelopeBand{D,T<:AbstractFloat} <: AbstractWaveProblem{D,T} end
abstract type SingleBand{D,T} <: EnvelopeBand{D,T} end
abstract type CoupledBands{D,T} <: EnvelopeBand{D,T} end

struct BandGrid{D,T}
    lengths::NTuple{D,T}
    modes::NTuple{D,Int}
    points::NTuple{D,Int}
    waves::Int
    κ::T
    depth::T
    gravity::T
    q::NTuple{D,Vector{T}}
    regime_check::Symbol
end

const BandData = Union{EnvelopeBand,BandGrid}
Base.:(==)(p::BandData,q::BandData) = typeof(p) == typeof(q) &&
    all(j -> getfield(p,j) == getfield(q,j),fieldnames(typeof(p)))
Base.hash(p::BandData,h::UInt) = foldl((s,j) -> hash(getfield(p,j),s),fieldnames(typeof(p)); init=hash(typeof(p),h))

band_axes(x::Real) = (x,)
band_axes(x::Tuple{Real,Real}) = x
band_axes(x) = throw(ArgumentError("give a number or a pair of numbers (got $x)"))
band_modes(n) = -(n÷2):(n÷2)
function band_grid(lengths, waves, modes, depth, gravity, points, regime_check)
    dims, M = band_axes(lengths), band_axes(modes)
    D = length(dims)
    length(M) == D && all(n -> n isa Integer && isodd(n) && 3 <= n <= typemax(Int)÷8, M) ||
        throw(ArgumentError("give an odd mode count of at least three for each direction"))
    waves isa Integer && 1 <= waves <= typemax(Int)÷12 && M[1] < 2waves ||
        throw(ArgumentError("give a positive integer waves with fewer than 2waves longitudinal modes"))
    L, g = water(first(dims), gravity)
    T = typeof(L)
    box = map(x -> parameter(T, :length, x), dims)
    all(>(0), box) || throw(ArgumentError("give positive periods"))
    depth isa Real && depth > 0 && T(depth) > 0 || throw(ArgumentError("give a positive depth or Inf"))
    κ = 2T(π)*waves/L
    isfinite(κ) && κ > 0 || throw(ArgumentError("the carrier is out of range in $T"))
    N = points === nothing ? ntuple(j -> nodes(nothing, ceil(Int, waves*(box[j]/L)) + M[j]÷2), D) : band_axes(points)
    length(N) == D && all(j -> N[j] isa Integer && N[j] >= M[j], 1:D) ||
        throw(ArgumentError("give at least as many sampling points as modes in every direction"))
    q = ntuple(j -> wavenumbers(box[j], band_modes(Int(M[j]))), D)
    return BandGrid(box, Int.(M), Int.(N), Int(waves), κ, T(depth), g, q, checked(regime_check))
end

function band_guard(check, invalid, message)
    (!invalid || check == :off) && return nothing
    check == :strict && throw(RegimeValidityError(message))
    @warn message
    return nothing
end

function band_bisect(f, a, b)
    while true
        m = a+(b-a)/2
        (a == m || b == m) && return m
        value = f(m)
        iszero(value) && return m
        if value < 0
            a = m
        else
            b = m
        end
    end
end

# Rates on a single band can also be supplied as functions of the physical wavenumber.
function band_linear(ω, k, damping=0, growth=0, noise=0)
    T = eltype(ω)
    all(isfinite, ω) || throw(ArgumentError("the band frequencies overflow in $T"))
    function field(f, name)
        f isa AbstractArray && size(f) != size(ω) && throw(DimensionMismatch("give $name of size $(size(ω))"))
        return reshape(rates(f isa AbstractArray ? vec(f) : f, vec(k), name), size(ω))
    end
    return (; ω, damping=field(damping,:damping), growth=field(growth,:growth), noise=field(noise,:noise))
end

carrier(p::EnvelopeBand) = p.grid.κ
band_shape(p::SingleBand) = p.grid.modes
band_shape(p::CoupledBands) = (p.grid.modes..., 2)
surface_representation(::EnvelopeBand) = EnvelopeSurface()
domain(p::EnvelopeBand) = PeriodicBoxDomain(p.grid.lengths, p.grid.points; depth=p.grid.depth, gravity=p.grid.gravity)
band_nodes(b) = map((L,n) -> collect((L/n) .* (0:n-1)), b.lengths, b.points)
surface_nodes(p::EnvelopeBand{1}) = only(band_nodes(p.grid))
surface_nodes(p::EnvelopeBand{2}) = band_nodes(p.grid)
closed(p::EnvelopeBand) = closed(p.linear)
conservative(::EnvelopeBand) = true
reversible(p::EnvelopeBand) = closed(p)
function capabilities(p::EnvelopeBand{D}) where D
    free = closed(p) && conservative(p)
    return SolverCapabilities(horizontal_dimension=D, domain_type=PeriodicBoxDomain, surface=EnvelopeSurface(),
        arbitrary_precision=true, time_reversible=reversible(p), conserves_energy=free, conserves_momentum=free)
end

function checkstate(p::EnvelopeBand{D,T}, a) where {D,T}
    a isa AbstractArray{Complex{T}} && size(a) == band_shape(p) ||
        throw(ArgumentError("give Complex{$T} coefficients of size $(band_shape(p))"))
    Base.require_one_based_indexing(a)
    all(isfinite, a) || throw(ArgumentError("give finite envelope coefficients"))
    return nothing
end

band_indices(b, n) = map((m,l) -> mod.(band_modes(m), l) .+ 1, b.modes, n)
function band_samples(b::BandGrid{D,T}, f; real_only=false) where {D,T}
    v = if f isa AbstractArray
        size(f) == b.points || throw(DimensionMismatch("give samples of size $(b.points)"))
        f
    elseif f isa Number
        fill(f, b.points)
    else
        x = band_nodes(b)
        applicable(f, first.(x)...) || throw(ArgumentError("give a number, grid array or function of $D coordinates"))
        [f(q...) for q in Iterators.product(x...)]
    end
    all(z -> z isa Number && isfinite(Complex{T}(z)) && (!real_only || isreal(z)), v) ||
        throw(ArgumentError(real_only ? "give a finite real long wave" : "give finite complex amplitudes"))
    transforms(T)
    return fft(Complex{T}.(v))[band_indices(b,b.points)...] ./ prod(b.points)
end
coefficients(p::SingleBand, A) = band_samples(p.grid, A)

"""
    coefficients(p::CrossingSeas, A0, B0)
    coefficients(p::WiltonRipple, A0, B0)

Stack two Fourier bands along the last axis. Pass a separate number, function
or grid of samples in metres for each field. The centre of each band holds
its carrier. Recover both grids with `A, B = envelope(p, z)`.

For crossing seas the fields describe the two directions of
[Onorato et al. (2010)](@cite:Onorato2010). For the harmonic pair of
[McGoldrick (1970)](@cite:McGoldrick1970) the fundamental comes first.
Both models retain the fast temporal phases.

```jldoctest
julia> using WaveEnvelopes

julia> p = CrossingSeas(length=100, waves=8, modes=7, angle=π/3);

julia> z = coefficients(p, 0.05, 0.02im);

julia> A, B = envelope(p, z);

julia> A[1] ≈ 0.05 && B[1] ≈ 0.02im
true
```
"""
coefficients(p::CoupledBands{D}, A, B) where D = cat(band_samples(p.grid,A), band_samples(p.grid,B); dims=D+1)
component(a,j) = selectdim(a, ndims(a), j)
function band_field(b::BandGrid{D,T}, a) where {D,T}
    transforms(T)
    v = zeros(Complex{T}, b.points)
    v[band_indices(b,b.points)...] .= a
    return bfft(v)
end
envelope(p::SingleBand, a) = (checkstate(p,a); band_field(p.grid,a))
envelope(p::CoupledBands, a) = (checkstate(p,a); ntuple(j -> band_field(p.grid, component(a,j)), 2))
steepness(p::SingleBand, a) = carrier(p)*maximum(abs, envelope(p,a))
function surface_elevation(p::SingleBand{1}, a)
    z = envelope(p,a) .* cis.(carrier(p) .* surface_nodes(p))
    return real.(z .+ p.bound .* z.^2)
end

# A product of three modes cannot fold back into the band with this padding.
# Each integration owns its plans, including those for the mean-flow derivatives.
struct BandWork{P,I,F,B,C}
    model::P
    indices::I
    forward::F
    backward::B
    tables::C
end
pad_size(b) = map(m -> nextpow(2,2m-1), b.modes)
function pad_frequencies(b::BandGrid{D,T}, n) where {D,T}
    return ntuple(j -> [2T(π)/b.lengths[j]*(m <= n[j]÷2 ? m : m-n[j]) for m in 0:n[j]-1], D)
end
band_tables(p, n) = nothing
function interaction_term(p::EnvelopeBand{D,T}) where {D,T}
    transforms(T)
    n = pad_size(p.grid)
    a = zeros(Complex{T}, n)
    return BandWork(p, band_indices(p.grid,n), plan_fft!(a), plan_bfft!(a), band_tables(p,n))
end
Base.deepcopy_internal(w::BandWork, dict::IdDict) = interaction_term(Base.deepcopy_internal(w.model,dict))
function lift(w, a)
    v = zeros(eltype(a), pad_size(w.model.grid))
    v[w.indices...] .= a
    return w.backward * v
end
function project_band!(du, w, v)
    w.forward * v
    @views du .= v[w.indices...] ./ length(v)
    return nothing
end
function filtered(w, f, symbol)
    v = complex.(f)
    w.forward * v
    v .*= symbol
    w.backward * v
    return v ./= length(v)
end
(w::BandWork)(du,a,t) = band_rhs!(du, w, w.model, a, t)
function band_rhs!(du, w, p::SingleBand, a, t)
    v = lift(w,a)
    @. v = -im*p.β*abs2(v)*v
    return project_band!(du,w,v)
end
function problem(p::EnvelopeBand)
    b = p.linear
    L = DiagonalLinear(complex.(b.growth .- b.damping, .-b.ω))
    noise = all(iszero,b.noise) ? nothing : WhiteNoise(b.noise)
    w = interaction_term(p)
    return SemilinearProblem(w,L; noise,energy=band_invariant(p,w),model=p)
end
band_invariant(p,w) = conservative(p) ? a -> band_energy(p,w,a) : nothing
method_for(p::EnvelopeBand) = closed(p) ? LawsonVerner(8) : LawsonDP54()
function TimeStepper(p::EnvelopeBand, a; method=nothing, kwargs...)
    checkstate(p,a)
    return TimeStepper(problem(p),a; method=something(method,method_for(p)),kwargs...)
end
function evolve!(a, p::EnvelopeBand, time; kwargs...)
    checkstate(p,a)
    if p.grid.regime_check != :off
        band_guard(p.grid.regime_check, steepness(p,a) > STEEPEST,
            "The initial steepness exceeds the envelope limit of $STEEPEST. Reduce the amplitude.")
    end
    return run!(a,p,time; kwargs...)
end
mirror!(a, ::EnvelopeBand) = conj!(a)
function reverse_flow!(a, p::EnvelopeBand)
    checkstate(p,a)
    reversible(p) || throw(ArgumentError("this flow cannot be reversed with the given forcing or current"))
    return mirror!(a,p)
end
function band_energy(p::EnvelopeBand, w, a)
    # The nonlinear Hamiltonian here is homogeneous of degree four.
    N = similar(a)
    w(N,a,0)
    return sum(p.linear.ω .* abs2.(a)) - imag(dot(a,N))/2
end
function energy(p::EnvelopeBand, a)
    checkstate(p,a)
    conservative(p) || throw(ArgumentError("this equation has no conserved Hamiltonian"))
    return band_energy(p,interaction_term(p),a)
end
momentum(p::SingleBand{1}, a) = (checkstate(p,a); sum((carrier(p) .+ only(p.grid.q)) .* abs2.(a)))
function conserved_quantities(p::SingleBand{1}, a)
    checkstate(p,a)
    return (action=sum(abs2,a), momentum=momentum(p,a), energy=energy(p,a))
end
function frequency(p::SingleBand{1,T}, k, A) where T
    x = parameter(T,:k,k)
    x > 0 || throw(ArgumentError("give a positive wavenumber"))
    return band_frequency(p,x-carrier(p)) + p.β*abs2(parameter(T,:A,A))
end
frequency(p::SingleBand{1}, A=0) = frequency(p,carrier(p),A)
band_frequency(p, q) = p.ω + (p.cg + p.α*q)*q
function sideband_growth(p::SingleBand{1,T}, K, A) where T
    h, a = parameter(T,:K,K), parameter(T,:A,A)
    d = band_curvature(p,h)
    return sqrt(max(zero(T), -d*(d+2p.β*a^2)))
end
band_curvature(p,h) = p.α*h^2

# A second difference of frequencies loses twice as many bits as the
# separation of the sidebands. Evaluate all three terms at the same precision.
function exact_even_frequency(k::T, h, d, g, τ) where T
    iszero(h) && return zero(T)
    extra = 2max(0,exponent(k)-exponent(abs(h)))
    value = setprecision(BigFloat,precision(k)+extra+48) do
        a, x, depth, gravity, tension = BigFloat.((k,h,d,g,τ))
        f(z) = sqrt((gravity+tension*z^2)*z*tanh(z*depth))
        (f(a+x)+f(a-x))/2-f(a)
    end
    return T(value+0)
end

"""
    CrossingSeas(; length, waves, modes, angle, depth=Inf, order=3, gravity=nothing,
                   damping=0, growth=0, noise=0, points=nothing, regime_check=:strict)

Follow two trains with equal carrier magnitude at full angle `0 < angle ⩽ π` in radians.
Give metres and seconds, a scalar number of carrier wavelengths in the first period,
and odd mode counts. A scalar period follows the bisector, or the common line for
counterpropagation. A pair of periods follows both horizontal coordinates. Only the
envelopes have to be periodic. The state stacks normalised Fourier bands in its
last dimension, with the centre modes at the carriers. The two amplitudes are
in metres and include the fast temporal phases. Pass the fields separately
as `z = coefficients(p, A0, B0)` and recover `A, B = envelope(p, z)`. Use
scalar `length`, `modes` and sideband offset for a line, or pairs for a plane.

The crossing problem of [Onorato et al. (2006)](@cite:Onorato2006) uses
the deep-water cubic equations in [Onorato et al. (2010)](@cite:Onorato2010)
and [Shukla et al. (2006)](@cite:Shukla2006). The fourth-order Hamiltonian model
of [Gramstad and Trulsen (2011)](@cite:Gramstad2011a) retains exact dispersion,
both induced flows and both cross derivatives. Amplitudes then denote canonical
variables scaled at the carriers. For finite depth the cubic extension uses the
resonant kernel of [Krasitskii (1994)](@cite:Krasitskii1994), equations
(3.25) and (4.7), and its directional
long-wave limit with zero background flow, following the decomposition of
[Gramstad and Trulsen (2011)](@cite:Gramstad2011). Use well separated narrow bands.

```jldoctest
julia> using WaveEnvelopes

julia> p = CrossingSeas(length=100, waves=8, modes=5, angle=π/3);

julia> size(coefficients(p, 0.05, 0.02))
(5, 2)
```
"""
struct CrossingSeas{D,T,F} <: CoupledBands{D,T}
    grid::BandGrid{D,T}
    linear::F
    angle::T
    order::Int
    ω::T
    cg::T
    α::T
    ξ::T
    ζ::T
    directions::NTuple{2,NTuple{2,T}}
    H::NTuple{2,NTuple{2,T}}
    bound::NTuple{3,T}
end

# The regular coefficients are E and half its two carrier gradients. Differentiating
# along the circle avoids subtracting the separate poles of F and G at angle π.
function deep_coupling(z)
    r = (z^2-4)/(z-4)
    e = -(z^4 - 20z^2 + 48 + 8r*(z^2-4))/8
    de = -(z^3 - 10z + 8z*r - 2r^2)/2
    return e, de
end
function crossing_bounds(κ, d, g, ω, u, v)
    s = tanh(κ*d)
    self = κ*(3-s^2)/(4s^3)
    x, y = κ .* collect(u), κ .* collect(v)
    function pair(sign)
        q = x + sign*y
        G = vertical(q,d)
        iszero(G) && return zero(κ)
        f = drive((x,ω),(sign*y,sign*ω),q,G,g)
        return g*(G*f.y - f.ν*f.x)/(2*(g*G-f.ν^2))
    end
    return self, pair(1), pair(-1)
end
band_xy(q::Tuple{T}) where T = (q[1], zero(T))
band_xy(q::Tuple{T,T}) where T = q
band_dot(u,v) = u[1]*v[1]+u[2]*v[2]
function crossing_dispersion(b, order, ω, c, α, u, q)
    x, y = q
    κ = b.κ
    if order == 4
        return sqrt(b.gravity*hypot(κ*u[1]+x, κ*u[2]+y))
    end
    r = band_dot(u,q)
    return ω + (c + α*r)*r + c/(2κ)*(u[1]*y - u[2]*x)^2
end
function CrossingSeas(; length, waves, modes, angle, depth=Inf, order=3, gravity=nothing,
                        damping=0, growth=0, noise=0, points=nothing, regime_check=:strict)
    b = band_grid(length,waves,modes,depth,gravity,points,regime_check)
    κ, d, g = b.κ, b.depth, b.gravity
    T, D = typeof(κ), Base.length(b.modes)
    θ = parameter(T,:angle,angle)
    angle isa AbstractFloat && angle == oftype(angle,π) && (θ = T(π))
    0 < θ <= T(π) || throw(ArgumentError("give a full crossing angle in (0, π]"))
    order in (3,4) || throw(ArgumentError("give order = 3 or 4"))
    order == 4 && isfinite(d) && throw(RegimeValidityError("Fourth-order crossing seas require deep water. Use order = 3."))
    checkdepth(κ*d,b.regime_check)
    ω, c, α = dispersion_series(κ,d,g,2)
    scale = g/(2ω)
    counter = θ == T(π)
    h, s = counter ? (zero(T),one(T)) : (cos(θ/2),sin(θ/2))
    axis = D == 1 && counter ? (zero(T),one(T)) : (one(T),zero(T))
    u, v = D == 1 && counter ? ((one(T),zero(T)),(-one(T),zero(T))) : ((h,s),(h,-s))
    e, de = deep_coupling(2h)
    H = map((u,v)) do a
        (scale*κ^2) .* ((3e/4) .* a .+ (de/2) .* (axis .- h .* a))
    end
    ξ = scale*four_waves(κ,κ,κ,κ,d,g)
    ka, kb = κ .* collect(u), κ .* collect(v)
    ζ = isinf(d) ? scale*κ^3*e/2 : scale*four_waves(ka,kb,ka,kb,d,g)
    q = band_xy.(collect(Iterators.product(b.q...)))
    stack(f) = cat(map(x -> f(u,x),q),map(x -> f(v,x),q); dims=D+1)
    k = stack((a,x) -> hypot((κ .* a .+ x)...))
    linear = band_linear(stack((a,x) -> crossing_dispersion(b,order,ω,c,α,a,x)), k, damping,growth,noise)
    return CrossingSeas(b,linear,θ,Int(order),ω,c,α,ξ,ζ,(u,v),H,crossing_bounds(κ,d,g,ω,u,v))
end

# The finite-depth singular exchange is the average of the two time orderings.
# Each density has its own transport frequency. Its constant mode drives no flow.
function crossing_flow(p, i, j, q)
    T = typeof(q[1])
    κ, d, g, ω, c = T.((carrier(p),p.grid.depth,p.grid.gravity,p.ω,p.cg))
    r = hypot(q...)
    iszero(r) && return zero(κ)
    u, v = band_dot(T.(p.directions[i]),q)/r, band_dot(T.(p.directions[j]),q)/r
    scale = g/(2ω)
    if isinf(d)
        return p.order == 4 ? -scale*κ^2*u*v*r : zero(κ)
    end
    l = g*κ^2*sech(κ*d)^2/(2ω)
    value(z) = (g*κ^2*u*v + d*l^2 + z*κ*l*(u+v))/(g*d-z^2)
    return -scale*(value(c*u)+value(c*v))/2
end
function band_tables(p::CrossingSeas, n)
    q = band_xy.(collect(Iterators.product(p.grid.q...)))
    k = band_xy.(collect(Iterators.product(pad_frequencies(p.grid,n)...)))
    flow = ntuple(i -> ntuple(j -> map(x -> crossing_flow(p,i,j,x), k),2),2)
    along = map(u -> map(x -> band_dot(u,x),q), p.directions)
    cross = map(u -> map(x -> band_dot(u,x),q), p.H)
    return (; flow, along, cross)
end

function band_rhs!(du, w, p::CrossingSeas, a, t)
    f = ntuple(i -> lift(w,component(a,i)),2)
    ρ = map(x -> abs2.(x),f)
    table = w.tables
    for i in 1:2
        j = 3-i
        A, B = f[i], f[j]
        v = @. (p.ξ*ρ[i] + 2p.ζ*ρ[j])*A
        if p.order == 4 || isfinite(p.grid.depth)
            for l in 1:2
                v .+= A .* real.(filtered(w,ρ[l],table.flow[i][l]))
            end
        end
        if p.order == 4
            # Here D = −i∇. Form D|B|² by the product rule before truncation.
            diff(l, k) = lift(w,component(a,l) .* k)
            DA = diff(i,table.along[i])
            HA, HB, GB = diff(i,table.cross[i]), diff(j,table.cross[i]), diff(j,table.cross[j])
            s = 3p.grid.gravity*carrier(p)^2/(2p.ω)
            @. v += s*ρ[i]*DA + 2ρ[j]*HA + A*(2im*imag(conj(B)*HB) + 2real(conj(B)*GB))
        end
        project_band!(component(du,i),w, -im .* v)
    end
    return nothing
end

function momentum(p::CrossingSeas{D,T}, a) where {D,T}
    checkstate(p,a)
    m = ntuple(D) do j
        sum(1:2) do i
            k = carrier(p)*p.directions[i][j]
            sum((k + p.grid.q[j][I[j]])*abs2(a[I,i]) for I in CartesianIndices(p.grid.modes))
        end
    end
    return D == 1 ? m[1] : m
end
function conserved_quantities(p::CrossingSeas, a)
    checkstate(p,a)
    A, B = ntuple(i -> sum(abs2,component(a,i)),2)
    return (action_A=A, action_B=B, action=A+B, momentum=momentum(p,a), energy=energy(p,a))
end
function steepness(p::CrossingSeas, a)
    A,B = envelope(p,a)
    return carrier(p)*maximum(abs.(A) .+ abs.(B))
end
function surface_elevation(p::CrossingSeas, a)
    checkstate(p,a)
    κ = carrier(p)
    x = Iterators.product(band_nodes(p.grid)...)
    A, B = ntuple(2) do i
        u = p.directions[i]
        f = band_field(p.grid,component(a,i))
        if p.order == 4
            q = Iterators.product(p.grid.q...)
            slope = [band_dot(u,band_xy(k))/(4κ) for k in q]
            free = f .+ band_field(p.grid,slope .* component(a,i))
        else
            free = f
        end
        phase = [cis(κ*band_dot(u,band_xy(y))) for y in x]
        (free .* phase, f .* phase)
    end
    h, plus, minus = p.bound
    return @. real(A[1]+B[1]+h*(A[2]^2+B[2]^2)+plus*A[2]*B[2]+minus*A[2]*conj(B[2]))
end
function frequency(p::CrossingSeas{D,T}, amplitudes::Tuple) where {D,T}
    a, b = map(x -> abs2(parameter(T,:amplitude,x)), amplitudes)
    return (p.ω+p.ξ*a+2p.ζ*b, p.ω+p.ξ*b+2p.ζ*a)
end

# Linearise in the two upper sidebands and the conjugates of the lower ones.
# Subtract the common transport before forming the quartic.
function crossing_matrix(p::CrossingSeas{D}, K, amplitudes) where D
    length(K) == D || throw(ArgumentError("give one perturbation wavenumber per direction"))
    q = band_xy(K)
    A = amplitudes
    length(A) == 2 || throw(ArgumentError("give two carrier amplitudes"))
    T = typeof(q[1])
    κ, c, α, ξ, ζ, g₀, ω = T.((carrier(p),p.cg,p.α,p.ξ,p.ζ,p.grid.gravity,p.ω))
    M = zeros(T,4,4)
    for i in 1:2
        j = 3-i
        u = T.(p.directions[i])
        S = (ξ+crossing_flow(p,i,i,q))*A[i]^2
        C = (2ζ+crossing_flow(p,i,j,q))*A[i]*A[j]
        f, g = band_dot(T.(p.H[i]),q), band_dot(T.(p.H[j]),q)
        for sign in (1,-1)
            row = sign == 1 ? i : 2+i
            k = sign .* q
            if p.order == 3
                h = band_dot(u,k)
                d = c*h + α*h^2 + c/(2κ)*(u[1]*k[2]-u[2]*k[1])^2
            else
                # Use |κu+K|²−κ² directly, since u is a unit vector.
                r = 2κ*band_dot(u,k)+sum(abs2,k)
                δ = r/(hypot((κ .* u .+ k)...)+κ)
                d = g₀*δ/(sqrt(g₀*(κ+δ))+ω)
                d += 3ξ/κ*band_dot(u,k)*A[i]^2 + 2sign*f*A[j]^2
            end
            M[row,i] = M[row,2+i] = sign*S
            M[row,row] += sign*d
            M[row,j] = M[row,2+j] = sign*C
            if p.order == 4
                M[row,j] += (f+sign*g)*A[i]*A[j]
                M[row,2+j] += (f-sign*g)*A[i]*A[j]
            end
        end
    end
    return M
end

# Factor x⁴ + b x² + c x + d into two real quadratics. The largest root
# of z((b+z)²−4d) = c² gives the square of their opposite linear coefficients.
function quartic_growth(M::Matrix{T}) where T
    trace4(x) = sum(i -> x[i,i],1:4)
    shift = trace4(M)/4
    for i in 1:4
        M[i,i] -= shift
    end
    scale = maximum(abs,M)
    iszero(scale) && return zero(T)
    M ./= scale
    Q = M*M
    b, c = -trace4(Q)/2, -trace4(M*Q)/3
    d = (2b^2-trace4(Q*Q))/4
    if iszero(c)
        Δ = b^2-4d
        y = Δ >= 0 ? (b+sqrt(Δ))/2 : (sqrt(d)+b/2)/2
        return scale*sqrt(max(zero(T),y))
    end
    f(z) = z*((b+z)^2-4d)-c^2
    lo, hi = zero(T), one(T) + 2abs(b) + 2sqrt(abs(d)) + abs(c)
    turning = (-2b+sqrt(max(zero(T),b^2+12d)))/3
    turning > 0 && f(turning) <= 0 && (lo = turning)
    while true
        m = (lo+hi)/2
        (m == lo || m == hi) && break
        if f(m) > 0
            hi = m
        else
            lo = m
        end
    end
    return scale*sqrt(max(zero(T), 2b+hi+2abs(c)/sqrt(hi)))/2
end
"""
    sideband_growth(p::CrossingSeas, K, (A₀,B₀))

Return the largest exponential growth rate in reciprocal seconds of the
four neighbours of two uniform trains. Give K in rad/m, as a pair in two
dimensions, and both amplitudes in metres. The linearisation uses the
quartic of [Shukla et al. (2006)](@cite:Shukla2006), equation (2), extended
to the dynamics of [Gramstad and Trulsen (2011)](@cite:Gramstad2011a)
at fourth order. The background must be unforced.

```jldoctest
julia> using WaveEnvelopes

julia> p = CrossingSeas(length=20π, waves=10, modes=5, gravity=1, angle=π/3);

julia> sideband_growth(p,0.1,(0.1,0.1)) > 0
true
```
"""
function sideband_growth(p::CrossingSeas{D,T}, K, amplitudes::Tuple) where {D,T}
    closed(p) || throw(ArgumentError("the stationary crossing-sea relation needs zero noise and net forcing"))
    q = map(x -> parameter(T,:K,x), K isa Tuple{Real} ? K : band_axes(K))
    length(q) == D || throw(ArgumentError("give one perturbation wavenumber per direction"))
    length(amplitudes) == 2 || throw(ArgumentError("give two carrier amplitudes"))
    A = map(x -> parameter(T,:amplitude,x),amplitudes)
    all(iszero,q) && return zero(T)
    # The constant term of the characteristic polynomial can be as small as |K|⁴.
    bits = 2precision(carrier(p)) + 64 + 4max(0,exponent(carrier(p))-exponent(maximum(abs,q)))
    rate = setprecision(BigFloat,bits) do
        quartic_growth(crossing_matrix(p,BigFloat.(q),BigFloat.(A)))
    end
    return T(rate+0)
end
