# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

# The compact equation with quadratic dispersion, on an interval of length 8π
# in the slow coordinate. Only this experiment admits nonpositive waves.
module ProjectionExperiment
using FFTW, LinearAlgebra

function grid(J, project)
    n = nextpow(2, 4J+1)
    j = [m <= n÷2 ? m : m-n for m in 0:n-1]
    k = (20 .+ j) ./ 20                    # 1 + εK, K = j/4 and ε = 0.2
    keep = (abs.(j) .<= J) .& (.!project .| (k .> 0))
    return (; n, j, k, keep)
end

function cubic(a, grid)
    (; k, n, keep) = grid
    b, d, e = bfft(a), bfft(k .* a), bfft(k.^2 .* a)
    modulus(v) = ifft(abs.(k .- 1) .* fft(abs2.(v)))
    F = fft(conj.(b) .* d .* e - b .* modulus(d)) + k .* fft(b .* abs2.(d) - d .* modulus(b))
    return ifelse.(keep, F ./ (2n), 0.0im)
end

function stationary(J, Ω, project)
    g = grid(J, project)
    K = g.j ./ 4
    # Start afresh at each cutoff from the Fourier shape of the cubic soliton.
    a = complex.(g.keep .* sech.(π .* K ./ (2sqrt(8Ω))))
    D = Ω .+ K.^2 ./ 8
    for iter in 1:2000
        F = cubic(a, g)
        r = real(dot(a, D .* a))/real(dot(a, F))
        r > 0 && isfinite(r) || break
        residual = norm(D .* a - F)/norm(D .* a)
        if residual < 1e-9
            profile = abs.(bfft(a))
            return (; J, Ω, project, iter, peak=maximum(profile), residual,
                excluded=sum(abs2,a[g.k .<= 0])/sum(abs2,a),
                tail=norm(a[abs.(g.j) .> 0.8J])/norm(a), profile)
        end
        a .= r^(3/2) .* F ./ D
    end
    error("No stationary packet for J = $J, Ω = $Ω, projection = $project")
end

function measure()
    dir = joinpath(@__DIR__, "data")
    credit = "# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)"
    runs = [stationary(J, Ω, project) for Ω in (0.4, 1.0)
            for J in (128, 256, 512, 1024, 2048, 4096) for project in (true, false)]
    open(joinpath(dir, "projection.csv"), "w") do io
        println(io, credit, "\ncutoff,frequency,positive,iterations,peak,residual,excluded,tail")
        for r in runs
            println(io, join((r.J, r.Ω, Int(r.project), r.iter, r.peak, r.residual, r.excluded, r.tail), ','))
        end
    end
    open(joinpath(dir, "data_packet.csv"), "w") do io
        println(io, credit, "\ncutoff,positive,X,amplitude")
        for r in runs
            r.Ω == 1 && r.J in (256, 1024, 4096) || continue
            n = length(r.profile)
            for j in 0:floor(Int, 2n/(8π))
                println(io, join((r.J, Int(r.project), 8π*j/n, r.profile[j+1]), ','))
            end
        end
    end
end
end

abspath(PROGRAM_FILE) == (@__FILE__) && ProjectionExperiment.measure()
