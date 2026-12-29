# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
using WaveEnvelopes, LinearAlgebra
p = MajdaMcLaughlinTabak(points=31)
function column(j)
    a = zeros(ComplexF64, 31)
    a[5], a[j+1] = 0.4, 1e-6
    evolve!(a, p, 1; step=1/256)
    b = a .* (conj(a[5])/abs(a[5]))
    [b[6], conj(b[4])] / 1e-6
end
M = hcat(column(5), column(3))
for r in (sideband_growth(p,4,1,0.4), log(maximum(abs,eigvals(M))))
    println(round(r; digits=9))
end
