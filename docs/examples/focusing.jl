# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
using WaveEnvelopes
function pulse(x, t)
    z = cos(sqrt(2)*x)
    cis(t) * (-sqrt(2)*sinh(t) + im*z) / (sqrt(2)*cosh(t) - z)
end
function focus_error(n, tol)
    p = CubicSchroedinger(length=sqrt(2)*π, points=n)
    a = coefficients(p, x -> pulse(x, -2.0))
    evolve!(a, p, (-2.0, 0.0); rtol=tol)
    target = pulse.(surface_nodes(p), 0.0)
    maximum(abs, envelope(p, a) - target)
end
for n in (15, 31, 63), tol in (1e-6, 1e-10)
    println(n, "  ", tol, "  ", round(focus_error(n, tol); sigdigits=3))
end
