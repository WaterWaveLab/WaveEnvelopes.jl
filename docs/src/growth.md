<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->
# Predict sideband growth

Find the unstable band of a uniform wave and measure the rate with two short evolutions. This is the modulational instability, which [Benjamin1967a](@cite) found for Stokes waves on deep water.

## Choose the equation

Use [`CubicSchroedinger`](@ref) for the cubic Schrödinger equation `i ψ_t = −c ψ_xx + λ|ψ|²ψ` derived for deep water in [Zakharov1968](@cite), pp. 192–193, Eqs. (2.9) and (2.11). The default `dispersion=1//2` gives `c = 1/2` and the default `λ = −1` gives focusing. A carrier of amplitude A then admits growing pairs at separations `0 < |K| < 2|A|`, in agreement with the curvature criterion `λ ω″(q) < 0` of [Lighthill1965](@cite), pp. 275–276. The maximum rate is `A²`. Only the discrete separations `K = 2πm/ℓ` fit a period ℓ.

Use [`MajdaMcLaughlinTabak`](@ref) for the fractional model. Its defaults are `α = 1/2`, `β = 1` and `c = λ = 1`. The interaction applies `S` to every factor and again to the product.

```text
i ψ_t = c |∂ₓ|^α ψ + λ S(|φ|²φ),    φ = Sψ
s(k) = |k|^(−β/4) for k ≠ 0
```

The mean multiplier is one for `β = 0` and zero otherwise. The convention follows [Majda1997](@cite), p. 11, equations 2.1 to 2.3, at nonzero wavenumber. Reverse the sign of β when reading [Zakharov2001](@cite), p. 575, equation 2.1.

## Check both neighbours

Call [`frequency`](@ref) and [`sideband_growth`](@ref) with angular wavenumbers and real amplitude. Both predictions concern the unforced equation. For carrier q make sure q and both `q ± K` lie on the grid. The prediction itself uses no cutoff. At a band edge a zero exponential rate can coexist with linear growth. On a period of `2π`, the entry `a[j+1]` holds the coefficient of wave `j ⩾ 0`, because Julia arrays start at one with the mean at `a[1]`. See [pair](@manual).

[pair](@example)

[Squares show the measured rates. The fractional wave grows much more slowly even though its unstable band is wider here.](@drawing:growth)

The two columns come from perturbing the upper and lower neighbours separately. Dividing by their starting amplitude and removing the carrier phase gives the linear map to first order. Over one time unit the logarithm of the largest eigenvalue modulus estimates growth. The plot uses a longer box than the example. See [measured](@manual) for the settings and the sensitive edge. At the band edge the exponential rate can vanish while a perturbation grows linearly. For a filtered wave, use the full pair even if the sign of the dispersion curvature is known. With the default MMT coefficients at `q = 4`, the coefficient of `(K/q)²` in `D−B` changes from −0.23 at amplitude 0.4 to +0.25 at amplitude 2. Only the first train is unstable to sufficiently long modulations.

The entries below are the largest absolute rate errors. The first run uses a perturbation of 1e-5 and 128 steps. The second uses 1e-6 and 256 steps. A double eigenvalue at the band edge makes the second estimate particularly sensitive.

[accuracy](@table)

## Follow a fractional wave

On a period of `2π` the next carrier occupies wave 20 and has two neighbours at 19 and 21. The call at the end returns the conserved quantities per unit length.

[carrier](@example)

For `BigFloat` or double-double arithmetic add the external package GenericFFT to the environment and load it first. The type of `length` sets the precision.

## Which sign of the exponent?

In [Majda1997](@cite), p. 11, equations 2.1 to 2.3, the coefficients are `c = λ = 1`. Divide the integrated energy by the period for comparison with `energy` here. The paper [Cai2001](@cite), p. 554, equations 10 to 12, writes the power as `−σ` with `σ = β/4` and allows either sign of λ. Their σ is unrelated to noise.

Both [Zakharov2001](@cite), pp. 575–576, equations 2.1 to 2.5 and 2.11, and [Zakharov2004](@cite), pp. 5–6, equations 2.1 to 2.7, use `c = 1` and the opposite β. The earlier paper puts λ inside the Fourier kernel and the later one outside.

## How small a separation is safe?

[close](@table)

The direct rate uses `√(B²−D²)` from the two diagonals. The factored calculation agrees with a 256-bit reference here. Put `r = K/q`, `m = −β/4`, `b = λA²|q|^(4m)`. For a zero carrier or neighbour use the original pair with unit weights if β vanishes. Otherwise a zero wave breaks the coupling. Zero separation gives zero rate.

Use `U = ln|1−r²|/2` and `W = artanh(r)` inside the unit circle, `artanh(1/r)` outside. Then `w = exp(2mU)`. With `E(z) = expm1(z)` the two factors are

`D−B = c|q|^α T + b(4w sinh²(mW) + E(2mU))` and `D+B = (D−B) + 2bw`.

For `|r| < 1/2` take `T = E(αU) cosh(αW) + 2 sinh²(αW/2)`. Otherwise take `T = (E(α(U+W)) + E(α(U−W)))/2`. Use `log1p(−r²)` for the logarithm inside the unit circle. For p input bits try `n = 64 + 2^j p` bits for j from one to six. Each factor must reach `2^(p+32−n)` times the sum of the moduli of its terms; when `β = 0` with a wave at zero, the terms of `D−B` are the three of the dispersion and `2λA²` joins for `D+B`. A zero result can mean unresolved cancellation. See [small-rate](@manual).
