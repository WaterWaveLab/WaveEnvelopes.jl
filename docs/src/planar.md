<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->
# Can a wave grow sideways?

Turn a small disturbance across the crests and a wave that is stable along the flume can become unstable in a basin.

The pair with offsets (0.1, 0) rad/m is stable for a 0.1 m wave at relative depth 1.2 with gravity and carrier wavenumber both one in SI units. Give it a transverse component of 0.06 rad/m and the exponential rate becomes 0.001681574 per second. See [planar-packets](@manual) for the geometry and [Tutorial 2](tutorial-flume.md) for the evolution.

```jldoctest
using WaveEnvelopes
packet = DaveyStewartson(length=(20π, 100π/3), waves=10,
                         modes=(5, 5), depth=1.2, gravity=1)
rates = (sideband_growth(packet, (0.1, 0), 0.1),
         sideband_growth(packet, (0.1, 0.06), 0.1))
println(round.(rates; sigdigits=7))

# output
(0.0, 0.001681574)
```

[The dark wedge on the left contains growing oblique disturbances. The horizontal axis is stable. On the right the dashed boundary marks equality of group and long-wave speeds. Grey bands exclude resonances. The colour scales give growth in thousandths per second.](@drawing:oblique)

Download the [gravity growth rates](@data:trackA_oblique) and the [capillary growth rates](@data:trackA_capillary). The right map holds the offset at (0.08, 0.08) rad/m and the amplitude at 0.05 m. Each missing value lies within a grey band.

## Set the box and the carrier

The periods of [`DaveyStewartson`](@ref) are in metres. The carrier travels along the first axis with ``\kappa=2\pi n/L_x`` for `waves=n`. The positive odd sizes `modes=(Mx,My)` must each be at least three. Use [`coefficients`](@ref) with a constant, a function of two coordinates or a matrix on the pair of vectors returned by [`surface_nodes`](@ref). The result is a matrix in Fourier order with the carrier in its first entry.

The complex envelope in metres includes the time phase. Its real first harmonic is the real part of ``A\exp(i\kappa x)``. The call [`surface_elevation`](@ref) adds the bound second harmonic and mean level. The surface potential is in square metres per second. The default quadratic dispersion uses the two curvatures of the frequency surface. The option `dispersion=:exact` changes only the linear phase. The conventions and the return current are derived in [ds-derivation](@manual) from [Benney1969a](@cite), pp. 379–380, and [Davey1974](@cite), pp. 105–106.

## Decide which offsets can grow

The mean potential has zero average. Write ``I=\lvert A\rvert^2``, let ``c`` be the group speed and put ``\alpha=1-c^2/(g d)``. With ``B=\sigma\kappa^2/(\rho g)``, ``J=g(1+B)/(2\omega)``, ``ℓ=\partial\omega/\partial d`` at fixed carrier wavenumber and ``E=\kappa+cℓ/g``, its equation is

```math
\alpha Q_{xx}+Q_{yy}=-\frac{J E}{d} I_x. \label{eq-planar-mean}
```

The uniform train has nonlinear frequency shift ``S a^2``. The multiplier for a nonzero difference ``K`` is

```math
C(K)=S-\frac{Jℓ^2}{g}-\frac{J E^2 K_x^2}{d(\alpha K_x^2+K_y^2)}. \label{eq-planar-response}
```

For quadratic dispersion set ``D=\lambda K_x^2+\mu K_y^2``, where ``\lambda=\omega''(\kappa)/2`` and ``\mu=c/(2\kappa)``. For exact dispersion use half the sum of the two neighbour frequencies minus the carrier frequency. Use [`sideband_growth`](@ref) with the call `sideband_growth(p, (Kx, Ky), a)`. Give both offsets in rad/m as one pair and the carrier amplitude `a` in metres. The rate in inverse seconds is

```math
g_s=\sqrt{\max(0,-D(D+2C(K)a^2))}. \label{eq-planar-growth}
```

Growth requires opposite signs of ``D`` and ``C(K)`` and a small enough offset, ``0<\lvert D\rvert<2\lvert C(K)\rvert a^2``. Check the directions actually present in the box. The gravity threshold for collinear neighbours lies between 1.362782 and 1.362783 in relative depth. The proof for quadratic dispersion in [ds-oblique](@manual) finds an oblique sector all the way down to 0.5, where the strict depth limit begins. The positive product in [Davey1974](@cite), p. 108, Eq. (3.9), denotes stability to long modulations. The longitudinal coefficient agrees with [Hasimoto1972](@cite), p. 807, Eq. (4.7). The infinite-depth gravity limit gives the hyperbolic Schrödinger equation of [Vuillon2018](@cite), pp. 203–204.

With no forcing or damping [`conserved_quantities`](@ref) returns mean squared amplitude, the two components of momentum relative to the carrier and the Hamiltonian. The quartic energy includes the current. See [ds-energy](@manual).

## Recognise a resonant calculation

Use surface tension in N/m and density in kg/m³. The mean equation is elliptic for ``c^2<g d`` and hyperbolic for ``c^2>g d``. The strict choice rejects detuning below 0.05 in either ``\lvert\omega(2\kappa)/\omega(\kappa)-2\rvert`` or ``\lvert\alpha\rvert``. On the hyperbolic side a characteristic direction satisfies ``\alpha K_x^2+K_y^2=0``. Exclude every nonzero difference of retained modes on either characteristic. Even if the forcing vanishes there, the mean potential at that difference would remain undetermined. Change the box or the band to avoid the singular division. The right panel also excludes ``\lvert\alpha+1\rvert<0.05`` for the chosen direction. A resonant wave needs its own evolution. See [ds-capillary](@manual).

Two printed factors in [Djordjevic1977](@cite), pp. 706–707, need correction. The transport term in Eq. (2.12) should be ``2/(1+B)``. The last term inside the square bracket in Eq. (2.17) should be ``g d(1-s^2)^2(1+B)^2/(4c^2)`` with ``s=\tanh(\kappa d)``. The derivation in [ds-djordjevic-erratum](@manual) gives both corrections and the normalization of the shifted current.

[planar](@notation)
