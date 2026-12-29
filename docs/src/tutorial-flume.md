<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->
# Tutorial 2. From an oblique disturbance to a downstream gauge

Decide whether a small disturbance will grow in a basin and how to compare waves at two gauges when the bed changes between them.

Run the five parts in order in one Julia session with `WaveEnvelopes`, `LinearAlgebra` and `WaterWaveBase`. The first calculation advances in seconds. From the second part onwards, the flume calculations advance in metres.

## Act 1. Turn the disturbance

Take relative depth 1.2 and amplitude 0.1 m with gravity and carrier wavenumber both one in SI units. A collinear pair of sidebands separated from the carrier by 0.1 rad/m cannot grow exponentially. Give the same pair opposite transverse offsets of 0.06 rad/m. For the new direction the two factors in the growth criterion of [Davey1974](@cite), p. 108, Eqs. (3.7)–(3.9), have opposite signs. See [ds-oblique](@manual).

Two equal real neighbours excite both the growing and the decaying solutions. Measure the beat between the carrier and those neighbours. After removing the common drift, its linear amplitude has zero initial derivative and second derivative equal to ``g_s^2`` times itself. The gain is therefore ``\cosh(g_s t)``. Taking a logarithm of the gain would underestimate the rate.

[tut_flume-1](@example)

[The stripes show departures of the envelope modulus from 0.1 m across the basin. On the same colour scale the oblique disturbance grows from 2 to about 5.56 micrometres.](@drawing:tut_oblique)

The gain at 1000 s is 2.780044. The rate inferred from it agrees with the prediction within one part per million. The action and Hamiltonian change by less than one part in ten billion. The two components of momentum start near zero, so compare absolute changes as in [ds-energy](@manual).

## Act 2. Put three waves through one flume

Use a 40 s record with ten carrier cycles and two neighbours. The water is 4 m deep. Supply the same real signal to the cubic and fourth-order Hamiltonian forms of spatial Dysthe and to spatial Zakharov. Keep harmonics 7 to 13 in all three. The spatial equations of [Kit2002](@cite), pp. 202–204, and the phase convention of [Fedele2012d](@cite), p. 841, are discussed in [fetch-gauge](@manual) and [spatial-zakharov-sec](@manual).

The narrow-band envelope lacks the time factor ``\exp(-i\omega_0 t)``. Restore it before comparing complex free waves. Divide the norm of each difference by the norm of the spatial Zakharov record. Compare all three fluxes with their own inlet values as in [fetch-invariants](@manual).

[tut_flume-2](@example)

For this group the fourth-order correction more than halves the difference at 30 m. Small flux changes alone would not have revealed the phase difference.

## Act 3. Find where the assumptions fail

A rise of 0.9 m concentrated around the foot of a bar gives ``\lvert d'\rvert/(\kappa d)>0.1`` there. The approximation of a slowly changing depth fails. The line `using WaterWaveBase: RegimeValidityError` in the first part imports the exception used to identify a violation of the strict limits.

The basin example uses scaled parameters to probe the long–short resonance. The deliberately large surface tension of 900 N/m and the default density of 1000 kg/m³ give ``\sigma/\rho=0.9`` m³/s². With gravity and carrier wavenumber both one in SI units, the group speed approaches the speed of a long wave at depth 2 m. The longitudinal coefficient of the mean equation nearly vanishes. Require the strict choice to identify each cause. See [shoaling-limits](@manual) and [ds-capillary](@manual).

[tut_flume-3](@example)

A near-resonant long wave requires its own dynamics. Spreading the depth change over many wavelengths resolves the separate problem of the steep slope.

## Act 4. Keep the rise and lengthen the slope

Move the centre of the slope to 80 m and change its length scale from 0.5 to 40 m. The depth stays above 3.1 m and ``\kappa\geqslant\omega_0^2/g``. The maximum bed derivative is 0.45/40, so the slope ratio stays below 0.05 everywhere.

For a single wave the prediction from [Djordjevic1978](@cite), p. 953, Eq. (2.15), is the square root of the ratio of inlet to outlet group speeds. The undamped equation conserves both the action flux ``\sum_j\lvert B_j\rvert^2`` and the momentum flux ``\sum_j\omega_j\lvert B_j\rvert^2``. The relaxation of [Ketcheson2019](@cite), p. 2853, enforces only the action-flux norm. Compute the momentum flux independently for the group using harmonics 7 to 13 in increasing frequency order. See [shoaling-sec](@manual).

A group is needed to distinguish the level of [Zeng2012](@cite), p. 633, Eq. (16), from the level with the additional pressure term.

[tut_flume-4](@example)

[Compare the views at 0 and 1.6 s to follow a crest moving through the slower group. Halfway through the 40 s record the group is over the slope. The solid curve gives the Bernoulli surface and the dotted curve the envelope modulus.](@animation:tut_shoaling)

[In the basin, the circles show the evolving beat of the carrier and the oblique pair against the linear prediction. In the separate flume experiment, the right panel subtracts the Bernoulli surface from the Zeng surface at 160 m.](@drawing:tut_flume)

Download the [beat gains](@data:tut_flume_growth) and [two gauge records](@data:tut_flume_level). The single-wave amplitude increases by about 0.61 per cent. For the modulated wave the two levels differ by up to 2.16 mm. The effect on skewness can change sign over the steep bar examined in [shoaling-limits](@manual).

## Act 5. Remove the slope

At six depths put the wavenumber back into the dispersion relation and divide the residual by the squared frequency. Then set the depth to a constant 4 m. Advance both descriptions with the same 120 steps of 0.25 m. Their final coefficients should agree bit for bit. See [inverse-dispersion](@manual) and [shoaling-sec](@manual).

[tut_flume-5](@example)

Before moving to another flume, make five decisions. First, specify the time window in seconds and gauge positions in metres. Second, choose a box and band that contain the intended sidebands and leave room for new frequencies. Third, check the local depth, slope and resonance margins along the path. Fourth, compare the conserved fluxes and repeat the propagation with shorter steps and a wider band. Finally, state which surface the gauge is meant to see and seek independent measurements before using a steep-bar prediction for extreme crests.
