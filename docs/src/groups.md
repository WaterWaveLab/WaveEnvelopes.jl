<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->
# Follow a group of nearly equal waves

Use the equation of Dysthe for swell and other groups whose waves have nearly one length. The Hamiltonian form conserves energy. The default warns for κd < 1 and refuses κd < 0.5. All proofs stand in [nearly-equal](@manual).

## See the front grow steep

A group of waves of 50 m runs for a hundred periods on deep water. The program prints the highest amplitude and how far the highest wave has run ahead of the group speed.

[swell](@example)

[The same group in the full equations of water and in the two envelope equations. The dashed grey curve is the start.](@drawing:front)

On modes 1 to 79 the free amplitude starts at 0.80 m and reaches 1.52 m in the water, 1.54 m with Dysthe and 1.84 m with Schrödinger. The first two maxima lie 85 m ahead of the linear group position. The third stays at the centre.

## Replace the strength by a few numbers

The strength ``\Lambda`` of the [interaction](bottom.md) is needed near one wavenumber only. Let ``\kappa`` be the carrier, ``c`` its group speed, ``\omega_d = \partial\omega/\partial d`` and ``S(\kappa)`` the strength of a wave with itself. For a difference ``m \neq 0`` of two wavenumbers put

```math
P(m,\kappa) = -\frac{g\kappa^2 + 2c\kappa\omega_d + D\omega_d^2}{2(gD - c^2)}, \quad D = \frac{\tanh(\lvert m\rvert d)}{\lvert m\rvert}, \label{eq-flow}
```

and ``P(0,\kappa) = 0``. The length ``D`` is the depth that a flow of the wavenumber ``m`` fills. On deep water ``S = \kappa^3`` and, to first order in `|m|/κ`, ``P = -\kappa^2\lvert m\rvert/2``. The full expression above has the extra denominator `1 − |m|/(4κ)` in that limit. Let four waves satisfy `k + k₁ = k₂ + k₃` and lie within the fraction ``\delta`` of ``\kappa``, and let ``K`` be their mean. Then

```math
\Lambda = S(K) + P(k - k_2,K) + P(k - k_3,K) + O(\delta^2), \label{eq-narrow}
```

see [narrow-theorem](@manual). The first number is the wave itself, and the two others are the flow that a group drives in the water beneath.

## Write one equation for the envelope

Collect the amplitudes in ``B = \sum b_k e^{i(k-\kappa)x}``. On deep water they obey

```math
B_t + i\omega(\kappa - i\partial_x)B + i\kappa^3\lvert B\rvert^2 B + 3\kappa^2\lvert B\rvert^2 B_x - i\kappa^2 B\lvert\partial_x\rvert\lvert B\rvert^2 = 0. \label{eq-dysthe}
```

At finite depth check that gD exceeds c² even at the largest difference of retained wavenumbers. The pole at equality comes from replacing the difference of two frequencies by the group speed times the difference of the wavenumbers. The exact denominator for two distinct positive wavenumbers stays positive in Zakharov's equation. Passing the test does not guarantee accuracy near the pole. If the band is too wide, use fewer modes or compare with Zakharov. The finite-depth equation and its energy stand in [group-theorem](@manual). Action, momentum and energy are conserved, and [`conserved_quantities`](@ref) returns them. The fourth-order envelope terms were derived in [Dysthe1979](@cite), pp. 107–109, and cast into Hamiltonian form at arbitrary depth in [Gramstad2011](@cite), p. 417, Eqs. (4.11) and (4.12), while the exact linear frequency follows [Trulsen2000](@cite), p. 2433, Eqs. (12) and (13). See [Stiassnie1984a](@cite), p. 432, Eqs. (3)–(9), for the expansion about a carrier on deep water.

With `order=3` the long group uses the limit ``P_0`` of ``P(m,\kappa)`` as ``m`` tends to zero, reducing on the line to the finite-depth Schrödinger equation of [Hasimoto1972](@cite), p. 807, Eqs. (4.6) and (4.7). This replacement applies only to nonzero differences. The flow therefore acts on ``\lvert B\rvert^2`` minus its mean over the period. A uniform train keeps the strength ``S``. An isolated group on the line has strength ``S + 2P_0``. See [group-equation-section](@manual) for the phase of a periodic group.

## Know what each term does

The term with ``B_x`` carries the high part of a group ahead of its ends by the fraction ``3(\kappa a)^2`` of the way. For the steepness 0.1 this makes 75 m in 2500 m, and a little more when the group grows on the way.

The last term is the flow. The waves carry water forward, and it returns beneath them. At finite depth the level sinks too. Write `Nₘ = (|B|²)ₘ`. At each nonzero wavenumber `m` the level and the surface current are the intensity coefficient times the following multipliers. Set both mean responses to zero in the periodic box.

```math
\begin{aligned}
\zeta_m &= \zeta_1 N_m, & \zeta_1 &= -\frac{c\kappa + D\omega_d}{gD - c^2},\\
U_m &= U_1 N_m, & U_1 &= -\frac{g\kappa + c\omega_d}{gD - c^2}.
\end{aligned} \label{eq-level}
```

[Beneath a group over 16 m of water. Top, the surface. Left, the mean level. Right, the phase of the first harmonic of the surface against the free waves. The dashed curves are formulas.](@drawing:beneath)

The level sinks by little more than one per cent of the amplitude. And yet, at this depth of a third of a wavelength, level and current take away more than half of the strength ``S``. See [what-terms-do](@manual).

## Predict the growth of neighbours

Use the unforced Hamiltonian form of Dysthe's equation at fourth order with exact dispersion. The pair of weak neighbours ``\kappa \pm q`` of a uniform wave of amplitude ``a`` has a growing direction for ``0 < q < \kappa`` and ``E < 2N`` at the rate

```math
\sqrt{E(2N - E)}, \quad E = \omega_{\kappa} - \frac{\omega_{\kappa+q} + \omega_{\kappa-q}}{2}, \quad N = \frac{g a^2}{2\omega}(S + 2P(q,\kappa)). \label{eq-growth}
```

For ``E \geqslant 2N`` there is no exponential growth. At `E = 2N > 0` a perturbation can still grow linearly. Inside the unstable band a perturbation in the other eigendirection decays. On deep water ``N = \omega\kappa^2a^2(1 - q/\kappa)/2``. The return flow reduces the range of growing neighbours. For `form=:elevation` on deep water subtract ``(\omega\kappa q a^2/4)^2`` from the squared rate and set negative results to zero before taking the square root. See [neighbours-grow](@manual) and [gauge](@manual). Call [`sideband_growth`](@ref) for any of the equations.

[The growth rate of two neighbours of a wave with the steepness 0.1 against their separation. The marks were measured in the full equations of water.](@drawing:sidebands)

The plot shows measured points for `0 < q/κ ⩽ 0.4` and places rates below `2 × 10⁻⁵` at zero. Ten of the sixteen marks meet this condition. Their measured magnitudes are all below `5 × 10⁻⁸`.

## Compare with a gauge

A gauge gives the amplitude ``A`` of the elevation. Its equation ([Trulsen2000](@cite), p. 2434, Eqs. (19)–(22)) has the extra term ``\omega\kappa A^2\overline{A_x}/4``, because the factor from ``b_k`` to metres depends on ``k``. Choose it with `form=:elevation`. In the literature for the potential this term has the opposite sign, as shown in [Hogan1985](@cite), pp. 364 and 371–372, and noted in [Shemer2008a](@cite), p. 932, so check which amplitude a paper uses.

At finite depth measure the phase of the first harmonic against that of the free waves. Take a long group with `|m|d ≪ 1`, no free long wave and steepness of the same order `δ` as the relative bandwidth. In carrier units assume `|B|² = δ² n₀(δx)` with a uniformly bounded primitive of the centred slow profile. To first relative order in `δ`, before band projection, the flow adds a small angle ``\theta`` along the group,

```math
\theta_x = -\zeta_1U_1(\lvert B\rvert^2 - \langle\lvert B\rvert^2\rangle), \label{eq-turning}
```

with ``D = d``. Choose the phase with zero mean on a periodic interval. For an isolated group omit the mean and fix the phase to vanish far to the left. The call [`surface_elevation`](@ref) includes it. Allow for it when you compare amplitudes from two sources. The coefficients of [Gandzha2014](@cite), p. 1205, follow [Sedletsky2003](@cite), p. 190, Eqs. (67)–(68), and [Brinch-Nielsen1986](@cite), p. 459, Eqs. (3.3)–(3.4), for the elevation, with the adjustment discussed in [Slunyaev2005](@cite), p. 930. See [gauge](@manual) for short forms and the correction.

## Start a group that keeps its shape

The call [`breather`](@ref) finds a group that keeps its form in its own equation using the stabilisation of [Petviashvili1976](@cite), p. 258, Eqs. (10)–(12), originally for a quadratic nonlinearity. The cubic iteration with exponent `3/2` is analysed in [Pelinovsky2004](@cite), pp. 1111–1112 and 1116, Eqs. (1.8)–(1.9) and Theorem 2.8, and [Lakoba2007](@cite), pp. 1668–1669. The linear denominators and normalising ratio must remain finite and positive. The input `steepness=ε` sets the fractional frequency shift `ε²/4` at the carrier, matching the deep-water Schrödinger soliton of [Peregrine1983](@cite), p. 24, Eq. (5.2). Long-lived packets of this type have been studied numerically in [Dyachenko2008](@cite), Section 5, and in wave-tank experiments in [Slunyaev2013b](@cite), pp. 067105-12 to 067105-13. Measure the peak steepness of the resulting packet `b` with [`steepness`](@ref) as `steepness(p, b.a)`. The two numbers can differ. If only a uniform train is resolved, the iteration throws an `ArgumentError`. Try a longer period with more modes at the same bandwidth, or deeper water. See [steady-groups](@manual) for the test on the remaining modes.

[Two groups with the same input ε of 0.15 before and after a hundred periods in the water. Left, the soliton of Schrödinger. Right, the group of Dysthe.](@drawing:steady)

[steady](@table)

Each initial packet uses modes 1 to 79. The water can generate shorter waves, so we recover modes 1 to 160 at the end. The change is the difference between the initial and final envelope moduli relative to the initial norm, at the best position. The last column gives the excess speed relative to the carrier group speed.

## Mind two misprints

In [Dysthe1979](@cite), p. 109, Eq. (2.19), the term ``+i\lvert A\rvert^2A_x/2`` on the right must be ``-i\lvert A\rvert^2A_x/2``. In the line below Eq. (2.17) the number ``3ik^3`` must be ``8ik^3``. The sign correction is due to [Janssen1983](@cite), p. 2, below Eq. (1). The linearisation on p. 110 of Dysthe already uses this sign. See [printed-dysthe](@manual).

[groups](@notation)
