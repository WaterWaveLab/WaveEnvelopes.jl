<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->
# Follow waves over a near bottom

Use the equation of waves that run one way on water of any constant depth. Learn where the strength of the interaction comes from, why it jumps when two waves become equal, and in how shallow water it can be trusted. All proofs stand in [near-bottom](@manual).

## Try three depths

A group of waves of 50 m with a carrier amplitude of 0.8 m and a peak envelope of 0.88 m runs for twenty minutes over three depths. The program prints ``\kappa d``, the strength of the interaction for equal waves and for near neighbours in units of ``\kappa^3``, and the highest amplitude at the end.

[shoal](@example)

The strength for near neighbours decides. On deep water the envelope grows to 1.70 m. Over 16 m it does so more slowly. Over 9 m the strength is negative, and the group spreads.

## Keep the equation, change two functions

The rigid bed at depth ``d`` prevents normal flow and allows motion along it. A wave ``e^{ikx}`` then rises at the mean level with the factor ``G_k = \lvert k\rvert\tanh(\lvert k\rvert d)`` times its potential, and its frequency is ``\omega_k = \sqrt{gG_k}``. The frequency of a sum of two waves stays below the sum of their frequencies, see [no-three](@manual). Thus two nonzero free waves generate bound harmonics but cannot excite a third free wave resonantly, and four waves that run one way resonate only in equal pairs. The complex canonical amplitude of mode k is bₖ, following the Hamiltonian formulation of [Zakharov1968](@cite), pp. 190–192. Its contribution to the free elevation is Re(√(2ωₖ/g) bₖ exp(ikx)) in metres. The sea obeys the same equation as on deep water,

```math
i \dot{b}_k = \omega_k b_k + \sum \Lambda(k,k_1,k_2,k_3) \overline{b_{k_1}} b_{k_2} b_{k_3}, \quad k + k_1 = k_2 + k_3. \label{eq-depth}
```

Only ``\Lambda`` is new. One process is left out. Near the bottom two waves can feed a shorter wave and a weak wave that runs back, see [echo](@manual). The unique real root must lie on the wavenumber lattice for exact resonance in a periodic box. The resonance requires the largest retained positive wavenumber to exceed twice the smallest. An initially narrow spectrum can spread. For two equal waves its magnitude reaches about 17.5 per cent of the self-interaction at ``\kappa d = 0.87``. The largest sampled ratio was about 0.0290035 across 501 values of ``\kappa d`` from 2 to 12 in steps of 0.02.

## Let two waves push the water

For each nonzero wavenumber describe the amplitude ``b_k`` as a wave with the wavenumber ``\kappa = k`` and the frequency ``\nu_w = \omega_k``, and its conjugate as one with ``-k`` and ``-\omega_k``. Two such waves with the sums ``q = \kappa_1 + \kappa_2`` and ``\nu = \nu_1 + \nu_2`` push the level and the potential with the strengths

```math
\begin{aligned}
X &= q\left(\frac{\kappa_1}{\nu_1} + \frac{\kappa_2}{\nu_2}\right) - \frac{G_q\nu}{g}, \\
Y &= -\frac{g\kappa_1\kappa_2}{\nu_1\nu_2} - \frac{\nu_1\nu_2}{g}.
\end{aligned} \label{eq-push}
```

The water answers with a bound wave of the wavenumber ``q`` and the frequency ``\nu``. Its size is proportional to ``1/(gG_q - \nu^2)``, whose denominator is nonzero for a nonzero wavenumber. In shallow water the surface calculation uses the equivalent factored denominator in [shallow-denominator](@manual) to avoid losing this small difference. For ``q = 0`` the mean level and current are fixed. The potential may change by a function of time alone, which drives no velocity.

## Let the answer do work

The bound wave of one pair does work on another pair, and half of it is the interaction, as for a spring under a load. Use the signed wavenumber and frequency of each of the four waves of ``\Lambda``. The entries are `(−k,−ωₖ)`, `(−k₁,−ωₖ₁)`, `(k₂,ωₖ₂)` and `(k₃,ωₖ₃)`. Count each of the three unordered splits into pairs ``A`` and ``B`` once. Their wavenumbers are opposite, but their frequencies need not be. The interaction is

```math
\begin{aligned}
\Lambda &= \frac{1}{8}\sqrt{\omega_k\omega_{k_1}\omega_{k_2}\omega_{k_3}} \sum_{A,B} H_{AB},\\
H_{AB} &= \left(C_A + C_B - \frac{G_q\nu_A\nu_B}{g^2} + W_{AB} + W_{BA}\right)
\end{aligned} \label{eq-strength}
```

with

```math
\begin{aligned}
C &= \frac{1}{g}\left(\kappa_2^2\frac{\nu_1}{\nu_2} + \kappa_1^2\frac{\nu_2}{\nu_1}\right), \\
W_{AB} &= \frac{gX_AX_B - G_qY_AY_B + \nu_A(X_AY_B - X_BY_A)}{2(gG_q - \nu_A^2)}.
\end{aligned} \label{eq-work}
```

A split with ``q = 0`` contributes ``C_A + C_B`` only. See [strength-theorem](@manual) for the proof. The formula also holds for waves in two horizontal directions, with scalar products of the wavenumbers. The symmetric strength of [Krasitskii1994](@cite), p. 11, Eq. (3.25), divided by its factor ``1/(4\pi^2)``, agreed with it in a calculation at 75 decimal places on sampled quartets in one and two horizontal dimensions. The calculation reconstructs the auxiliary function from Eqs. (2.13) and (2.17), see the footnote on p. 10. Call [`interaction`](@ref) to evaluate it.

## Check one wave

For four equal waves and ``\sigma = \tanh(\kappa d)`` the sum is

```math
\Lambda(\kappa,\kappa,\kappa,\kappa) = \kappa^3\frac{9 - 10\sigma^2 + 9\sigma^4}{8\sigma^3}. \label{eq-stokes}
```

A wave of the amplitude ``a`` in metres then has the frequency ``\omega(1 + \kappa^2a^2(9 - 10\sigma^2 + 9\sigma^4)/(16\sigma^4))``. This is the result of Stokes for zero mean level and zero mean current, see [Whitham1974](@cite), p. 474, Eq. (13.123), and [Craik2005](@cite), pp. 30–32, for the deep-water harmonics and shift, and [one-at-depth](@manual).

## Expect a jump

Let two waves ``\kappa`` feed their neighbours ``\kappa - m`` and ``\kappa + m``. As ``m`` tends to zero the strength does not tend to the value for equal waves. With the group speed ``c`` and ``\omega_d = \partial\omega/\partial d`` the limit is lower by

```math
\frac{g\kappa^2 + 2c\kappa\omega_d + d\,\omega_d^2}{gd - c^2}. \label{eq-jump}
```

[The strength of the interaction at finite depth. Left, two waves feed their neighbours. The curves do not end at the hollow circles, the values for equal waves. Right, both values against the depth.](@drawing:jump)

[Schematic of the forward transport in a uniform train and the return current under an isolated group. The dashed line gives the local mean surface.](@drawing:return)

The reason is a flow. A group carries water forward and presses on the level. The water returns beneath the group as a current against the waves, and the level sinks. Both slow the crests. For groups much longer than the depth see [Longuet-Higgins1962a](@cite), p. 490, Eqs. (3.24)–(3.26). For two waves with a deep carrier, the balances on p. 491 give the common denominator ``\theta gh-c_g^2`` in (3.29). The first fraction for the current misplaces ``\theta``. The final current and level are correct. With a prescribed zero mean current and level only the varying part of the intensity drives the flow. A uniform train fills the whole box and drives no such flow. In a periodic box the waves are either equal or a finite step apart, so there is nothing to choose. For waves along one line [Janssen2007a](@cite), p. 2394, Eq. (34), found the value for near neighbours, recovering the critical depth ``\kappa d \approx 1.363`` of [Whitham1967](@cite), p. 410, and [Benjamin1967a](@cite), p. 429. For the continuous plane [Gramstad2014](@cite), pp. 255 to 256, and [Pezzutto2023](@cite), pp. 7 to 8, discuss the choice. If your box has a mean current ``U`` or a mean level ``\zeta``, add ``kU + \omega_d\zeta`` to the frequency of each wave. See [jump-section](@manual).

## Know how shallow is too shallow

The bound waves must stay small against the free ones. For a single wave compute the share of the second harmonic,

```math
s = \frac{3 - \sigma^2}{4\sigma^3}\kappa a, \label{eq-share}
```

with ``a`` as half the height from trough to crest. In the single-wave tests below the relative error of the two surface rates stays below ``0.3s^2``.

[Left, a free wave of the steepness 0.15 at the depth κd = 1 and the surface with its bound waves. Right, the error of the rates of the surface against the full equations of water.](@drawing:shallow)

[stokes](@table)

The second column of the table is the steepness and the third one the share ``s``. The last two columns hold the error of the free wave alone and of the surface with its bound waves. The solver refuses a sea whose bound waves exceed 0.175 of the free ones. In shallower water take an equation for long waves.

[bottom](@notation)
