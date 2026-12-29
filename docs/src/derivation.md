<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->
# Derive the equation of waves that run one way

Follow the steps from the motion of deep water to one short equation for long and short waves that run in the same direction. The steps show which waves are left out, and why the products in the equation must be projected. All proofs stand in [derivation](@manual).

## Write the energy

Let ``\eta`` be the elevation of the surface and ``\Psi`` the velocity potential on it, which form the canonical variables of [Zakharov1968](@cite), p. 190, Eq. (1.6). The energy per unit length, divided by the density, drives both. For small waves its first three parts are

```math
\begin{aligned}
H_2 &= \frac{1}{2}\langle \Psi w + g\eta^2 \rangle, \\
H_3 &= \frac{1}{2}\langle \eta(\Psi_x^2 - w^2) \rangle, \\
H_4 &= \frac{1}{2}\langle (\eta w)\hat{k}(\eta w) + \eta^2 w \Psi_{xx} \rangle.
\end{aligned} \label{eq-parts}
```

Angle brackets are the mean over the period. The operator ``\hat{k}`` multiplies the wave ``e^{ikx}`` by ``\lvert k \rvert``, and ``w = \hat{k}\Psi`` is the upward velocity to first order. See [expansion](@manual).

## Remove the cubic part

Two nonzero free waves on deep water generate bound harmonics but cannot excite a third free wave resonantly. The expansion is in the common amplitude of smooth periodic data at fixed mean and fixed potential gauge. A change of variables takes it away. Turn the phase of every wave by a quarter of a period to get the conjugate field of the surface. One unit of the flow of Burgers' equation, run backwards, moves each value of this field by its own height. The crests of the surface become narrow and its troughs flat. For one wave these are the harmonics of [Stokes1847](@cite), Article 12, Eq. (27), reviewed in [Craik2005](@cite), pp. 30–32, Eqs. (4a)–(4b). See [burgers](@manual) and [Craig2016a](@cite), Theorem 3.9, who found this form of the change.

[Left, the conjugate field of a wave of steepness 0.3 before and after the change of variables. Right, the surface that belongs to it.](@drawing:steepening)

One wave checks the quartic energy in [left-terms](@manual). For ``\eta=\Psi=\cos x`` on a period ``2\pi``, its integral after the change is ``-\pi/4`` by Theorem 4.1 of [Craig2016a](@cite). In the edition published online on 9 May 2016, the Fourier sum in Theorem 4.2 gives twice that value. The manual traces the factor to the expansion before Section 2.2.

## Keep the waves that run one way

The quartic part that is left joins four waves by the smallest of their wavenumbers, see [left-over](@manual). Give each wave the complex amplitude ``b_k`` with ``\lvert b_k \rvert^2 = g a^2/(2\omega_k)``, where ``a`` is its amplitude in metres and ``\omega_k = \sqrt{g\lvert k\rvert}``. Mixed directions can resonate. The pairs `(9, −1)` and `(4, 4)` have equal sums of wavenumbers and equal sums of frequencies. Their coupling vanishes on deep water, as shown in [Dyachenko1994](@cite), p. 147, Eq. (15). The surviving terms with one left-going amplitude have three frequencies against one and cannot resonate. The change in [opposite](@manual) removes these terms. For waves to the right alone

```math
i \dot{b}_k = \omega_k b_k + \sum \Lambda(k,k_1,k_2,k_3) \overline{b_{k_1}} b_{k_2} b_{k_3}, \quad k + k_1 = k_2 + k_3, \label{eq-sum}
```

and all four wavenumbers are positive.

## Choose the interaction

Four waves to the right resonate only if the two pairs are equal. On a fixed finite positive band let a real replacement kernel have the same symmetries within and between pairs and agree there on resonance. If its difference from ``\Lambda`` divided by `(k₂−k)(k₃−k)` stays bounded off resonance, a canonical change gives the new equation through cubic order in the force, see [choice](@manual). Higher powers can distinguish the evolutions. Three choices are in use.

[Left, three strengths of the interaction when two equal waves feed two others. Right, the frequency left over.](@drawing:interaction)

Two of them turn the sum into products of fields. With ``b = \sum b_k e^{ikx}`` the compact equation is

```math
\begin{aligned}
i b_t = \omega(\hat{k}) b &+ \frac{i}{4} P^{+} (\overline{b}(b_x^2)_x - (\overline{b_x}(b^2)_x)_x) \\
&- \frac{1}{2} P^{+} (b \hat{k}\lvert b_x \rvert^2 - (b_x \hat{k}\lvert b \rvert^2)_x).
\end{aligned} \label{eq-compact}
```

The super compact equation for the waves ``\chi_k = \sqrt{k} b_k`` is shorter,

```math
\chi_t + i\omega(\hat{k})\chi = \partial_x P^{+} (i \lvert \chi \rvert^2 \chi_x + \chi \hat{k}\lvert \chi \rvert^2). \label{eq-super}
```

See [equations-in-space](@manual) for both, with their energies.

## Project every product

The operator ``P^{+}`` keeps the waves with ``k > 0`` and removes all others. It belongs to the equation, because the energy is a function of the amplitudes with ``k > 0`` alone. The products create other waves too. For ``b = e^{ix} + e^{3ix}`` with ``k = 1`` as the unit, the compact form contains ``-3e^{-ix}``. A program without the projection sends this wave to the left at once, and it takes its action from the sea. On a grid the projection is exact without aliasing on ``2J - 1`` points for ``J`` waves, once the squares are differentiated by the product rule, adapting the pseudospectral zero-padding analysis of [Canuto2006](@cite), pp. 134–135, see [projection](@manual).

## Return to the surface

The amplitudes give the free waves. The bound waves follow from the characteristics of Burgers' equation. Let ``F`` and ``G`` be the conjugate fields of the free waves, with the wave ``e^{iky}`` turned by a quarter of a period. Take smooth periodic data with `Fᵧ < 1` everywhere so that `x = y − F(y)` is invertible. For ``k > 0`` the Fourier coefficients of the elevation and of the potential at the surface are

```math
\eta_k = \frac{1}{k}\langle e^{-ik(y - F(y))} \rangle, \quad \Psi_k = \frac{1}{k}\langle G_y e^{-ik(y - F(y))} \rangle. \label{eq-along}
```

See [whole-sum](@manual). The calls [`surface_elevation`](@ref) and [`surface_potential`](@ref) evaluate these sums. With both fields [`coefficients`](@ref) goes the other way and removes the bound waves from a measured surface.

[return](@example)

How close is this surface to the water? The table takes a random sea with the Pierson and Moskowitz shape in [Hasselmann1973](@cite), p. 32, Eq. (2.4.2), without peak enhancement. With `r = k/κ` the deep-water relation `f/fₚ = √r` turns the cutoff into `exp(−1.25/r²)`. The tail `f⁻⁵ df/dk` varies as `k⁻³`, also obtained by multiplying the two-dimensional `k⁻⁴` density by the radial factor `k`, see [Phillips1958](@cite), p. 430, Eqs. (5)–(6). The table compares the rates of the elevation and the potential with those of the full equations. The authors of [Dyachenko1996a](@cite) give the deep-water equations in conformal coordinates on pp. 76–77, Eqs. (4.5)–(4.10). The first column is the root mean square of the slope. The next four give the relative error on deep water for the free waves alone, with two and three terms of the series of Lagrange and with the whole sum. The last two belong to finite depth.

[surface](@table)

At a fixed positive carrier the two omitted cubic changes need different estimates. For a band of width `h`, the correction for one left-going amplitude and the change to the super compact kernel are of order `h²`. The change to the compact kernel can be of order `h` after division by the detuning.

## Compare with the papers

The compact equation was introduced in [Dyachenko2011](@cite), whose Eqs. (15) and (16) on p. 704 carry half of the nonlinear terms and no projection. The missing factor was restored in [Dyachenko2013a](@cite), p. 3206, footnote 2 and Eq. (3). The projected equation follows on p. 3207, Eqs. (4)–(7). Read `dk` for `dx` in the inverse Fourier integral below Eq. (5). The super compact form was derived in [Dyachenko2017](@cite), pp. 668 to 669, Eqs. (4.3) to (4.14). A program that follows the first paper gives a train half the frequency shift of Stokes. See [printed](@manual) for the details.

[derivation](@notation)
