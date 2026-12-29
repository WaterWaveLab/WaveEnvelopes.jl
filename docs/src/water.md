<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->
# Convert a train to water waves

Recover the elevation in metres, the time in seconds and the propagation speed for a deep-water gravity wave.

## Choose a weak carrier

Use the default focusing cubic equation. Let κ and a be the physical carrier wavenumber and amplitude. Take `ω_c = √(gκ)`, `c_g = ω_c/(2κ)` and `ε = κa`. The model describes weak, narrow, unidirectional modulation with no current, tension or breaking.

[water](@example)

[The dashed curves give the envelope at the sampled focus. The oscillating curve is the first surface harmonic.](@drawing:packet)

After about 4.85 hours the centre has travelled 109.091 km, placing it at 1.091 km in the 2.400 km period. The deepest trough lies 49.5 m behind the highest crest and 30.5 m behind the centre.

## Reconstruct the first harmonic

For physical position X and time T evaluate the computed envelope at `x = (X − c_g T)/L₀` and `t = T/T₀`. Here `L₀ = 1/(√2 εκ)` and `T₀ = 2/(ω_c ε²)`. Wrap the position into the period. Use

```text
η ≈ a Re[conj(ψ(x,t)) exp(i(κX − ω_c T))].
```

The conjugate gives the correct nonlinear phase for this carrier convention, matching the third-order frequency shift of [Stokes1847](@cite), Article 12, after Eq. (26), reviewed in [Craik2005](@cite), p. 32, Eq. (4a), and the envelope moves at group speed `c_g`, so a group centre starting at zero reaches `X = c_g T` (modulo the 2400 m modulation period). This first-order reconstruction leaves out the phase-locked higher harmonics of the carrier that sharpen crests and flatten troughs ([Craik2005](@cite), pp. 30–32), the induced mean flow and mean-surface depression (set-down) beneath the group ([Longuet-Higgins1962a](@cite), p. 490), higher-order envelope asymmetry and breaking (which bounds steep deep-water waves near `ka ≈ 0.44`, see [Williams1981](@cite), p. 140). See [water](@manual), [Dysthe1979](@cite), pp. 106 to 109, and [Zakharov1968](@cite), pp. 192 to 193. The sideband limit agrees with [Benjamin1967a](@cite), p. 428, equation 54.

[water](@notation)

## Is the water deep enough?

The crests of a group carry water forward, and it returns beneath the group as a weak current against the waves. This current slows the crests and weakens the focusing. Compare the depth ``d`` with the carrier, ``\kappa d``, and with a modulation of ``\lvert U\rvert^2`` of length ``L_m``, ``k_m d`` where ``k_m = 2\pi/L_m``. A group much longer than the depth, ``k_m d \ll 1``, keeps about the fraction

```math
R \approx 1 - \frac{1}{\kappa d - 1/4}
```

of the focusing in deep water, within 0.006 for ``\kappa d \geqslant 2``. The manual bounds the error by interval arithmetic. For a deep carrier a shorter group loses more. The table compares a long group with the same group on deep water, after [Hasimoto1972](@cite), p. 807, Eqs. (4.6) and (4.7), who treated one horizontal dimension. For two horizontal dimensions see [Benney1969a](@cite), p. 379, Eq. (1.19), and the discussion in [Ablowitz2011](@cite), pp. 156 and 158. The last column is the rule above.

[depths](@table)

[Left, the speed of the crests, the dispersion and the focusing against the depth, divided by their values in deep water. Right, the largest modulus sampled every 0.1 time units for a disturbance of one per cent at different depths.](@drawing:depth)

Above ``\kappa d = 10`` the equation of deep water overrates the focusing of a long group by about a tenth at most. Below, give the two ratios to the library. The disturbance above runs with `CubicSchroedinger(points=127, dispersion=D/2, λ=-R)`, and another group needs its own `length`. Keep the units ``L_0`` and ``T_0`` with the frequency of deep water. With ``\sigma = \tanh(\kappa d)`` the crests then have the frequency ``\omega = \sqrt{g\kappa\sigma}``, and the group travels at ``(1 + (1 - \sigma^2)\kappa d/\sigma)\,\omega/(2\kappa)``.

Bisection of the long-group focusing coefficient gives a change of sign at ``\kappa d \approx 1.362783``. In shallower water a train is stable to long modulations along its direction, as Benjamin found, according to [Benjamin1967a](@cite), p. 429. The calculation of [Whitham1967](@cite), p. 410, gives the rounded value `1.36`. For each varying component of ``\lvert U\rvert^2`` take ``k_m`` to be the magnitude of its wavenumber, with ``0 < k_m \ll \kappa``. For a deep carrier with no free long wave and `κ tanh(kₘd) > kₘ/4`, when ``k_m d`` is one or larger that component loses its own fraction ``k_m/(\kappa\tanh(k_m d) - k_m/4)``. No single value of `λ` stands for all of them.

In [Peregrine1983](@cite), p. 41, the intensity varies at ``k_m=2K``. Differentiating the square of (A.5) in (A.2c) gives a negative sine. With the phase of (A.6), the fraction for ``B`` in (A.7) therefore needs a leading minus sign. Its denominator is correct. The proof and the formulas for any depth stand in [deep-enough](@manual).

## Check the range

Recheck local steepness and bandwidth at the focus. The shortest resolved modulations can leave the narrow band long before the numerical solution fails. See [limits](@manual) for quantitative checks.
