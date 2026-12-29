<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->
# Tutorial 3. Crossing seas, shear and opposing currents

Decide whether a change in wave height comes from unstable sidebands, vertical shear or the slowing of a wave train by a current.

Run the five acts in order in one Julia session. Use `WaveEnvelopes`, `LinearAlgebra` and `WaterWaveBase`. The scaled examples take gravity as 1 m/s² and the carrier wavenumber in still water as 1 rad/m. The observed frequency of the gauge record is 1 rad/s. Keep the distinction between spatial and temporal records in mind when replacing these values.

## Act 1. Predict two angles and measure a growth rate

Begin with the two projections in [crossing-seas](@manual). Write ``\phi=\theta/2`` for the half-angle. The dimensionless quadratic dispersion along the bisector is ``2-3\cos^2\phi``. It vanishes at 35.264°. The coupling in [Onorato2010](@cite), pp. 48 and 50, and [Gramstad2011a](@cite), p. 062102-8, vanishes later, at 46.017°. At 40° both are positive. The argument `angle` of [`CrossingSeas`](@ref) is twice the angle being swept.

At a full angle of 60° seed the most unstable eigenvector of the cubic system in [crossing-stability](@manual). A single upper neighbour would also excite other branches. Following the norm of all four neighbours gives an independent measurement of the exponential rate over 20 seconds. Then change only the vertical shear in [`VorticityEnvelope`](@ref). Comparing the analytical curvature with a high-precision second difference of the intrinsic frequency fixes the sign convention of [Thomas2012](@cite), Eqs. (37) and (48). See [vorticity-shear](@manual).

[tut_ocean-1](@example)

[The plan view shows the two carriers of amplitudes 12 and 8 cm before adding the disturbance. Their full angle of 60° corresponds to 30° on the right. As the angle increases, dispersion changes sign before coupling does.](@drawing:tut_crossing)

The predicted and observed rates for the two trains are both 0.002429161 per second to the printed precision. With height positive upwards and zero surface current, positive shear produces an opposing velocity below the surface. The negative shear of −1.2 per second removes growth of this particular sideband.

## Act 2. Carry a record to the next gauge

Give [`CurrentEnvelope`](@ref) a period in seconds for the collinear problem of [Hjelmervik2009](@cite), pp. 269–271. Start with the complex elevation envelope after removing the carrier ``e^{-it}``. A 1 cm carrier alone would enter as `coefficients(p, 0.01)`. A real function is also read as an envelope. The current model cannot read a raw trace with `signal=:real`. The modulated inlet below must recover a peak of 0.066 m. Its neighbours have temporal offsets of ±0.1 rad/s, whereas the crossing disturbance in Act 1 had a spatial offset of 0.1 rad/m.

The opposing speed approaches 0.15 m/s. Use [`current_carrier`](@ref) to find the group speed ``V`` and the flux factor ``F=V/w`` for intrinsic frequency ``w``. The scaling of [Ruban2011a](@cite), Eqs. (1)–(6), predicts

```math
\frac{\sqrt{\langle\lvert A(x)\rvert^2\rangle}}{\sqrt{\langle\lvert A(0)\rvert^2\rangle}}
=\sqrt{\frac{F(0)}{F(x)}}. \label{eq-tut3-amplification}
```

Use `fetch=x` at the actual station in metres when reading the envelope and its action. Measuring the norm of the stored coefficients alone would conceal amplification. For comparison, give two lengths in metres and follow a lateral jet in time. The same transverse phase modulation is present in both jet calculations. The extra term of [Hjelmervik2009a](@cite), pp. 29–30, Eq. (148), couples this phase to the velocity gradient. See [current-fetch](@manual) and [lateral-jet](@manual).

[tut_ocean-2](@example)

[At left the growth of the sideband at 0.1 rad/m disappears under sufficiently negative vertical shear for amplitude 0.1 m. At right the Doppler approximation keeps the action fixed. The full jet gives a small decrease followed by partial recovery.](@drawing:tut_ocean)

The root mean square amplitude increases by a factor of 1.540449 in 50 m while the flux stays fixed to roundoff. The full jet changes the action by about −0.0492 per cent in four seconds. The [shear curve](@data:tut_ocean_shear) and [jet histories](@data:tut_ocean_jet) give the values behind the two panels.

## Act 3. Find the end of the forward branch

On deep water blocking occurs at ``U=-g/(4\omega)``, here −0.25 m/s. The linear current reaches that value at 50 m. The forward carrier ceases to exist, so even `regime_check=:off` stops there. The two further examples cross the default limits on relative depth and combined steepness. Each train alone has steepness 0.2, yet their sum can reach 0.4. See [current-fetch](@manual) and [crossing-seas](@manual).

[tut_ocean-3](@example)

[The markers follow the gauge downstream. Only the bounded current carries the record shown at right, from 20 to 50 s of gauge time. For the linear current the square at 50 m marks the limiting speed of zero.](@animation:tut_blocking)

## Act 4. Recover a forward solution in successive reaches

Return to the bounded opposing velocity. Advance five reaches of 10 m using absolute endpoints. The final complex state should agree with a single passage of 50 m, including its phase. Starting each reach at zero would repeatedly apply the inlet current.

The fourth-order system of [Gramstad2011a](@cite), pp. 062102-3 to 5, presumes deep water. Try it at depth 2 m to expose that restriction. Compare the two deep-water orders, then use the cubic directional flow of [crossing-depth](@manual) at finite depth. Monitor both individual actions, their sum, the momentum and the Hamiltonian for 20 seconds.

[tut_ocean-4](@example)

The largest relative change stays below one part in a trillion in all three cases. These balances measure the accuracy of the time advance for each chosen model. They cannot extend the fourth-order coefficients to the bed.

## Act 5. Reach exact opposition

The two coefficients multiplying the carrier directions in the fourth-order equation have separate poles. Their vector sum has a finite one-sided limit, proved in [crossing-seas](@manual). Approach the limit in the plane with the bisector fixed. At exact opposition return to the common line for the cubic and fourth-order growth measurements. This change of axis matters because a disturbance on the old bisector would now be transverse.

[tut_ocean-5](@example)

The limiting derivative vector in these units is ``(1/4,-3/4)``. On the common line the rate falls from 0.004047248 per second in the cubic equation to 0.003739181 per second at fourth order. Both predictions agree with the measured growth to nine decimal places.

Before applying the calculation to another sea, check five things. First, convert the full crossing angle to radians and choose the intended observation line. Second, separate the two narrow bands and bound their combined steepness. Third, state the vertical sign and distinguish surface speed from shear. Fourth, verify positive group velocity at every gauge and carry the flux scaling between them. Finally, choose a depth and jet approximation with the required invariants, then refine the step and compare the observable itself.
