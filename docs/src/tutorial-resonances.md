<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->
# Tutorial 4. Wind, viscosity and quadratic resonances

Identify the cause of a spectral shift and decide whether a short wave needs a free second harmonic or an evolving long elevation.

Run the five acts in order in one Julia session with `WaveEnvelopes`, `LinearAlgebra` and `WaterWaveBase`. The wind and pulse examples use scaled parameters to separate the effects. The Wilton calculation uses fresh water with standard gravity. Keep these choices separate when interpreting wavelengths and velocities.

## Act 1. Predict a downshift from the budget

Take three initially occupied spectral lines around 1 rad/m with gravity 1 m/s². Use a kinematic viscosity of 0.002 m²/s to make the shift measurable over 40 seconds. The pressure law of [Manna2014](@cite), Eq. (1), supplies wind input only where the chosen wind outruns the phase. The input in [`ViscousWindDysthe`](@ref) uses prescribed sheltering. See [KHARIF2010](@cite), pp. 140–143, and [Onorato2012](@cite), p. 3058, for the wind and amplitude conventions.

The damping in [Segur2005](@cite), pp. 231–233, Eqs. (2.1)–(2.11b), weakens the train. The selective damping in [Carter2016](@cite), Eq. (7), also changes its spectral mean. Take two short advances, use their difference quotients to cancel the leading time error, and compare both the action rate and the centred moment rate with [`budget`](@ref). The moment identity and its sign are proved in [viscous-wind](@manual).

[tut_resonances-1](@example)

[The same three spectral lines face two winds. At 0.7 m/s the shorter waves decay faster. At 6 m/s they grow faster. The rates at right give wind input minus viscous loss for each amplitude.](@drawing:tut_wind)

With wind at 0.7 m/s the mean wavenumber drops by about 0.00196 rad/m. At 6 m/s wind input reverses the net shift. The viscous part still favours the longer waves. The change measured at 40 s gives no evidence by itself that either shift is permanent.

## Act 2. Predict how much of the fundamental will return

First set tension to zero in [`CapillaryGravityNLS`](@ref). Use a quartet with two nonzero differences in [`Dysthe`](@ref) so that the induced current is present. The factor one quarter in [djordjevic-correction](@manual) makes the cubic strength agree with [Hasimoto1972](@cite), p. 807, Eq. (4.7). Restore tension at depth 2 m to see how sensitively this coefficient changes.

Now switch to fresh water. The call [`wilton_wavenumber`](@ref) locates the carrier for which the second harmonic is free. At that carrier start the two waves in phase at ``a`` and ``a/\sqrt{40}``. The reduction of [McGoldrick1970](@cite), pp. 195–198, in [wilton-ripples](@manual) predicts a minimum fundamental intensity of ``a^2/4`` when the second reaches ``2a^2/5``. The elliptic parameter is 5/8. Compute the complete integral by averaging its periodic integrand, then advance each half-cycle in 256 steps.

[tut_resonances-2](@example)

[The mean wavenumber shifts in opposite directions over 40 s. The separate Wilton calculation follows one intensity cycle in a frame moving at the linear phase speed. The bars show the fundamental intensity and twice the second harmonic intensity. Both return to their initial heights while the crests shift.](@animation:tut_exchange)

The wavelength is 2.42103 cm and one intensity cycle takes 3.30554 seconds. This periodic exchange requires nondegenerate turning points. Starting with zero second harmonic gives an infinite return time. Even with a finite period the return of intensity need not restore the original complex phases. The Manley–Rowe sum, momentum and Hamiltonian stay fixed within the stated tolerance.

## Act 3. Make the scalar equation fail in two ways

Attempt to eliminate the second harmonic at exact matching. The denominator in its amplitude vanishes. Then fix the short wavenumber at 1 rad/m, depth at 2 m and gravity at 1 m/s². Let ``s=\tanh(2)``, ``h=2\mathrm{sech}^2(2)`` and ``T=\sigma/\rho`` in these units. The group speed equals the long-wave speed when

```math
\left(s+h+(3s+h)T\right)^2=8s(1+T). \label{eq-tut4-match}
```

The slope ``h`` is twice the factor ``r`` in [capillary-gravity](@manual). Use the positive root. This time the denominator of the mean flow vanishes. The two failures of the cubic reduction in [Djordjevic1977](@cite), pp. 705–707, lead to different choices in [capillary-gravity](@manual).

[tut_resonances-3](@example)

## Act 4. Keep the missing wave

Choose [`WiltonRipple`](@ref) for the frequency match. At a depth of 1 cm recompute the resonant wavenumber and the weight in the Manley–Rowe sum. For a speed match choose [`LongShortResonance`](@ref) and keep the second field real. The pair has the form of [Yajima1976](@cite) given in [Ablowitz1981](@cite), p. 97, with relative transport as in [Benney1977](@cite), pp. 88–90. Compute the drive from both mass flux and pressure. The Stokes contribution ``kJ/2`` is missing in [Djordjevic1977](@cite), p. 711, Eqs. (4.10) and (4.13). The calculation in [long-short-transport](@manual) also checks the drive against the pole of the scalar cubic.

Set ``v=\sqrt{gd}-c`` and choose ``V=2\alpha q<0`` at exact matching. The bright pulse of [long-short](@manual) has shape ``f=\mathrm{sech}(b(x-Vt))`` and a depression proportional to ``-f^2``. Compare both profiles after ten seconds on 287 retained modes. The complex comparison includes the short-wave phase. Monitor short action, mean long elevation, total momentum and energy as well.

[tut_resonances-4](@example)

[At left the two wind speeds give opposite shifts in mean wavenumber. At right the short modulus peaks at 7.77 mm above the centre of the long depression after ten seconds. The view covers the central 160 m about the moving peak. Both amplitudes use the same millimetre scale.](@drawing:tut_resonances)

For this matched pair the predicted peak is 7.7735 mm. The [mean shifts](@data:tut_resonances_wind) and the [full pulse profiles](@data:tut_resonances_pulse) include the unscaled values in rad/m and metres respectively. The exact pulse is defined on the line. Its tails must be small at the two ends of the periodic interval.

## Act 5. Stop the pulse in the group frame

For a decaying pair the integrated long equation gives ``(v-V)L=-\mu\lvert A\rvert^2``. At exact matching, setting the pulse speed to zero would force the short wave to vanish. Lower the tension ratio to 0.88 in the scaled example. The resulting positive mismatch admits a stationary bright pulse over a depression. Compare it with the travelling pair of the previous act.

[tut_resonances-5](@example)

Both relative profile errors stay below two parts per billion. The stationary case needs a mismatch of about 0.01227 m/s. At exact matching the moving pulse travels at about −0.00920 m/s relative to the group.

Before using measured data, make five choices. First, fix the fluid density, tension and gravity in consistent units. Second, compare the wind speed with the phase speed of each occupied mode. Third, distinguish the action loss from the change of its spectral mean. Fourth, evaluate both resonance gaps and retain the appropriate second field. Finally, choose the frame and pulse speed together, then compare the resolved profiles as well as the invariants.
