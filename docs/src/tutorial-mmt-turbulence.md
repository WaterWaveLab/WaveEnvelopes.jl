<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->
# Tutorial 5. Random seas, forced balances, and wave-turbulence cascades

Can a random sea lose as much action as it receives and still send too little to the unforced waves? In this experiment the coarsest step balances the totals to within two per cent but misses about half the loss outside the driven band.

Run the five parts in order in one fresh Julia session. All quantities are dimensionless. The examples use `WaveEnvelopes` and the Julia standard libraries `Random` and `LinearAlgebra`. The figures use Julia 1.13.6. Random draws can change with the Julia version.

## Predict the action and reverse the sea

Use [`MajdaMcLaughlinTabak`](@ref) on a periodic interval of length ``2\pi`` with 31 modes, frequency ``\sqrt{\lvert k\rvert}`` and a local cubic interaction. The equation and invariants follow [Majda1997](@cite), pp. 11–12. The two signs follow [Zakharov2001](@cite), pp. 575–576. Start with `λ = +1` and no forcing.

Give the four signed modes `±2, ±3` action `0.01` each. The total is `0.04` and opposite momenta cancel. With `gaussian=false`, [`random_sea`](@ref) draws only phases. With `gaussian=true`, the powers are independent exponentials and `0.04` is the expected total. Compare the random sea of [Longuet-Higgins1957](@cite), pp. 322–323, with the distinction between random phases and random amplitudes in [Nazarenko2011](@cite), pp. 58–59, and [draw](@manual).

[tut_mmt_turbulence-1](@example)

The wave must move on the first leg. The exact reversal [`reverse_flow!`](@ref) conjugates the physical field. Advancing twice with a reversal after each leg tests the numerical return alongside the three invariants in [grid](@manual). The unforced default uses the generalised integrating factor of [Krogstad2005](@cite), p. 81.

## Feed four modes from rest

Apply growth `0.025` and independent noise of amplitude `0.06` only in the same four modes. Give every mode an amplitude loss ``\gamma_k=0.25+(k/13)^4``. The fourth power removes short waves rapidly. The gain and loss follow the form of [Majda1997](@cite), p. 16, equation (2.11). We add noise separately.

At rest growth acts on zero. Each noisy mode contributes ``\sigma^2`` to the mean action rate and ``\sqrt{\lvert k\rvert}\sigma^2`` to the mean energy rate. Thus the first rate is `4 × 0.06² = 0.0144`. The call [`budget`](@ref) returns conditional mean rates by the Itô formula of [Gardiner2004](@cite), pp. 83–84 and 96. See [drift](@manual) for the complex noise convention.

[tut_mmt_turbulence-2](@example)

The noisy default `LawsonDP54()` combines the integrating factor of [Lawson1967](@cite), pp. 372–373, and the pair of [Dormand1980](@cite), p. 23, Table 2. Supply a fixed positive step. The positive mean of [`transfer`](@ref) over `|k| ⩾ 13` measures action entering the short waves through interaction alone. See [direction](@manual).

## Catch two misleading averages

Compute the outer loss by summing ``2\gamma_k\lvert a_k\rvert^2`` over every unforced mode, including long waves. At stationarity the mean input balances total loss. That equality leaves the division of loss among modes undetermined.

Use seeds 1 to 64 and keep observations four time units apart at every step size. Give the two endpoints of each window half weight. Compute the mean on each path before estimating the standard error across paths. Reusing a seed with a different step does not reproduce the same noise history.

[tut_mmt_turbulence-3](@example)

Halving the step from four to two nearly doubles the outer loss. Even at step two, averaging from rest to time four gives only about a tenth of the late value. The first estimate uses just the two endpoints during filling.

[The pale lines show rates on one path at step one quarter. Bold lines show cumulative means, with outer loss magnified 500 times at left. At right the squares compare total loss with input from time 20 to 180. The diamonds divide outer loss by its finest estimate. Bars show one standard error in the numerator. The paired symbols are offset for clarity.](@drawing:tut_mmt_balance)

## Halve the step and move the window

Compare times 20 to 100 with 100 to 180. The residual is the change in action per unit time minus mean net input. Keeping the change accounts for action stored during filling. See [residual](@manual) for the uncertainty estimate. Use the late mean input to scale both residuals.

Then turn off the interaction and growth. Give all 8191 independent modes the same noise and decay. Rotation leaves power unchanged, so the Ornstein–Uhlenbeck variance from rest is `σ²(1 − exp(−2νt))/(2ν)` by [Gardiner2004](@cite), pp. 106–107, equations (4.4.22) and (4.4.29). Each power is exponential. The standard error of their mean is the exact power divided by `√8191`.

[tut_mmt_turbulence-4](@example)

The two finest outer losses agree within the chosen fifteen per cent tolerance. The coarse discrepancy exceeds three times the sum of the two standard errors. For a tighter decision, add independent starts, lengthen the windows and repeat with closer observations.

## Change only the sign in a stronger sea

Raise the noise to `0.2` for both signs and use seed 2 with step `1/16` in each run. Compare the focusing case `λ = −1` with the defocusing case `λ = +1`. Evaluate the same Fourier sum on four times as many points to locate narrow peaks. Omit the repeated endpoint from spatial means.

[tut_mmt_turbulence-5](@example)

[The focusing sea starts at rest. The first spectrum is empty because zero has no logarithm. The dotted curve averages up to the last 32 samples. Watch the action spread from the ochre band at two and three to the purple sink at thirteen and above.](@animation:tut_mmt_cascade)

Choose the largest sampled focusing peak between times 20 and 60 and inspect both waves at that time. To judge the whole interval, average the normalised spatial fourth moment ``\langle\lvert\psi\rvert^4\rangle/\langle\lvert\psi\rvert^2\rangle^2`` over all saved times in it. The focusing value is higher in this pair.

[The square marks the selected focusing peak. The right panel averages the powers of opposite modes per direction over the full late interval. Both signs populate the short waves, with more action there for the focusing sign in this run.](@drawing:tut_mmt_focus_defocus)

Before interpreting a cascade, report the periodic length, mode cutoff, forcing and damping bands, noise convention and seeds. Repeat with a wider grid at fixed physical wavenumbers. Refine the step and sampling interval separately, compare disjoint windows and report uncertainty across starts. Measure the [flux across several cuts](spectrum.md) before fitting a slope. This short band shows transfer but cannot establish an inertial-range exponent.
