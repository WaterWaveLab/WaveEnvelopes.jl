<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->
# Check the two balances

Measure the gain and loss of action and energy in a driven sea and decide how long to average.

## Start from rest

Give `growth` and `damping` as nonnegative amplitude rates per unit time, following the modal forcing and dissipation framework of [Majda1997](@cite), p. 16, Eq. (2.11), and [Zakharov2001](@cite), p. 591, Eq. (12.1). Noise amplitudes have coefficient units per square root of time in the Itô stochastic convention of [Gardiner2004](@cite), pp. 83–84 and 93–95. Each input accepts a number, a function of signed wavenumber or a vector in Fourier order. A growth rate multiplies an existing wave. Additive noise can start a zero initial field.

[noise](@example)

The four noisy waves receive action at rate `4 × 0.11²` in total. The first line gives the two exact inputs rounded to five decimal places. The mean net rate on the second line comes from one random path. Even its sign can change between Julia versions with the same seed. Noise requires a positive fixed `step`. The default method in that case is `LawsonDP54()` ([Lawson1967](@cite); [Dormand1980](@cite)). Keep the generator when continuing a run. See [WaveTimeSteppers](https://waterwavelab.org/docs/WaveTimeSteppers/choose.html) for method comparisons.

## Compare rates

The call [`budget`](@ref) gives instantaneous conditional mean rates from the multivariate Itô formula and conditional expectation, see [Gardiner2004](@cite), p. 96, Eqs. (4.3.17)–(4.3.18). Add `growth` and `noise` and subtract `damping` for each quantity. A negative energy loss is possible when energy has both signs. One noisy path need not match its mean drift. See [drift](@manual).

[The average gain and loss approach each other as the sea fills. The bars give one standard error across 32 starts.](@drawing:balances)

[rates](@table)

The residual is the endpoint change per time minus the average net input from time 20 to 100. The standard error uses independent paths. Both step sizes leave a residual smaller than one standard error here.

## Has the mean settled?

Compare successive windows and repeat with other seeds. The outer loss is the action dissipated outside the four noisy waves. It depends on transfer between waves. The step here is 1/32.

[windows](@table)

The last row takes the difference on each path before estimating the standard error. A small change can still have a large uncertainty. Extend the run for persistent drift and use more starts to reduce sampling error. See [windows](@manual).

## Count two noisy waves

Here only the waves at `k = ±3` receive noise. Each adds `0.01²` to the mean action per unit time. The assertion checks their sum at rest. The last call gives the conditional rates after one unit of time.

[input](@example)

To populate the driven band initially, try `random_sea(p, k -> 2 <= abs(k) <= 5 ? 0.1 : 0)`. This supplies mean action per wave. See [random phases](sea.md#Randomise-the-phases).

## Why can the separate totals disagree?

For `φ = Sψ` the contribution of the noise to the energy rate is `Σ (ωⱼσⱼ)σⱼ + 2λ(‖s a‖₂ ‖s σ‖₂)²`, with products inside the norms taken entry by entry. Multiplying the norms first can avoid overflow. Form the net deterministic rates from `rⱼ − γⱼ` before summation. Subtracting separately rounded totals can lose weak input entirely. See [drift](@manual).

For a free wave from rest with `ν = γ − r` the linear Ornstein–Uhlenbeck mean power at t is `σ²(1−exp(−2νt))/(2ν)`, or `σ²t` at zero net loss, see [Gardiner2004](@cite), pp. 106–107, Eqs. (4.4.22) and (4.4.29). Each of the two increments of a step h has variance `V = σ² tanh(νh)/(2ν)`, or `σ²h/2` at zero loss. The first is damped during the step, so their combined variance is `(1 + exp(−2νh))V`. For `ν = σ = 0.4` at time two it is [exactPower](@number). The mean of 400 runs at step `1/64` is [samplePower](@number), with standard error [powerError](@number).
