<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->
# Resolve the focus

Choose the period, number of points and time tolerance by checking the amplitude where the wave concentrates. The high and short-lived wave at the focus is a standard prototype of a rogue wave driven by modulational instability, as developed in [Peregrine1983](@cite), p. 27, Eq. (6.7), and [Akhmediev1986](@cite), p. 1090, Eq. (11), and surveyed in [Kharif2009a](@cite), pp. 58 and 111, and [Onorato2013](@cite), pp. 57–58.

## Choose the grid and period

A period ℓ gives spacing `Δk = 2π/ℓ`. With `points = 2J+1` the last retained wavenumber is `JΔk`. A longer period admits slower modulations. Increase J in proportion to ℓ to keep the same cutoff. To resolve one fixed periodic wave, leave ℓ alone and double J.

The [opening wave](index.md) reaches a sampled maximum of [height](@number) at time [time](@number). Here is the modulus at the centre at that same time for several runs.

[refine](@table)

The error compares with 511 points and `rtol=1e-12`. Action drift is absolute. The tail is the square root of the fraction of action above four fifths of the cutoff in absolute wavenumber.

## Check one error at a time

Compare the first five rows. The coarsest run preserves action closely and misses the peak. Now keep 127 points and tighten `rtol`. At a target error of one millionth in this observable, 127 points with `rtol=1e-8` leave room for both errors. Recheck when changing the data or the final time. See [resolution](@manual).

The type of `length` chooses the precision. Use `length=2f0π` for single precision. For an arbitrary precision run load the external package GenericFFT first and form the constants at that precision. For deterministic motion the default is `GeneralizedLawson(LawsonDP54(), 2)`, which combines the integrating-factor transform of [Lawson1967](@cite), p. 372, with the embedded Runge–Kutta pair of [Dormand1980](@cite), p. 23, and the past-force polynomial extrapolation of [Krogstad2005](@cite), pp. 80–82, Eqs. (57)–(59). See [step control and resuming a run](https://waterwavelab.org/docs/WaveTimeSteppers/run.html) for the other options.

## Is the grid or the time step limiting accuracy?

Try a wave whose answer is known. Use the spatially periodic breather of [Akhmediev1985](@cite), p. 895, Eq. (9), and [Akhmediev1986](@cite), p. 1090, Eq. (11), with the carrier phase restored. Related solutions include the time-periodic breather of [Ma1979](@cite), pp. 54–55, Eqs. (41a)–(41e) and the period following (41e), and the rational limit of [Peregrine1983](@cite), p. 27, Eq. (6.7). The example starts at time −2 and focuses at zero. Its peak modulus is `1 + √2`. Choose an odd number of points and set the period to `√2 π`. The first node is at `x = 0`. With the default period the values at `x = 0` and `x = 2π` disagree, so repeating the interval introduces a jump. See [single-test](@manual) for the exact solution.

[focusing](@example)

Each row gives the number of points, the relative tolerance and the largest error in the complex field at a node. The dot in `pulse.(surface_nodes(p), 0.0)` evaluates the formula at every node. Comparing the complex values catches phase errors even if the peak height is right.

[Left, the exact modulus before and at the focus. Right, the maximum error at time zero. The plot adds a third tolerance of 10⁻⁸ between 10⁻⁶ and 10⁻¹⁰. The errors nearly coincide on coarse grids and reach three different plateaus on fine grids.](@drawing:breather)

Suppose the error must be below `1e-6`. At 31 points neither tolerance in the program meets the target. Tightening the tolerance can even increase the error slightly when errors in space and time partially cancel. At 63 points both runs in the program and all three tolerances in the figure meet the target. Try 95 points with `rtol=1e-6`, then keep the grid and tighten the tolerance. See [focus-error](@manual) for how to read the two limits.

## What does the time step follow?

The tail measures the relative root mean square change on removing the outer fifth of the represented band, by orthogonality. A small tail says nothing about waves already lost.

Split off `Lⱼ = rⱼ − γⱼ − iωⱼ`. The remaining force is `−iλsⱼFⱼ` with F the transform of `|Sψ|²Sψ`. The default integrates a polynomial part of the force with the exponential, using up to two earlier accepted forces. It drops terms wave by wave when the prediction is unreliable. The pair of orders five and four advances the remainder. The default relative tolerance is `1e-6`. With noise use a fixed positive step. The default then is plain `LawsonDP54()`, with independent increments on either side of the step. See [advance](@manual).

[calls](@table)

Each pair gives calls and maximum absolute nodal error at the final time. The focus uses 127 points up to [time](@number) with tolerances `1e-6` and `1e-9`. The damped fractional sea uses 63 points up to time ten at `1e-6`. The last rows use `ETDRK43()` (built on the fourth-order exponential Runge–Kutta scheme of [Cox2002](@cite), p. 436, Eqs. (26)–(29), surveyed in [Hochbruck2010](@cite), pp. 209–212) and `LawsonVerner(8)` (combining [Lawson1967](@cite) with the eighth-order pair of [Verner1978](@cite), pp. 786–789). The latter is refused with damping because some stages go backwards. The generalised method of [Krogstad2005](@cite) costs fewer calls here. Plain Lawson gives smaller errors.
