<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->
# When the wave surprises you

Trace missing growth, an inaccurate peak or a drifting sea to the choice of data, grid or measurement.

## Why does a sideband fail to grow?

A uniform wave stays uniform in exact arithmetic. Seed a disturbance inside the unstable modulational band of [Benjamin1967a](@cite), p. 428, and [Lighthill1965](@cite), pp. 275–276. Check the [predicted rate](growth.md) at the actual spacing. Verify both neighbours, the time available for amplification and the projection onto the growing direction. A real perturbation can take time to separate into growing and decaying parts. For nonzero β the mean cannot drive this instability.

## Why is the peak wrong if action is right?

A truncated wave can conserve its own action while missing short scales, because dealiased Fourier projections preserve the quadratic invariants on the retained band ([Canuto2006](@cite), pp. 133–135). Check the [tail and the peak](focus.md) on finer grids. Shorten the interval between samples and use the same output times on all grids. Then tighten the time tolerance independently.

## Why does a larger box change the action?

At fixed spectral density, halve the action per wave when doubling the period, as required by the discrete Fourier variance normalization of [Longuet-Higgins1957](@cite), pp. 321–326, and [Nazarenko2011](@cite), pp. 55–59. Keep the same wavenumber cutoff. Gaussian draws still fluctuate. For an exact initial sum, fix the moduli with `gaussian=false`. See [counting](sea.md).

## Why does the mean drift?

Check whether the zero wave receives noise without damping, since undamped Itô white noise adds variance linearly in time ([Gardiner2004](@cite), pp. 106–107). Compare [both balances](balance.md) over successive windows and halve the step. For deterministic evolution check that the initial field contains a seed in the growing band. Inspect each sink and the [outward flux](spectrum.md) separately.

## Why does energy disagree with the paper?

Compare quadratic energy with quadratic energy, use both signs of the wavenumber and check when the loss is measured. Verify the sign of β in the [model equation](growth.md) between [Majda1997](@cite), p. 11, and [Zakharov2001](@cite), p. 575, and the treatment of the mean in the [reference experiment](repeat.md).
