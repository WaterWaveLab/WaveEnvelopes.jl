<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->
# Repeat the published sea

Compare the two signs of the interaction by measuring where each sea loses action. The benchmark follows the one-dimensional wave-turbulence model of [Majda1997](@cite), pp. 11 and 16, and the forcing, damping and published averages of [Zakharov2001](@cite), pp. 591–592, Eqs. (12.1)–(12.5), p. 601, Table 2, and p. 608.

## Run the long comparison

Use the WaveEnvelopes source folder and the environment from [installation](index.md). Run the following commands in a shell. Each run evolves 2047 waves to time 10000. Allow time for a long calculation.

```text
julia --project=@envelopes comparisons/published.jl -1 1
julia --project=@envelopes comparisons/published.jl -1 2
julia --project=@envelopes comparisons/published.jl 1 1
julia --project=@envelopes comparisons/published.jl 1 2
```

The arguments are λ and the seed. Optional third and fourth arguments set the relative tolerance and final time. Defaults are `1e-5` and 10000. The second half supplies the averages. A shorter run tests the setup and changes the averaging window.

The signs in the headings below refer to λ. Within a row, the superscript minus means a loss to long waves and plus a loss to short waves. The paper splits the losses at a characteristic forcing wavenumber on p. 608. Here we take the midpoint of the forced band and count both signs, using `0 < |k| < 7.5` for the long waves and `|k| > 7.5` for the short waves. The letter Q denotes action loss, P the loss of quadratic energy E. Use `sum(p.ω .* abs2.(a))` for E. The returned `energy` includes the quartic part.

[long](@table)

## Compare like quantities

The paper applies a source factor after each step of 0.005. The library integrates the linear rates throughout. A rate sampled after damping can miss part of the loss. See [published](@manual) for the parameters, the singular mean and the counting difference. The [short experiment](spectrum.md) tests the direction of transfer on a smaller range.

For `λ = 1` the two measurements of each loss differ by at most about five per cent and agree with the published values to within six per cent. For `λ = −1` the short waves lose about six per cent more action and seven per cent more quadratic energy than in the paper.

To see what sampling changes, let damping multiply a mode by ``\exp(-\gamma h)`` over a step of length ``h``. If its action after the step is ``n_1``, the mean loss per unit time is ``n_1(\exp(2\gamma h)-1)/h``. Sampling at the end gives only ``2\gamma n_1``. The paper leaves its precise averaging convention uncertain.
