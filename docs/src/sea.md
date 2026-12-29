<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->
# Start a random sea

Set the mean action of each wave and recover a complex field at equally spaced points.

## Use signed wavenumbers

The array `p.k` holds the wavenumbers in the order `0, 1, …, J, −J, …, −1` times `2π/ℓ`. Use [`surface_nodes`](@ref) for the physical grid without the repeated endpoint. The call [`coefficients`](@ref) takes a number, a function of position or samples. Its result is `fft(ψ)/N` with the mean first. Use [`envelope`](@ref) to go back. A complex field can carry different amounts of action at positive and negative wavenumbers.

## Randomise the phases

Give [`random_sea`](@ref) the mean action `n(k)` per wave in that same order, or a function of signed angular wavenumber. Multiply a two-sided density by `2π/ℓ`. Split a one-sided bin between its two directions as required. Count the mean only once. See [count](@manual).

[random](@example)

The eight occupied waves have fixed moduli and independent phases, corresponding to a random-phase ensemble. Omit `gaussian=false` for independent circular Gaussian coefficients with the same expected powers, giving Rayleigh-distributed amplitudes and exponentially distributed modal powers as in the Gaussian sea-surface model of [Longuet-Higgins1957](@cite), pp. 321–326, the random-phase/amplitude model of [Holthuijsen2007](@cite), pp. 34–36, and the random-phase-and-amplitude wave-turbulence ensembles of [Nazarenko2011](@cite), pp. 55–59, Definition 5.3 and Eq. (5.14). A seed repeats the draws in the same environment. Vary it to measure scatter.

## Check the return

For an unforced wave [`reverse_flow!`](@ref) conjugates the physical field. The two forward runs with two reversals should bring the initial wave back. Also test [motion](growth.md), since a stationary state would pass a return test.

The call [`conserved_quantities`](@ref) returns spatial means of action, momentum and energy. The cubic term needs a larger zero-padded grid internally to eliminate aliasing errors, extending the pseudospectral padding rule of [Canuto2006](@cite), pp. 133–135, Section 3.4.2, to cubic products. For the quartic contribution subtract `sum(p.ω .* abs2.(a))` from the returned `energy`. Averaging the fourth power at just the stored nodes can give a different number. See [grid](@manual).

On the opening wave with 63 points and `rtol=1e-10`, advance to [time](@number), apply `aⱼ ↦ conj(a₋ⱼ)`, repeat the advance and reverse again. The largest difference at any grid point is [returnError](@number). The operation needs equal gain and loss in every wave and no noise. See [draw](@manual).

## Which way does the action go?

The transfer `Rⱼ = 2 Im(conj(aⱼ) λsⱼFⱼ)` sums to zero because the sum inside the imaginary part is λ times the mean of `|Sψ|⁴`. In the three-wave example of [direction](@manual) for the model of [Majda1997](@cite), p. 11, and [Zakharov2001](@cite), p. 576, the waves 3, 4 and 5 exchange action through `3+5 = 4+4`. The largest rate in modulus is [exchange](@number) and the sum has modulus [remainder](@number).
