<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->

# Working with WaveEnvelopes

Keep the state as a vector or array of normalised Fourier coefficients. Use
the functions of WaterWaveBase for the domain, representation, bathymetry,
wavenumber inversion, diagnostics, reversal and evolution. Dimensionless
equations use an odd periodic grid in Fourier order. Unidirectional temporal
waves in metres use increasing positive mode numbers with at least six times
the largest mode number plus one surface point. Two-dimensional models
(`DaveyStewartson`, 2D `CrossingSeas` and lateral-jet `CurrentEnvelope`) use
matrices or paired arrays in signed FFT order. Spatial fetch models
(`SpatialDysthe`, `SpatialZakharov`, `ShoalingDysthe` and fetch
`CurrentEnvelope`) advance a periodic time record in metres of fetch. With
zero net growth, no noise and no variable bed or fetch current, time reversal
conjugates the coefficients (also interchanging opposite modes for
dimensionless equations and reversing transverse indices for lateral jets).
The elevation forms of `Dysthe` and `SpatialDysthe` conserve mean squared
amplitude alone and expose no Hamiltonian energy diagnostic.

## A reusable step

Follow the [installation steps](README.md#install) and start Julia
with `julia --project=@envelopes`. Each integration has its own FFT plans
and scratch arrays. Reuse the same time stepper for consecutive equal steps.

This example imports WaveTimeSteppers directly. If the project lists only
WaveEnvelopes, first add the second package to that same project.

```sh
julia --project=@envelopes -e 'using Pkg; Pkg.add("WaveTimeSteppers")'
```

```julia
using WaveEnvelopes, WaveTimeSteppers
p = CubicSchroedinger(points=63)
a = coefficients(p, x -> cis(x))
s = TimeStepper(p, a)
for j in 1:16
    step!(a, s, 1/16)
end
@assert current_time(s) ≈ 1
```

For an adaptive run use `evolve!` with `rtol`. Deterministic dimensionless
equations default to `GeneralizedLawson(LawsonDP54(), 2)`. Conservative waves
in metres default to `LawsonVerner(8)` (wrapped in Ketcheson norm
`Relaxation` on variable beds and fetch currents to preserve action flux),
and damped or noisy runs use `LawsonDP54()`. Noise requires a supplied fixed
step. Let a restart retain the previous method and generator. The FFT
workspace lives on the host. A JLArray uses bulk transfers, so the solver
makes no claim of native GPU execution.

## Checks

Complete the setup in the [README](README.md) with the same Julia version first.
This makes the registries available when working from a release checkout.

From WaveEnvelopes prepare the test project for the Julia version in use.
Run the groups separately to limit the time spent compiling in one process.
The array tests need a writable cache for the OpenCL implementation when present.

```sh
julia --project=test -e 'using Pkg; Pkg.develop(path="."); Pkg.instantiate()'
julia --project=test test/runtests.jl products waves bands balances
julia --project=test test/runtests.jl precision
julia --project=test test/runtests.jl solver
julia --project=test test/runtests.jl arrays
julia --project=test test/runtests.jl manual strengths surface inverse
julia --project=test test/runtests.jl conversion projection trains
julia --project=test test/runtests.jl sources checks packets
julia --project=test test/runtests.jl davey_stewartson spatial shoaling
julia --project=test test/runtests.jl crossing currents viscous_wind resonances
julia --project=test test/runtests.jl readers
make tutorials
```

Test the highest retained modes against a direct cubic sum whenever the
padding changes. Keep the origin of a benchmark wave with its coefficients.
Measure order at fixed resolution and resolution at a fixed small time step.
The precision check compares short motions before spatial error dominates.
For comparisons in metres, use `coefficients(target, source, a)` and match
the physical bands. Repeat with extra short waves and compare the complete
elevations on common nodes. See [the experiments](docs/README.md).

## Method comparison

Run the following in the same test project. The final field error is its
Euclidean distance from the reference divided by the reference norm.
WaterWaveBenchmarks counts nonlinear calls including rejected steps.
Its `cost_at` function estimates calls at relative error 10⁻⁶ after the last
sampled miss. A denser grid of tolerances can change the ranking.

```sh
julia --project=test comparisons/methods.jl soliton breather
julia --project=test comparisons/methods.jl turbulence damped_turbulence
julia --project=test comparisons/methods.jl driven
```

The last command starts from [saved coefficients](comparisons/state.txt)
after 1000 time units of band growth and damping on 127 points. To repeat
the preparation use `julia --project=test comparisons/sea.jl` in a separate
copy. It replaces that file. Compare block averages of action, energy,
input and loss because the trajectory is sensitive to roundoff.
