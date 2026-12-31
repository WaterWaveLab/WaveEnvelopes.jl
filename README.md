<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->

# WaveEnvelopes.jl

Will a small modulation of a uniform wave grow? WaveEnvelopes predicts its
initial growth and follows wave groups through focusing across sixteen
envelope and four-wave models in one and two horizontal dimensions.

For unidirectional temporal gravity waves in metres choose `Zakharov`,
`DyachenkoZakharov` or `Dysthe` on deep water or over a flat bed. For
two-dimensional packets, wave flumes and mild shoaling choose
`DaveyStewartson`, `SpatialDysthe`, `SpatialZakharov` and `ShoalingDysthe`.
For crossing seas, currents, wind, viscosity, surface tension and quadratic
resonances choose `CrossingSeas`, `VorticityEnvelope`, `CurrentEnvelope`,
`ViscousWindDysthe`, `CapillaryGravityNLS`, `WiltonRipple` and
`LongShortResonance`, alongside the dimensionless `CubicSchroedinger` and
`MajdaMcLaughlinTabak` equations.

The [book](https://waterwavelab.org/docs/WaveEnvelopes/manual.pdf) derives
all equations, stability laws and conserved fluxes. The
[pages](https://waterwavelab.org/docs/WaveEnvelopes/) add five progressive
tutorials and runnable examples for every public call.

## Install

Use Julia 1.10 or later. Run this command once from any folder.

```sh
julia --project=@envelopes -e '
  using Pkg
  Pkg.Registry.add("General")
  Pkg.Registry.add(Pkg.RegistrySpec(
      url="https://github.com/WaterWaveLab/WaterWaveRegistry.git"))
  Pkg.add("WaveEnvelopes")'
```

Start Julia with `julia --project=@envelopes`.

## What grows on a uniform wave?

In the focusing cubic Schrödinger equation, the sidebands at wavenumbers
`±1` on a uniform background of unit amplitude grow at rate `√3/2`, while
the pair at `±3` lies outside the unstable band.

```julia
using WaveEnvelopes
p = CubicSchroedinger(points=127)
@assert sideband_growth(p, 0, 1, 1) ≈ sqrt(3)/2
@assert sideband_growth(p, 0, 3, 1) == 0
a = coefficients(p, x -> 1 + 0.01cos(x))
q = conserved_quantities(p, a)
run = evolve!(a, p, 5.0; rtol=1e-9, saveat=1:5)
@assert length(run.samples) == 5
@assert abs(conserved_quantities(p, a).action - q.action) < 1e-7
maximum(abs, envelope(p, a))
```

The solver updates `a` in place as normalised Fourier coefficients
`fft(ψ)/n`. Supply a function, constant or grid vector to `coefficients`,
and reconstruct physical surfaces with `surface_elevation`. To work through
complete physics and numerical checks, run any of the five guided tutorials
under `docs/examples/tut_*.jl`, including the new
[random sea and its action balance](https://waterwavelab.org/docs/WaveEnvelopes/tutorial-mmt-turbulence.html).
For a shorter example, try the
[exact breather](docs/examples/focusing.jl) and the
[short-wave experiment](docs/examples/filter.jl).

```sh
julia --project=@envelopes -e '
  using WaveEnvelopes
  folder = joinpath(pkgdir(WaveEnvelopes), "docs", "examples")
  include(joinpath(folder, "focusing.jl"))
  include(joinpath(folder, "filter.jl"))'
```

## Follow waves in metres, flumes and realistic seas

```julia
using WaveEnvelopes
p = Dysthe(length=2000, waves=40, modes=61)
a = coefficients(p, x -> 0.8exp(-((x - 1000)/200)^2/2))
evolve!(a, p, 60.0)
η = surface_elevation(p, a)
@assert 0.8 < maximum(η) < 0.9
```

To compare two unidirectional equations from identical free waves, transfer
coefficients with `coefficients(target, source, a)`. For laboratory wavemakers
march along fetch with `SpatialDysthe` or `SpatialZakharov`, or cross a
smooth bed with `ShoalingDysthe`.

```julia
using WaveEnvelopes
p = Zakharov(length=2000, modes=1:79, points=601)
q = Dysthe(length=2000, waves=40, modes=79, points=601)
a = coefficients(p, x -> 0.5cis(2π * x / 50))
b = coefficients(q, p, a)
@assert surface_elevation(q, b) ≈ surface_elevation(p, a)
```

For two-dimensional packets use `DaveyStewartson`, where oblique sidebands
grow even below `κd ≈ 1.363`. For intersecting wave trains, vertical shear,
opposing currents, wind, viscosity or capillary–gravity resonances use
`CrossingSeas`, `VorticityEnvelope`, `CurrentEnvelope`, `ViscousWindDysthe`,
`CapillaryGravityNLS`, `WiltonRipple` and `LongShortResonance`. For random
seas and spectral cascades use `random_sea`, `budget` and `transfer`.

## Checks and licence

From the WaveEnvelopes directory prepare the [test project](AGENTS.md#checks).
Run the following command for the examples and help. Omit `readers` for
all groups.

```sh
julia --project=test test/runtests.jl readers
```

Dr. Denys Dutykh releases WaveEnvelopes under the [GNU Affero General Public
License, version 3 only](LICENSE). He thanks [Dr. Francesco Carbone](CONTRIBUTORS.md)
for their joint work on wave turbulence. See [contributing](CONTRIBUTING.md),
[voluntary support](SUPPORT.md) and [commercial licences](COMMERCIAL.md).
