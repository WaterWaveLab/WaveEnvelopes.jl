<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->
# Read and repeat the examples

Start in the WaveEnvelopes directory. Clone [WaterWaveDocs](https://github.com/WaterWaveLab/WaterWaveDocs) and export `TOOL` with its absolute path. The build uses GNU Make, Julia, Documenter 1.20.0, Pandoc 3.7.0.2 and Typst 0.15.1.

## Build the book and the pages

Prepare the two projects once for each Julia version.

```sh
julia --startup-file=no --project="$TOOL" -e 'using Pkg; Pkg.instantiate()'
julia --startup-file=no --project=. -e '
  using Pkg
  Pkg.Registry.add("General")
  Pkg.Registry.add(Pkg.RegistrySpec(
      url="https://github.com/WaterWaveLab/WaterWaveRegistry.git"))
  Pkg.instantiate()'
make docs
make check
```

Open [the book](build/manual.pdf) or [the first page](build/index.html). Each HTML page has a Markdown counterpart. The build runs each program in `docs/examples` in its own Julia process, including one short sea. It uses the saved figures and numbers. Both editions share those files, the examples and their output, `notation.json` and `refs.bib`. The descriptions of the public functions come from Julia help.

## Run the tutorials

Run `make tutorials` to check all five tutorials, each in a fresh Julia session. To repeat just the random sea and its action balance, run `julia --project=. docs/examples/tut_mmt_turbulence.jl`. Run `make figures` to compute the illustrations and animations. The program in [tutorials.jl](plots/tutorials.jl) samples each experiment, and [tutorials.py](plots/tutorials.py) draws both the moving waves and the selected views printed in the manual from those same samples. The temporary tables disappear when the command finishes.

Run `julia --project=. docs/examples/focusing.jl` to test the grid and time tolerance against a known complex wave. The command `make modulation` uses the same functions to write the exact profiles in `breather.csv` and the errors on 21 grids at three tolerances in `focus_error.csv`. Run `julia --project=. docs/examples/filter.jl` to test a spectral cutoff against synthetic measurements. Both scripts run from the WaveEnvelopes directory.

## Repeat the measurements

Use `make measure` for the complete set of short experiments and plots. The individual targets below allow a partial run. The figures need Python with NumPy, Matplotlib and Pillow. Keep `gifsicle` on the search path to compress each animation below the 650 kB limit. The figures use the supplied house style. The calculations use Julia 1.13.5 except for Tutorial 5, which uses Julia 1.13.6. The plots use NumPy 2.3.5 and Matplotlib 3.10.7. Random draws and the later stages of a sea can change with the numerical environment.

```sh
make modulation
make balances
make spectra
make depth
make methods
make surface bottom sidebands group
make choice encounter projection
make figures
make docs
make check
```

For the comparison in metres use `make choice`. It writes the unshifted errors, sampled profiles, separate water and model refinement tests and the sensitivity to the highest Zakharov mode. The programme uses `comparisons/euler.jl` for the water calculation. The target `make encounter` follows two compact packets and checks the result with more modes and a tighter tolerance. The target `make projection` solves the stationary problem with and without the restriction to positive physical wavenumbers. The signed equation is confined to that experiment. Rebuild the shared figures and both editions with `make figures docs check`.

The first target writes the measured sideband rates, the field modulus at each time, the complex coefficients at the sampled focus and separate refinements in space and time. The second writes ten windows on each of 32 paths at each of two steps. The third runs four seas on 511 modes. To repeat one of them, use e.g. `julia --project=. docs/spectrum.jl -1 1` with the sign and seed. Each file gives the mean power and interaction rate on four consecutive blocks of 200 samples, in Fourier order. The fourth compares a long group in water of finite depth with the same group on deep water. The fifth compares time steps, checks the close sidebands and measures errors against single waves and an ensemble mean. The figures and `numbers.json` use these tables in `docs/data`. The field values at each time occupy a large table. When `docs/data/field.csv` is absent, `make figures` runs the modulation experiment first.

The comparison on 2047 modes is separate. The long table reads the published numbers and the two runs per sign from the [library comparison](../README.md). Follow [the long experiment](src/repeat.md) to run those four cases. The short experiments have a different sink and do not replace that comparison.
