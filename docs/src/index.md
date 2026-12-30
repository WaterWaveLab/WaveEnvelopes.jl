<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->
# WaveEnvelopes.jl

Predict whether a small disturbance will grow and follow wave groups across deep water, finite depth, two horizontal dimensions, wave flumes, mild shoals, crossing seas, sheared currents, wind, viscosity, surface tension and quadratic resonances. WaveEnvelopes follows both dimensionless and physical envelopes in metres, constructs random seas, measures spectral transfers and tracks action, momentum and energy balances.

## Install

Use Julia 1.10 or later. Start Julia in any folder and run these lines once.

```text
using Pkg
Pkg.Registry.add("General")
Pkg.Registry.add(Pkg.RegistrySpec(
    url="https://github.com/WaterWaveLab/WaterWaveRegistry.git"))
Pkg.activate("envelopes"; shared = true)
Pkg.add("WaveEnvelopes")
```

Start a fresh session with `julia --project=@envelopes`. Each example runs on its own, and each tutorial runs in a fresh session with its five parts in order.

## Follow a disturbance

The initial wave varies by one per cent about one. The disturbance has wavenumber one and grows by the modulational instability discovered in [Benjamin1967a](@cite) and described in the narrow-band envelope limit by the cubic Schrödinger equation of [Zakharov1968](@cite). The code first checks it against a shorter modulation and then finds the largest sampled modulus.

[first](@example)

[The modulation focuses near the middle of the period. The curves follow the centre and the last node to the right in the centred grid.](@drawing:focus)

The carrier and the two initial neighbours have total action `Q = 1.00005`. With only three waves the amplitude could reach at most `√(3Q) ≈ 1.732`. The higher peak tells us that the cubic interaction has generated more waves. See [circle](@manual) for the bound.

The vector `a` holds complex Fourier coefficients. The call [`evolve!`](@ref) replaces them in place. Use `copy(a)` before advancing to keep the initial state. The samples are separate vectors. See [first](@manual) for the distinction between a growing disturbance and a rising maximum.

## Work through five guided tutorials

Five progressive tutorials walk through exact hand checks, model comparisons, regime breakdowns, recovery strategies and boundary exercises. Start with [Tutorial 1 on focusing, model choice and band cutoffs](tutorial-focusing.md), move to [Tutorial 2 on two-dimensional oblique instability, wave-flume fetch and shoaling](tutorial-flume.md), continue to [Tutorial 3 on crossing seas, vorticity and currents](tutorial-ocean.md), and try [Tutorial 4 on wind, viscosity, surface tension and quadratic resonances](tutorial-resonances.md). In [Tutorial 5 on random seas](tutorial-mmt-turbulence.md), decide whether the right share of the input reaches the short waves even when total input and loss agree.

## Try two accuracy checks

Start with [an exact focusing wave](focus.md#Is-the-grid-or-the-time-step-limiting-accuracy-). Find a grid and a time tolerance that keep the absolute error in the complex field below `1e-6`. Then [remove a short wave from synthetic measurements](choice.md#Can-a-small-wave-matter-) and test whether the remaining waves predict the elevation to within five per cent.

## Choose a model

Start with [one group in metres](choice.md) to see how much the choice changes the predicted surface. Read the [models](models.md) for all twenty equation entries covering the sixteen constructors (including alternative forms, scalings and forcing), their regimes, conserved fluxes and exact waves, covering the cubic Schrödinger and reduced four-wave equations of [Zakharov1968](@cite) with the symmetric kernel of [Krasitskii1994](@cite), the super compact deep-water equation of [Dyachenko2017](@cite), the fourth-order envelope equations of [Dysthe1979](@cite) and [Gramstad2011](@cite), two-dimensional packets ([Davey1974](@cite); [Djordjevic1977](@cite)), spatial flume and shoaling envelopes ([Lo1985](@cite); [Kit2002](@cite); [Fedele2012d](@cite); [Zeng2012](@cite)), crossing seas ([Onorato2010](@cite); [Gramstad2011a](@cite)), vorticity and currents ([Thomas2012](@cite); [Hjelmervik2009](@cite)), wind and viscosity ([Segur2005](@cite); [Carter2016](@cite); [KHARIF2010](@cite)), quadratic resonances ([McGoldrick1970](@cite); [Benney1977](@cite)), and the dispersive wave-turbulence model of [Majda1997](@cite).

[models](@models)

## Choose a calculation

For a unidirectional train, [test a pair of sidebands](growth.md), [choose the grid and tolerance](focus.md) and [convert the wave to metres and seconds](water.md). For long and short waves together, follow [the derivation from the water](derivation.md) and [change the depth](bottom.md). For swell, [follow a group](groups.md). For two horizontal dimensions, [propagate planar packets](planar.md). For laboratory wavemakers and mild bathymetry, [march along fetch and over a shoal](fetch.md). For realistic ocean forcing and intersections, [evolve crossing seas and currents](ocean.md) and [combine wind, viscosity, capillarity and resonances](resonances.md). For a random sea, [draw the initial field](sea.md), [check the balances](balance.md) and [measure the spectrum and flux](spectrum.md). The [long experiment](repeat.md) compares two signs of the interaction. See [unexpected results](problems.md) and [public names](reference.md) for individual calls.
