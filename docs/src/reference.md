<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->
# Public names

Look up the inputs and results for each call and run a short example in Julia.

## Unidirectional temporal gravity models

These follow gravity waves in metres and seconds that run one way, implementing the fourth-order equations of [Dysthe1979](@cite) and [Gramstad2011](@cite), the compact deep-water equations of [Dyachenko2011](@cite) and [Dyachenko2017](@cite), and the reduced four-wave equation of [Zakharov1968](@cite) with the symmetric finite-depth kernel of [Krasitskii1994](@cite).

```@docs
WaveEnvelopes.WaveEnvelopes
Dysthe
DyachenkoZakharov
Zakharov
```

## Two-dimensional packets, spatial flume and shoaling

These extend wave envelopes to two horizontal dimensions ([Benney1969a](@cite); [Davey1974](@cite); [Djordjevic1977](@cite)), spatial propagation in metres of fetch ([Lo1985](@cite); [Kit2002](@cite); [Fedele2012d](@cite)), and gently varying bathymetry ([Djordjevic1978](@cite); [Zeng2012](@cite)).

```@docs
DaveyStewartson
SpatialDysthe
SpatialZakharov
ShoalingDysthe
solve_wavenumber
wavenumber
bathymetry
local_wavenumber
shoaling_factor
```

## Crossing seas, vorticity and currents

These model two intersecting wave trains ([Onorato2010](@cite); [Gramstad2011a](@cite)), waves on constant-vorticity shear ([Thomas2012](@cite)), and waves on collinear fetch currents or lateral shear jets ([Hjelmervik2009](@cite); [Ruban2011a](@cite)).

```@docs
CrossingSeas
VorticityEnvelope
CurrentEnvelope
current_carrier
```

## Wind, viscosity, surface tension and quadratic resonances

These include viscous dissipation and Jeffreys–Miles wind forcing ([Segur2005](@cite); [Carter2016](@cite); [KHARIF2010](@cite)), capillary–gravity envelopes ([Djordjevic1977](@cite)), Wilton second-harmonic ripples ([McGoldrick1970](@cite)), and long–short wave resonance ([Benney1977](@cite); [Yajima1976](@cite)).

```@docs
ViscousWindDysthe
spectral_mean
CapillaryGravityNLS
WiltonRipple
wilton_wavenumber
LongShortResonance
```

## Equations in units of your choice

These dimensionless models implement the focusing or defocusing cubic Schrödinger equation of [Zakharov1968](@cite) and the fractional dispersive wave-turbulence model of [Majda1997](@cite).

```@docs
CubicSchroedinger
MajdaMcLaughlinTabak
```

## Frequencies, growth and groups

```@docs
frequency
sideband_growth
interaction
breather
```

## Fields and motion

```@docs
surface_nodes
coefficients
envelope
random_sea
evolve!
reverse_flow!
```

## The surface of the water

```@docs
surface_elevation
surface_potential
steepness
```

## Integrals and rates

```@docs
conserved_quantities
budget
transfer
```
