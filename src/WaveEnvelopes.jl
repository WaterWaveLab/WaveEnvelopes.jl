# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

"""
    WaveEnvelopes

Evolve narrow-band and broadband weakly nonlinear surface waves in one or two
horizontal dimensions, in time or along fetch, on deep water, finite depth,
variable bathymetry, currents, wind, viscosity and surface tension.

For unidirectional temporal gravity waves in metres choose [`Zakharov`](@ref)
([Zakharov (1968)](@cite:Zakharov1968); [Krasitskii (1994)](@cite:Krasitskii1994))
at any depth, [`DyachenkoZakharov`](@ref) ([Dyachenko and Zakharov (2011)](@cite:Dyachenko2011);
[Dyachenko, Kachulin, and Zakharov (2017)](@cite:Dyachenko2017)) on deep water, or
[`Dysthe`](@ref) ([Dysthe (1979)](@cite:Dysthe1979); [Gramstad and Trulsen (2011)](@cite:Gramstad2011))
for a narrow group. For two-dimensional packets choose [`DaveyStewartson`](@ref)
([Davey and Stewartson (1974)](@cite:Davey1974); [Djordjevic and Redekopp (1977)](@cite:Djordjevic1977)).
For wave-flume propagation in fetch and mild shoaling choose [`SpatialDysthe`](@ref)
([Lo and Mei (1985)](@cite:Lo1985); [Fedele and Dutykh (2011)](@cite:Fedele2012d)),
[`SpatialZakharov`](@ref) ([Kit and Shemer (2002)](@cite:Kit2002)), and
[`ShoalingDysthe`](@ref) ([Djordjević and Redekopp (1978)](@cite:Djordjevic1978);
[Zeng and Trulsen (2012)](@cite:Zeng2012)). For crossing seas, currents, wind,
viscosity, surface tension and quadratic resonances choose [`CrossingSeas`](@ref)
([Onorato et al. (2010)](@cite:Onorato2010); [Gramstad and Trulsen (2011)](@cite:Gramstad2011a)),
[`VorticityEnvelope`](@ref) ([Thomas, Kharif, and Manna (2012)](@cite:Thomas2012)),
[`CurrentEnvelope`](@ref) ([Hjelmervik and Trulsen (2009)](@cite:Hjelmervik2009);
[Ruban (2011)](@cite:Ruban2011a)), [`ViscousWindDysthe`](@ref)
([Segur et al. (2005)](@cite:Segur2005); [Carter and Govan (2016)](@cite:Carter2016);
[Kharif et al. (2010)](@cite:KHARIF2010)), [`CapillaryGravityNLS`](@ref)
([Djordjevic and Redekopp (1977)](@cite:Djordjevic1977)), [`WiltonRipple`](@ref)
([McGoldrick (1970)](@cite:McGoldrick1970)), and [`LongShortResonance`](@ref)
([Benney (1977)](@cite:Benney1977)). The dimensionless models are
[`MajdaMcLaughlinTabak`](@ref) ([Majda, McLaughlin, and Tabak (1997)](@cite:Majda1997))
and [`CubicSchroedinger`](@ref).

All models share [`coefficients`](@ref), [`evolve!`](@ref), [`envelope`](@ref)
and [`conserved_quantities`](@ref). The uniform-domain models also provide
[`frequency`](@ref) and [`sideband_growth`](@ref) (see each model's signature),
and physical models reconstruct bound harmonics through [`surface_elevation`](@ref).

```jldoctest
julia> using WaveEnvelopes

julia> p = Zakharov(length=1000, modes=10:40, depth=25);

julia> a = coefficients(p, x -> cis(2π * 20x / 1000) * (1 + 0.1cos(2π * 2x / 1000)));

julia> evolve!(a, p, 60);

julia> maximum(surface_elevation(p, a)) > 1
true
```
"""
module WaveEnvelopes

using FFTW: fft, bfft, plan_fft!, plan_bfft!
using LinearAlgebra: dot, mul!, norm
using Random: TaskLocalRNG
using WaterWaveBase: AbstractWaveProblem, PeriodicBoxDomain, EnvelopeSurface, SolverCapabilities, RegimeValidityError,
                     standard_gravity, fresh_water_density, water_surface_tension
import WaterWaveBase: surface_nodes, surface_elevation, surface_potential, surface_representation, domain, capabilities, energy, momentum,
                      conserved_quantities, reverse_flow!, evolve!, bathymetry, wavenumber
using WaveTimeSteppers: GeneralizedLawson, LawsonDP54, LawsonVerner, Relaxation, SemilinearProblem, DiagonalLinear, WhiteNoise, EvolutionRestart
import WaveTimeSteppers: TimeStepper

export MajdaMcLaughlinTabak, CubicSchroedinger, Dysthe, DyachenkoZakharov, Zakharov, interaction
export DaveyStewartson, SpatialDysthe, SpatialZakharov, ShoalingDysthe
export CrossingSeas, VorticityEnvelope, CurrentEnvelope, ViscousWindDysthe
export CapillaryGravityNLS, WiltonRipple, LongShortResonance
export surface_nodes, surface_elevation, surface_potential, coefficients, envelope, steepness, random_sea
export evolve!, reverse_flow!, conserved_quantities, budget, transfer, frequency, sideband_growth, breather
export solve_wavenumber, wavenumber, bathymetry, local_wavenumber, shoaling_factor, current_carrier, spectral_mean, wilton_wavenumber

include("model.jl")
include("water.jl")
include("train.jl")
include("quartets.jl")
include("sums.jl")
include("surface.jl")
include("motion.jl")
include("quantities.jl")
include("breather.jl")
include("davey_stewartson.jl")
include("spatial.jl")
include("shoaling.jl")
include("crossing.jl")
include("currents.jl")
include("viscous_wind.jl")
include("resonances.jl")

end
