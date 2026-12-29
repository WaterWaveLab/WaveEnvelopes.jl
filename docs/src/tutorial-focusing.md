<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->
# Tutorial 1: Focusing, model choice, and band cutoffs

Decide which envelope equation, spectral band, and time tolerance predict a focusing wave group in metres to within a prescribed elevation accuracy, and verify where shallow depth, excessive steepness, or a silent high-wavenumber cutoff breaks a naive calculation.

This first tutorial uses only `WaveEnvelopes`, `LinearAlgebra`, and `WaterWaveBase` (importing `RegimeValidityError` from `WaterWaveBase`) with zero extra dependencies. Run all five parts in order in a fresh Julia session, or execute the full script standalone with `make tutorials`. Every mathematical statement links directly to its proving section in the manual.

## Check the exact breather baseline

Start with the focusing cubic Schrödinger equation of [Zakharov1968](@cite), pp. 192–193, on the periodic interval `L = √2 π`. For a unit-amplitude background perturbed at wavenumber `K = √2`, linear stability theory ([Benjamin1967a](@cite), p. 428; [band](@manual)) predicts the exact maximum growth rate `g_s = 1`. The periodic breather of [Akhmediev1986](@cite), p. 1090, Eq. (11), grows from uniform waves as `t → −∞` to an exact peak modulus `1 + √2 ≈ 2.414214` at `(x, t) = (0, 0)`. Verifying both the exact growth rate and the complex field at focus confirms grid resolution and time-integration accuracy before moving to physical water waves.

[tut_focusing-1](@example)

## Compare NLS, Dysthe, and Zakharov in metres

Now take a physical 50 m carrier wave in a 2000 m periodic box at carrier steepness `κa = 0.10`, modulated by ten per cent sidebands at modes 36 and 44. Starting all four physical equations from identical free waves via [`coefficients`](@ref) keeps their initial bound-harmonic surfaces identical. After forty carrier periods, compare cubic NLS (`Dysthe` with `order=3`, quadratic linear dispersion), fourth-order Hamiltonian [`Dysthe`](@ref) ([Gramstad2011](@cite), p. 417; [Trulsen2000](@cite), p. 2433), super-compact [`DyachenkoZakharov`](@ref) ([Dyachenko2017](@cite), p. 669), and reduced [`Zakharov`](@ref) ([Zakharov1968](@cite), p. 192; [Krasitskii1994](@cite), p. 11).

[tut_focusing-2](@example)

[Left, final elevations after forty periods showing the phase slip of cubic NLS against Zakharov and Hamiltonian Dysthe; right, finite-depth normalised sideband growth rate crossing the critical depth threshold.](@drawing:tut_focusing)

The cubic approximation drifts by nearly eighteen per cent in root mean square from reduced Zakharov because it changes both linear dispersion and the nonlinear speed of the envelope peak ([ahead](@manual)), whereas fourth-order Hamiltonian Dysthe stays below one per cent and super-compact Zakharov agrees with full Zakharov to four decimal places.

## Trigger regime guards and a silent band cutoff

Weakly nonlinear envelope models break down in two distinct ways. First, gross violations of relative depth (`κd < 0.5`) or initial steepness (`κa > 0.35`, approaching the limiting steepness near 0.44 of [Williams1981](@cite), p. 140) are caught immediately under the default `regime_check = :strict` guardrail with `RegimeValidityError` (imported via `using WaterWaveBase: RegimeValidityError`). Second, dropping a weak high-wavenumber component (`4 cm` at mode 100 carrying only `0.62` per cent of free elevation variance) triggers no variance warning when re-initialised on modes 1 to 79, yet the relative root mean square elevation error scales as the square root of the omitted variance fraction, giving `7.9` per cent at `t = 0` and `7.92` per cent after twenty periods ([cut-band](@manual)).

[tut_focusing-3](@example)

## Raise the cutoff and check the surface round trip

Raising the upper cutoff to mode 120 captures the 20 m component cleanly. Recovering the free modes from synthetic surface elevation `η` and surface velocity potential `ψ` via the inverted Burgers normal-form flow of [Craig2016a](@cite), Theorem 3.9, reproduces the initial surface at `t = 0` to below `10⁻¹⁰` per cent, conserves Hamiltonian energy to better than nine digits over twenty periods, and cuts the twenty-period elevation error against the 160-mode reference to `0.0515` per cent.

[tut_focusing-4](@example)

## Cross the finite-depth threshold with a continuous diagnostic

The finite-depth focusing–defocusing long-wave threshold lies in `(1.362782, 1.362783)` ([deep-enough](@manual); rounded to 1.36 in [Whitham1967](@cite), p. 410, and reported in [Benjamin1967a](@cite), p. 429, with the finite-depth Schrödinger coefficient in [Hasimoto1972](@cite), p. 807, Eq. (4.7)). Below that exact root, collinear modulational instability vanishes for all long modulations, while oblique two-dimensional modulations remain unstable as explored in [Tutorial 2](tutorial-flume.md). Here [`sideband_growth`](@ref) evaluates the continuum dispersion diagnostic at `K = 0.015 κ` (`0.6` box spacings), which turns on cleanly between `κd = 1.30` and `κd = 1.45`.

[tut_focusing-5](@example)

Before trusting a real wave-basin or field calculation with unidirectional temporal envelopes, verify five items: every length is in metres and every time in seconds with zero mean elevation; both `κd` and the bound-to-free elevation share stay within the model's regime guardrails; the upper spectral cutoff leaves headroom above the shortest energetic wave; action, momentum, and energy drift remain far below the target elevation tolerance; and any significant directional spreading or varying bathymetry triggers a switch to `DaveyStewartson`, `CrossingSeas`, or `ShoalingDysthe`.
