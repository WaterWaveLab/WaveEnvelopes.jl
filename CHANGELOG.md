<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->

# Changelog

## 0.1.2

- Add a fifth five-act worked tutorial (`tutorial-mmt-turbulence`, synchronized between the online documentation and the Typst manual) covering random-phase seas, exact time reversal, forced–damped `MajdaMcLaughlinTabak` stochastic balances, the coarse-step false-balance trap, and focusing versus defocusing regimes, paired with two static vector illustrations (`tut_mmt_balance` and `tut_mmt_focus_defocus`) and a synchronized 41-frame cascade animation (`tut_mmt_cascade`).

## 0.1.1

- Add five new static SVG illustrations (`tut_breathers`, `tut_oblique`, `tut_crossing`, `tut_cutoff`, and `tut_wind`) and four synchronized wave animations (`tut_focus_motion`, `tut_shoaling`, `tut_blocking`, and `tut_exchange`) as looping GIFs for the online documentation paired with multi-panel static key-frame SVG montages in the Typst manual across all four tutorials (`tutorial-focusing`, `tutorial-flume`, `tutorial-ocean`, and `tutorial-resonances`).

## 0.1.0

Initial public release under `AGPL-3.0-only` (with an optional commercial licence through Eudaemonic Enterprises Inc.) of the sixteen-model weakly nonlinear wave envelope family with a 159-page Typst manual, twenty-three synchronized searchable web pages with plain-text copies, twenty model catalogue entries, 108 verified references and four five-act assertion-checked tutorials, passing 3,322 checks on both Julia 1.10 and Julia 1.13.

- Implement two-dimensional packets with `DaveyStewartson` covering finite-depth Benney–Roskes and Davey–Stewartson gravity waves, deep-water hyperbolic Schrödinger waves and Djordjevic–Redekopp capillary–gravity packets (correcting both printed mean-flow misprints in Eqs. (2.12) and (2.17) of Djordjevic and Redekopp, 1977, and the missing factor `1 / (2ω)` in the transverse coefficient of Eq. (2.25) of Davey and Stewartson, 1974).
- Implement spatial fetch and variable-depth propagation with `SpatialDysthe` (Hamiltonian Fedele–Dutykh and elevation Lo–Mei / Kit–Shemer forms), `SpatialZakharov`, `ShoalingDysthe` (with Ketcheson norm relaxation for exact action-flux conservation), `solve_wavenumber`, `wavenumber`, `bathymetry`, `local_wavenumber` and `shoaling_factor`.
- Implement crossing seas, vorticity and wave–current interactions with `CrossingSeas` (1D and 2D, cubic and fourth-order Gramstad–Trulsen with pole-cancelled opposition limit and finite-depth directional mean-flow closure), `VorticityEnvelope` (Thomas–Kharif–Manna with corrected dispersion curvature bracket scope), `CurrentEnvelope` (collinear fetch with wave-blocking guards and 2D lateral jets in `:doppler` and `:full` modes) and `current_carrier`.
- Implement wind forcing, viscous dissipation, surface tension and quadratic resonances with `ViscousWindDysthe` (Stokes damping, Jeffreys–Miles sheltering wind and `spectral_mean`), `CapillaryGravityNLS`, `WiltonRipple` (with finite-depth Hamiltonian coupling and `wilton_wavenumber`) and `LongShortResonance` (restoring the Stokes mass-transport contribution `k J / 2` omitted from Eqs. (4.10) and (4.13) of Djordjevic and Redekopp, 1977).
- Follow unidirectional temporal waves in metres with `DyachenkoZakharov`, `Zakharov` and `Dysthe`, and dimensionless seas with `CubicSchroedinger` and `MajdaMcLaughlinTabak`, sharing `coefficients`, `envelope`, `surface_elevation`, `surface_potential`, `steepness`, `random_sea`, `evolve!`, `reverse_flow!`, `conserved_quantities`, `budget`, `transfer`, `frequency`, `sideband_growth`, `interaction` and `breather`.
- Ship four progressive, assertion-checked five-act tutorials covering focusing and model choice, two-dimensional oblique instability and shoaling, crossing seas and currents, and wind, viscosity and quadratic resonances, synchronized between online pages and the Typst manual.
