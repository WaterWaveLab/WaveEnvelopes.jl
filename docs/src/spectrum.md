<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->
# Read a spectrum and a flux

Distinguish a power law from a transfer of action towards long or short waves. The theory of weak turbulence predicts such laws, the spectra of Kolmogorov and Zakharov ([Zakharov1992](@cite), pp. 86 and 95; [Nazarenko2011](@cite), pp. 58–59), for a flux through a wide range without forcing or damping.

## Count both signs

Average `abs2.(a)` over equally spaced times after the transient. Divide by `Δk = 2π/ℓ` for a density. A plot of the mean of the two signs shows power per direction. Use their sum to count both. For irregular samples weight by the elapsed times.

## Measure the flux

The entries of [`transfer`](@ref) are the rates at which the interaction changes the individual powers. Average them before summing over a band. A positive outward flux means a loss from the inner band. Weight the entries by `p.ω` for quadratic energy. The quartic term also exchanges energy with the waves.

[flux](@example)

This shorter experiment moves the high sink of the [published sea](repeat.md) to a grid with 511 waves. Changing the sink changes the equation. Use the same Julia version and seed to repeat the draw. To compare solvers or Julia versions, save the initial coefficients before `evolve!` and give each run a fresh copy. See [small](@manual).

[The dotted line has slope minus one. Multiplying by wavenumber exposes curvature and the fall into the high sink.](@drawing:spectrum)

[slopes](@table)

The middle columns give slopes of log power against log wavenumber after averaging in time and folding `±k`. Each fit uses all integer wavenumbers in its interval. The last two columns are outward action fluxes. Both signs of λ feed both ends, in different proportions. A short run on 511 waves tests the diagnostic and the direction of flux, not a limiting exponent, because the inward sink curves the high end and slopes shift between intervals and seeds.

## Which slope should I expect?

For a local four-wave cascade the predicted slopes are `−1 + 2β/3` for energy and `−1 + (2β+α)/3` for action in the library convention, specialising [Zakharov1992](@cite), pp. 86 and 95, and following [Majda1997](@cite), p. 22, Eqs. (3.18)–(3.19), [Cai2001](@cite), p. 555, Eqs. (19)–(20), and [Zakharov2001](@cite), pp. 577 to 581, especially equations 4.7 and 4.8 (with the opposite sign for β). Here `α = 1/2` and `β = 0` give slopes `−1` and `−5/6`. The assumptions and signs in [powers](@manual) matter even for the default β. The manual derives the powers from the original integral. The printed fourth integral on p. 579 fails the equilibrium test `n(ω) = 1/ω`. At the default exponents [Majda1997](@cite), pp. 11 and 34, find a direct spectrum `|k|^(−3/4)` and question concentration on exact resonances. The observed power appears separately in [Cai2001](@cite), p. 555, Eq. (21), with `σ = β/4`. For `β = 0` and `λ = +1`, [Chibbaro2017](@cite), p. 052603-7, see intermittency at stronger interaction and [Hrabski2024](@cite), pp. 023184-1, 023184-2 and 023184-5, separate approaching the kinetic limit from widening the inertial range needed to recover the Kolmogorov constant.

## Where does the action go on 255 waves?

In this separate experiment growth acts at `6 ⩽ |k| ⩽ 9`. The linear frequencies are `p.ω` and the signed angular wavenumbers are `p.k`. Average over the second half of the run. Positive flux means that waves with `|k| < b` lose the indicated quantity to the interaction.

[cuts](@example)

The first assertion includes every wave. The interaction conserves total action, although it can exchange quadratic and quartic energy. The second assertion detects action moving both ways from the driven band. Other random seeds of this same 255-wave setup give about 0.09 to 0.19 units of action per unit time towards long waves and 0.5 to 0.6 towards short waves; change `Xoshiro(1)` to see the scatter.
