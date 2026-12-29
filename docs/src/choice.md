<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->
# Choose an equation for waves in metres

Start with one wave group, change the equation and compare the predicted surface at the same time and place. The examples in [choose-equation](@manual) show why the duration and the shortest waves retained can change the answer.

## Put the same waves into two equations

Take a 50 m carrier in a periodic interval of 2000 m. The two neighbours have one tenth of the carrier amplitude each. All three waves line up at the origin, so the initial peak free amplitude is 1.2 × 0.06 × 50/(2π) m, about 57 cm.

[compare](@example)

The last line compares the two predicted elevations after 70 periods. It divides their distance by the norm of the Zakharov prediction. Agreement between them cannot measure their error against the water.

The call [`coefficients`](@ref) with three arguments `q, p, a` takes the free waves of `p` in `a` to the convention of `q`. Each common mode keeps its phase and free amplitude in metres. Both problems need the same period, depth, gravity and scalar type. The carrier, band and surface grid can differ. New modes start at zero. The default warns when the target loses more than one per cent of the free elevation variance and refuses losses above ten per cent. Use `regime_check=:warn` on the target to allow a larger loss with a warning.

For a measured elevation and velocity potential use `coefficients(p, η, Ψ)` on [`surface_nodes`](@ref). Measure the elevation from the mean level in metres and the potential in m²/s. Use [`surface_elevation`](@ref) to recover the surface with bound waves. See [match-waves](@manual) for the distinction between canonical amplitudes and metres.

## Can a small wave matter?

Suppose a forecast needs the surface to within five per cent in relative root mean square. Add a 20 m wave of amplitude 4 cm to a group with a 50 m carrier. The shorter wave carries just 0.62 per cent of the free elevation variance. Can we drop it?

[filter](@example)

The first part makes synthetic measurements of elevation `η` in metres and surface potential `Ψ` in m²/s. Keep the same 1201 surface nodes in both runs so each difference compares the same positions. The first assertion checks that the measurements recover the initial coefficients. The second checks that transferring those coefficients to `cut` agrees with reading the measurements directly into `cut`. Both routes discard mode 100. The library gives no warning because the loss of variance is below one per cent.

Each percentage divides the norm of the difference by the norm of the second surface in `gap_pct`. The first two lines use the full surface as reference, initially and after twenty carrier periods. Both miss the five per cent target. The last line uses `late` as reference and compares two ways to keep modes 1 to 79. The early cut removes the short waves before they can interact with the group. The late cut lets them interact for twenty periods. The smaller difference measures what changed in the retained waves. Both runs use Zakharov, so this tests the cutoff only.

Try `modes=1:120` in `cut`. The short wave now fits and the initial discrepancy drops to roundoff. After twenty periods the difference from the full surface is still about 0.054 per cent. Interactions can create waves beyond mode 120. See [cut-band](@manual) for the square root that explains the first result.

## Decide how accurate the prediction must be

[The error in elevation grows over seventy periods. At a five per cent tolerance the cubic approximation suffices longer for the gentler group. The vertical scale is logarithmic.](@drawing:choice)

[The surface of the steeper group after forty and seventy periods. The origin moves 25 m per period. The cubic equation misses the position of the largest crests.](@drawing:profiles)

After 70 periods the highest sampled elevations are 1.50 m in the water and 1.47 m with the cubic equation. The latter misses the position of the largest crests, giving an error of 82 per cent over the whole surface.

The following entries are percentages. Each compares the elevation with a calculation of the full Euler equations in conformal coordinates ([Dyachenko1996a](@cite), pp. 76–77; [Choi1999](@cite), pp. 757–758; [Li2004](@cite), pp. 306–308) at the same 601 points, without shifting the crests. The two groups have carrier steepness 0.06 and 0.10. They run for 70 periods. The sea uses the JONSWAP frequency spectrum of [Hasselmann1973](@cite), pp. 32 and 37, Eqs. (2.4.1)–(2.4.2) and (2.4.5), with the equilibrium tail of [Phillips1958](@cite), p. 430, Eqs. (5)–(6). For `r = k/κ` the deep-water law `f/fₚ = √r` gives `f⁻⁵ df/dk ∝ k⁻³` and the cutoff `exp(−1.25/r²)`. The same tail follows by including the radial factor `k` in the two-dimensional `k⁻⁴` density. Both 40-period runs use this deep-water shape with the same phases, one on deep water and one over 16 m. All equations keep waves 1 to 79. A dot marks a deep-water equation.

[choice](@table)

The row Dysthe uses the Hamiltonian form of [Gramstad2011](@cite), p. 417, built on [Dysthe1979](@cite), and Zakharov uses the four-wave equation of [Zakharov1968](@cite) with the symmetric kernel of [Krasitskii1994](@cite), p. 11, while the compact rows follow [Dyachenko2011](@cite) and [Dyachenko2017](@cite). Elevation uses `form=:elevation` on deep water ([Trulsen2000](@cite), p. 2434). For the Schrödinger row use `order=3`. This changes the default dispersion from exact to quadratic about the carrier (`dispersion=2`). For Cubic exact keep `order=3` and add `dispersion=:exact`. Linear propagates the free modes independently. See [compare-crests](@manual) and [short-waves](@manual) for the error and the spectrum.

## Leave space for shorter waves

[The elevation error of Zakharov after 40 periods falls to about 0.4 per cent as the upper cutoff moves beyond the input spectrum. The right panel compares with 200 waves.](@drawing:cutoff)

Exact linear dispersion does not make the interaction accurate far from the carrier. For example, at half the carrier wavenumber on deep water, the Hamiltonian Dysthe approximation gives a negative strength for a wave with itself. The exact strength is positive. See [short-waves](@manual).

For swell compare [`Dysthe`](@ref) and [`Zakharov`](@ref) over the required duration. For a broader sea begin with Zakharov and increase the upper cutoff. Here `modes=1:200` leaves space for waves generated beyond mode 79. Use at least 1201 surface points for that band, or omit `points` to let the library choose. A wide sea over a bed can generate backward waves that the library omits.

The next table reports relative changes as fractions. The reference calculation adapts the filter of [Hou2007](@cite), p. 382, Eq. (5), who filter the solution with power 36. Here `r = |k|/kₘₐₓ`. The solver filters the rates by `exp(−36r¹²)` and separately damps the state at `√(g kₘₐₓ) r¹⁶/2`. It uses the eighth-order integrating-factor pair `LawsonVerner(8)` ([Lawson1967](@cite); [Verner1978](@cite), pp. 786–789). Water grid and Water time vary the number of nodes and time tolerance separately. Energy gives the relative drift in the water calculation. Model time tightens each model tolerance. Surface doubles the grid used to reconstruct the final elevation from 79 Zakharov modes. See [water-comparison](@manual) for the equations, settings and limitations.

[refinement](@table)

## Follow two packets

[Two packets pass through each other. The image shows the computed free amplitude in millimetres in a frame moving at the average of their speeds.](@drawing:encounter)

The calculation uses [`breather`](@ref) twice in the compact form of [`DyachenkoZakharov`](@ref) with the parameters of [Dyachenko2013a](@cite), p. 3208. The largest sampled free amplitude is 1.89 mm at about 442 s. The changes below compare 256 and 384 modes, then two time tolerances. The drift of total action cannot establish an elastic collision. See [encounter](@manual).

[encounter](@table)

## Check the projection

[The maximum of the stationary solution at frequency one settles near 1.128 with positive waves. Allowing all signs gives a different peak at every cutoff.](@drawing:projection)

An offset below the carrier is allowed while the physical wavenumber stays positive. A separate experiment removes that restriction in the stationary equation of [Fedele2012](@cite), p. 648, Eq. (2.3), with quadratic dispersion. The iteration adapts the quadratic stabilisation of [Petviashvili1976](@cite), p. 258, Eqs. (10)–(12), with the cubic exponent analysed in [Pelinovsky2004](@cite), pp. 1111–1112 and 1116. Each linear denominator and the normalising ratio must remain finite and positive. The peak is dimensionless. The experiment takes Eq. (2.3) directly, since the scaling printed in Eq. (2.1) gives an extra factor of ε² in the cubic term when applied to Eq. (1.1). The two nonlocal terms of Eq. (2.3) give a combined first-order mean-flow coefficient of `−ε`. Equations (2.7) and (2.9) print `−ε/2`. Even for a single Fourier mode, the cubic strength changes sign at zero. At cutoff 4096 the excluded share measures the squared Fourier norm in nonpositive modes as a fraction of the total. The tail measures the norm in the outer fifth relative to the whole. A small residual alone cannot establish a peaked solution. See [project-packet](@manual).

[projection](@table)

The first three tails are at double-precision roundoff. At 356-bit working precision they fell below `10⁻⁹⁰` while the fourth remained near `0.00188546` at the same residual tolerance of `10⁻⁹`.
