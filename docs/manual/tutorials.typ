// Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
#import "/WaterWaveDocs/manual.typ": *
#pagebreak(weak:true)
= Five worked tutorials <tutorials>

What would a gauge record when a wave group focuses, crosses a slope, meets a current or exchanges energy with a second harmonic? How much action reaches the short waves when a random force feeds only four modes? The figures follow the waves at selected instants or stations. The online tutorials show the motion between them.

Run the five parts of each tutorial in order in a fresh Julia session with `WaveEnvelopes`, `LinearAlgebra`, `Random` and `WaterWaveBase`. The ordering of Fourier modes depends on the model. Use #name("envelope") to recover the envelope on the grid and #name("surface_elevation") to reconstruct the water surface.

== Focusing, model choice and band cutoffs <tutorial-focusing>

*Check the exact breather baseline.* Start with the focusing cubic Schrödinger equation of #cite(<Zakharov1968>, supplement:[pp. 192–193]) on the periodic interval $L = sqrt(2) pi$. For a uniform wave of unit amplitude perturbed at wavenumber $K = sqrt(2)$, linear stability theory (@band and #cite(<Benjamin1967a>, supplement:[p. 428])) predicts the exact maximum growth rate $g_s = 1$. The periodic breather of #cite(<Akhmediev1986>, supplement:[p. 1090, equation (11)]) evolves from a nearly uniform background at $t = -2$ to an exact peak modulus $1 + sqrt(2) approx 2.414214$ at $(x, t) = (0, 0)$.

#example("tut_focusing-1")

For the periodic wave on 63 points, the sideband growth rate matches unity to thirteen digits. At relative tolerance $10^(-10)$ the peak reaches $2.414214$ with maximum nodal error $4.7 times 10^(-12)$. The changes in action and energy stay below $10^(-10)$.

What would a single focusing event look like? In the time units of this equation the rational solution of #cite(<Peregrine1983>, supplement:[p. 27, equation (6.7)]) reads $ψ(x,t)=e^(i t)(1-(4(1+2i t))/(1+4x^2+4t^2))$. At time −2 sample it on 2047 points between −48 and 48. Repeat this interval periodically so that the distant tails meet. Up to time 2 the maximum complex error against the solution on the line stays below $10^(-6)$ on the displayed grid.

#drawing("tut_breathers", placement:none, width:98%, caption:[The periodic breather focuses at equally spaced positions. The Peregrine pulse reaches three times the background at a single point. Both maps use the same scale for the modulus.]) <fig-tut_breathers>

*Compare NLS, Dysthe and Zakharov in metres.* Take a physical 50 m carrier wave in a 2000 m periodic box at carrier steepness $kappa a = 0.10$, modulated by ten per cent sidebands at modes 36 and 44. Transferring the free waves across all four physical equations through #name("coefficients") keeps their initial bound-harmonic surfaces identical. Compare cubic Schrödinger (`Dysthe` with `order=3`, quadratic linear dispersion), fourth-order Hamiltonian #name("Dysthe") following #cite(<Gramstad2011>, supplement:[p. 417]) and #cite(<Trulsen2000>, supplement:[p. 2433]), super-compact #name("DyachenkoZakharov") of #cite(<Dyachenko2017>, supplement:[p. 669]), and reduced #name("Zakharov") following #cite(<Zakharov1968>, supplement:[p. 192]) and #cite(<Krasitskii1994>, supplement:[p. 11]) after forty carrier periods.

#example("tut_focusing-2")

#animation("tut_focus_motion", placement:none, width:98%, caption:[The isolated pulse at left reaches its peak at time zero. Compare the separate wave group at right initially and after twenty and forty carrier periods. The Dysthe squares follow the Zakharov crests as cubic NLS slips out of phase. (Animated on the online tutorial page.)]) <fig-tut_focus_motion>

#drawing("tut_focusing", width:100%, placement:none, caption:[The final elevations show the phase error after forty periods. The depth sweep at right holds the sideband offset at 1.5 per cent of the carrier wavenumber and the steepness at 0.08. The dotted vertical line marks the long-wave threshold.]) <fig-tut_focusing>

After forty periods, the cubic approximation deviates by $17.93$ per cent in root mean square from reduced Zakharov because it alters both linear dispersion and the nonlinear speed of the envelope peak (@ahead). Fourth-order Hamiltonian Dysthe cuts the elevation discrepancy to $0.81$ per cent, and super-compact Zakharov agrees to $0.0004$ per cent.

*Trigger regime guards and a silent band cutoff.* Weakly nonlinear envelope equations fail in two distinct ways. Gross depth or steepness violations ($kappa d < 0.5$, or $kappa a > 0.35$ approaching the limiting steepness near $0.44$ found by #cite(<Williams1981>, supplement:[p. 140])) raise `RegimeValidityError` immediately under default `regime_check = :strict`. In contrast, truncating a weak high-wavenumber component ($0.04$ m at mode 100 carrying only $0.62$ per cent of free elevation variance) triggers no variance alarm when re-initialised on modes 1 to 79, yet the relative root mean square elevation error scales as the square root of the omitted variance fraction, giving $7.9$ per cent at $t = 0$ and $7.92$ per cent after twenty periods (@cut-band).

#example("tut_focusing-3")

*Raise the cutoff and check the surface round trip.* Extending the spectral cutoff to modes 1 through 120 captures the 20 m component cleanly. Recovering free modes from synthetic surface elevation $eta$ and velocity potential $psi$ via the inverted canonical transformation of #cite(<Craig2016a>, supplement:[Theorem 3.9]) reproduces the initial surface at $t = 0$ to below $10^(-10)$ per cent, conserves Hamiltonian energy to nine digits over twenty periods and cuts the twenty-period elevation error against the 160-mode reference to $0.0515$ per cent.

#example("tut_focusing-4")

#drawing("tut_cutoff", placement:none, width:98%, caption:[The first 200 m of the initial surface conceal a 20 m ripple. Subtracting the input reveals ten oscillations in the error with 79 modes. Raising the cutoff to 120 removes them at this scale.]) <fig-tut_cutoff>

*Cross the finite-depth threshold with a continuous diagnostic.* The exact finite-depth focusing–defocusing long-wave threshold lies in $(1.362782, 1.362783)$ (@deep-enough; rounded to $1.36$ by #cite(<Whitham1967>, supplement:[p. 410]) and reported by #cite(<Benjamin1967a>, supplement:[p. 429]), with the cubic finite-depth coefficient in #cite(<Hasimoto1972>, supplement:[p. 807, equation (4.7)])). Evaluating the continuum diagnostic #name("sideband_growth") at $K = 0.015 kappa$ ($0.6$ box spacings) across $kappa d in {1.0, 1.30, 1.45, 2.5, infinity}$ switches cleanly from zero below the threshold to positive growth above it, while oblique two-dimensional modulations remain unstable.

#example("tut_focusing-5")

*Checklist for unidirectional temporal envelopes.* Express all lengths in metres and times in seconds with zero mean elevation, verify that $kappa d$ and the bound-to-free elevation share respect the regime guards, reserve spectral headroom above the shortest energetic wave, monitor action, momentum and energy drift well below the target elevation error, and switch to #name("DaveyStewartson"), #name("CrossingSeas") or #name("ShoalingDysthe") whenever directional spreading, crossing swells or variable bathymetry enter the problem.

#pagebreak(weak:true)
== From an oblique disturbance to a downstream gauge <tutorial-flume>

A flume can suppress an instability simply because it has no room for the growing disturbance. Begin in a basin and measure the growth of two oblique sidebands. Then ask how much of a wavemaker record survives a change of depth. Run the five parts in order in one Julia session. Time advances in the basin and fetch advances in the flume.

*Turn the disturbance.* Use the gravity wave in @fig-oblique. At relative depth 1.2 the collinear pair has no exponential growth. Adding transverse offsets of $±0.06$ rad/m puts the pair inside the growing sector of #cite(<Davey1974>,supplement:[p. 108, equations (3.7)–(3.9)]). The rate is given by @ds-growth.

The two equal real neighbours excite both growing and decaying solutions. Denote their amplitudes by $a_+$ and $a_-$ and the carrier by $a_0$. Measure the modulus of $a_+ overline(a_0)+a_0 overline(a_-)$. After removal of the common drift the sum of the two linear sidebands in @ds-oblique has zero initial derivative. The matrix in the equation for the time derivative is $-i$ times the matrix in @ds-oblique. Its square is $g_s^2$ times the identity. Hence the gain is $cosh(g_s t)$. A logarithm of the gain would underestimate the rate.

#example("tut_flume-1")

#drawing("tut_oblique", placement:none, width:98%, caption:[The stripes show departures of the envelope modulus from 0.1 m across the basin. On the same colour scale the oblique disturbance grows from 2 to about 5.56 micrometres.]) <fig-tut_oblique>

The gain at 1000 s is 2.780044. The inferred rate agrees with the linear prediction within one part per million. Action and Hamiltonian change by less than one part in ten billion. Compare the two momenta by absolute changes because they start near zero.

*Put three waves through one flume.* Prescribe @flume-input at the inlet of a flume 4 m deep. Use harmonics 7 through 13 for all three propagations. Restore the factor $exp(-i ω_0 t)$ to the narrow-band envelopes before comparing with the full time signal of @spatial-zakharov-sec. Divide the norm of each difference by the norm of the spatial Zakharov record. Measure each flux in @fetch-balances relative to its own inlet value.

#example("tut_flume-2")

For this group fourth order more than halves the difference at 30 m. The small changes of the conserved fluxes alone would not have revealed the discrepancy between records.

*Find where the assumptions fail.* A rise of 0.9 m concentrated around the foot of a bar gives $abs(d')\/(κ d)>0.1$ there. In a separate basin example, the group speed approaches that of a long wave and the longitudinal coefficient in @ds-current nearly vanishes. Require the strict choice to identify both causes.

#example("tut_flume-3")

A near-resonant long wave needs its own dynamics. For the steep bed we can change the geometry while keeping the total rise.

*Lengthen the slope.* Move its centre to 80 m and increase the length scale from 0.5 to 40 m. The depth stays above 3.1 m and @fetch-root gives $κ gt.eq.slant ω_0^2\/g$. Since $abs(d') lt.eq.slant 0.45\/40$, the slope ratio is below 0.05 everywhere. Predict the amplitude of one wave from @fetch-green. For the modulated group compare both choices of level in @fetch-level at the downstream gauge.

#example("tut_flume-4")

#animation("tut_shoaling", placement:none, width:98%, caption:[Compare the views at 0 and 1.6 s to follow a crest moving through the slower group. Halfway through the 40 s record the group is over the slope. The solid curve gives the Bernoulli surface and the dotted curve the envelope modulus. (Animated on the online tutorial page.)]) <fig-tut_shoaling>

#drawing("tut_flume",width:100%,placement:none,caption:[In the basin, the circles show the evolving beat of the carrier and the oblique pair against the linear prediction. In the separate flume experiment, the right panel subtracts the Bernoulli surface from the Zeng surface at 160 m.]) <fig-tut_flume>

The single-wave amplitude increases by about 0.61 per cent. For the group the largest difference in @fig-tut_flume is 2.16 mm. A correction of this kind can even reverse the sign of the skewness change on a steep bar, as in @tab-fetch-bar.

*Remove the slope.* At six depths put the computed wavenumber back into @fetch-root and divide the residual by the squared frequency. Then choose a flat bed 4 m deep. Advance both descriptions through 120 identical steps of 0.25 m and compare every final coefficient.

#example("tut_flume-5")

*Before moving to another flume.* First, specify the time window in seconds and gauge positions in metres. Second, choose a box and band that contain the intended neighbours and leave room for new frequencies. Third, check the local depth, slope and resonance margins along the path. Fourth, compare the conserved fluxes and repeat the propagation with shorter steps and a wider band. Finally, state which surface the gauge is meant to see and seek independent measurements before using a steep-bar prediction for extreme crests.

#pagebreak(weak:true)
== Crossing seas, shear and opposing currents <tutorial-ocean>

*Separate two angles.* The argument of `CrossingSeas` is the full angle. On deep water the dispersion along the bisector vanishes at a half-angle of $35.264°$, while the coupling of #cite(<Gramstad2011a>, supplement:[p. 062102-8]) vanishes at $46.017°$. At a full angle of $60°$ seed the growing eigenvector of @ocean-quartic and measure its norm after twenty seconds. The predicted and observed rates both round to $0.002429161$ per second. A second difference of the intrinsic frequency checks the shear convention of @shear-curvature.

#example("tut_ocean-1")

#drawing("tut_crossing", placement:none, width:98%, caption:[The plan view shows the two carriers of amplitudes 12 and 8 cm before adding the disturbance. Their full angle of 60° corresponds to 30° on the right. As the angle increases, dispersion changes sign before coupling does.]) <fig-tut_crossing>

*Carry the elevation envelope downstream.* Remove the carrier rotation from the gauge signal. A pure 1 cm wave enters as `coefficients(p, 0.01)`. The collinear model reads even a real function as an envelope and has no `signal=:real` option. Check the modulated inlet peak of 0.066 m. Its temporal offsets are in rad/s, while the crossing perturbation in the first calculation has a spatial offset in rad/m. Use `fetch=x` to recover the field at each station.

For an opposing speed approaching 0.15 m/s, the root mean square amplitude grows by a factor of 1.540449 over 50 m. The action flux of @ocean-fetch-flux stays fixed to roundoff. Now replace the gauge record by a planar field in a lateral jet and compare the two choices in @lateral-jet.

#example("tut_ocean-2")

#drawing("tut_ocean", width:100%, placement:none, caption:[At left the sideband of wavenumber 0.1 rad/m stops growing under sufficiently negative vertical shear for amplitude 0.1 m. At right the Doppler jet preserves action. The shear-gradient term in the full equation first reduces the action and then restores part of it.]) <fig-tut_ocean>

*Find the end of the branch.* At the prescribed frequency and gravity, the forward group stops at a current of $-0.25$ m/s. No choice of warning level can restore this branch. The other examples in @crossing-seas concern the relative depth and the combined steepness of both trains.

#example("tut_ocean-3")

#animation("tut_blocking", placement:none, width:98%, caption:[The markers follow the gauge downstream. Only the bounded current carries the record shown at right, from 20 to 50 s of gauge time. For the linear current the square at 50 m marks the limiting speed of zero. (Animated on the online tutorial page.)]) <fig-tut_blocking>

*Return to a weaker current.* Advance through five successive reaches using absolute fetch and compare with a single passage. Fourth-order crossing waves require deep water. At finite depth choose the cubic interaction of @ocean-flow. The two actions, their sum, momentum and energy change by less than one part in a trillion in all three unforced comparisons.

#example("tut_ocean-4")

*Reach exact opposition.* The vector in @ocean-vector tends to $(1\/4,-3\/4)$ in the plane for the chosen units. On the common propagation line the measured growth falls from $0.004047248$ per second at cubic order to $0.003739181$ at fourth order.

#example("tut_ocean-5")

*Before using another record.* Choose the full angle and observation line. Separate the two bands and check their combined steepness. State the vertical sign and surface speed. Verify forward transport and the flux scaling at each station. Choose the order and jet approximation before comparing the resolved fields and their invariants.

#pagebreak(weak:true)
== Wind, viscosity and quadratic resonances <tutorial-resonances>

*Measure a spectral shift.* At a carrier of 1 rad/m with gravity 1 m/s², change the wind from 0.7 to 6 m/s. The mean wavenumber shift over forty seconds changes from $-0.0019606$ to $0.0011685$ rad/m. Two short advances give independent estimates of the action and centred moment rates in @wind-budget. Viscosity favours longer waves in both cases. These observations do not establish a permanent shift.

#example("tut_resonances-1")

#drawing("tut_wind", placement:none, width:98%, caption:[The same three spectral lines face two winds. At 0.7 m/s the shorter waves decay faster. At 6 m/s they grow faster. The rates at right give wind input minus viscous loss for each amplitude.]) <fig-tut_wind>

*Predict the first return.* A quartet with two nonzero differences recovers the gravity limit of @capillary-cubic. Next take fresh water with standard gravity. Two uniform harmonics of amplitudes $a$ and $a\/sqrt(40)$ start in phase at a fundamental wavelength of 2.42103 cm. The two turning points are nondegenerate and @wilton-exchange predicts an intensity period of 3.30554 s. Halfway through, the fundamental falls to $a^2\/4$ while the second reaches $2a^2\/5$. A vanishing initial second harmonic would give infinite return time.

#example("tut_resonances-2")

#animation("tut_exchange", placement:none, width:98%, caption:[The mean wavenumber shifts in opposite directions over 40 s. The separate Wilton calculation follows one intensity cycle in a frame moving at the linear phase speed. The bars show the fundamental intensity and twice the second harmonic intensity. Both return to their initial heights while the crests shift. (Animated on the online tutorial page.)]) <fig-tut_exchange>

*Identify the singular response.* At the Wilton root the second harmonic is free. In a separate scaled example with unit gravity and wavenumber and depth 2 m, solve for the tension giving equal group and long-wave speeds. The slope $h=2"sech"^2(2)$ in this calculation equals $2r$ in @capillary-root. The positive root gives $σ\/ρ≈0.8963354$ m³/s². The two failures of the scalar equation correspond to different denominators in @capillary-poles.

#example("tut_resonances-3")

*Keep a second field.* At 1 cm depth the weight of the second harmonic in @wilton-motion is 1.975829. For matched speeds use @long-short-pair. The Stokes flux adds $k J\/2$ to the drive in @long-short-drive. Including this transport gives a short-wave peak of 7.7735 mm. Compare both travelling fields with @long-short-pulse after ten seconds and follow their four invariants.

#example("tut_resonances-4")

#drawing("tut_resonances", width:100%, placement:none, caption:[At left the mean wavenumber falls in slow wind and rises in fast wind over forty seconds. At right the short modulus peaks at 7.77 mm over the long depression after ten seconds. The two profiles share a millimetre scale over the central 160 m about the moving peak.]) <fig-tut_resonances>

*Stop the group.* The stationary pair has positive mismatch 0.012273 m/s. At exact matching the travelling pair moves at $-0.009197$ m/s relative to the group. Both fields in each calculation agree with the analytic profiles to within two parts per billion in relative norm.

#example("tut_resonances-5")

*Before using another spectrum.* Set the fluid properties and gravity in consistent units. Compare wind with each phase speed. Distinguish the loss of action from a shift of the mean. Evaluate both detunings before choosing the second field. Check the frame and pulse velocity together, then compare both profiles as well as the invariants.

#pagebreak(weak:true)
== Random seas, forced balances, and wave-turbulence cascades <tutorial-mmt-turbulence>

Can a sea lose as much action as it receives and still send too little to the unforced waves? In this experiment the coarsest step balances the totals to within two per cent but misses about half the loss outside the driven band. All quantities are dimensionless. The figures use Julia 1.13.6. Random draws can change with the Julia version.

*Predict the action and reverse the sea.* Take the periodic interval of length $2π$ with 31 modes, frequency $sqrt(abs(k))$ and a local cubic interaction. The equation and invariants follow #cite(<Majda1997>, supplement:[pp. 11–12]). The signs follow #cite(<Zakharov2001>, supplement:[pp. 575–576]). Begin with $λ=+1$.

Give each of the modes $±2,±3$ action $0.01$. Opposite momenta cancel. With fixed moduli every draw has action $0.04$. With circular Gaussian coefficients this is the expected total and individual powers fluctuate. Compare #cite(<Longuet-Higgins1957>, supplement:[pp. 322–323]) and #cite(<Nazarenko2011>, supplement:[pp. 58–59]) with @draw.

#example("tut_mmt_turbulence-1")

The first leg must move the wave. The exact symmetry #name("reverse_flow!") conjugates the physical field. Advancing twice with a reversal after each leg tests the numerical return as well as the invariants in @grid. The unforced default uses the generalised integrating factor of #cite(<Krogstad2005>, supplement:[p. 81]).

*Feed four modes from rest.* Apply growth $0.025$ and independent noise of amplitude $0.06$ to the same four modes. Give every mode the amplitude loss $γ_k=0.25+(k\/13)^4$. The fourth power removes short waves rapidly. The gain and loss follow #cite(<Majda1997>, supplement:[p. 16, equation (2.11)]). We add noise separately.

At rest growth acts on zero. By the Itô formula of #cite(<Gardiner2004>, supplement:[pp. 83–84 and 96]), each noisy mode contributes $σ^2$ to the conditional mean action rate and $sqrt(abs(k))σ^2$ to the energy rate in @balances. Thus the predicted action input is $4 times 0.06^2 = 0.0144$.

#example("tut_mmt_turbulence-2")

With noise, use a fixed positive step. The default `LawsonDP54()` combines the integrating factor of #cite(<Lawson1967>, supplement:[pp. 372–373]) and the pair of #cite(<Dormand1980>, supplement:[p. 23]). The positive mean of #name("transfer") summed over $abs(k) gt.eq.slant 13$ measures action entering the short waves through interaction alone (@direction).

*Catch two misleading averages.* Sum $2γ_k abs(a_k)^2$ over every unforced mode, including long waves, to obtain the outer loss. At stationarity mean input balances total loss. This leaves the division of the loss among modes undetermined.

#drawing("tut_mmt_balance", placement:none, width:100%, caption:[The pale lines show rates on one path at step one quarter. Bold lines show cumulative means, with outer loss magnified 500 times at left. At right the squares compare total loss with input from time 20 to 180. The diamonds divide outer loss by its finest estimate. Bars show one standard error in the numerator. The paired symbols are offset for clarity.]) <fig-tut_mmt_balance>

Use seeds 1 to 64 and observe every four time units at every step size. Give the endpoints of each window half weight. Compute a mean on each path before estimating the standard error across paths. The same seed with a different step need not give the same noise history.

#block(breakable:false)[#example("tut_mmt_turbulence-3")]

Halving the step from four to two nearly doubles the outer loss. Even at step two the first four time units give only about a tenth of the late value. This early estimate uses just the two endpoints during filling.

#pagebreak(weak:true)
*Halve the step and move the window.* Compare times 20 to 100 with 100 to 180. Subtract mean net input from the change in action per unit time as in @residual. The endpoint change accounts for action stored during filling. Scale both residuals by the late mean input.

For a separate check, suppress interaction and growth. Give each independent mode the same decay $ν$ and noise $σ$. Rotation leaves power unchanged. The Ornstein–Uhlenbeck variance from rest is $σ^2(1-exp(-2ν t))\/(2ν)$ by #cite(<Gardiner2004>, supplement:[pp. 106–107, equations (4.4.22) and (4.4.29)]). Each power is exponential, so the standard error of the mean is the exact power divided by $sqrt(8191)$.

#example("tut_mmt_turbulence-4")

The two finest outer losses agree within the chosen fifteen per cent tolerance. The coarse discrepancy exceeds three times the sum of the two standard errors. For a tighter decision, add independent starts, lengthen the windows and repeat with closer observations.

#pagebreak(weak:true)
*Change only the sign in a stronger sea.* Raise the noise to $0.2$ for both signs. Use seed 2 and step $1\/16$ in each run. Compare focusing $λ=-1$ with defocusing $λ=+1$. The first ten time units of the focusing run show how the short waves appear.

Evaluate the same Fourier sum on four times as many points to locate narrow peaks. Omit the repeated endpoint from spatial means. Choose the largest sampled focusing peak between times 20 and 60, then inspect both waves at that time. To judge the whole interval, average the normalised spatial fourth moment $⟨abs(ψ)^4⟩_x \/ ⟨abs(ψ)^2⟩_x^2$ over all saved times in it.

#example("tut_mmt_turbulence-5")

*Before interpreting a cascade.* Report the periodic length, mode cutoff, forcing and damping bands, noise convention and seeds. Repeat on a wider grid at fixed physical wavenumbers. Refine the step and observation interval separately, compare disjoint windows and report uncertainty across starts. Measure the flux across several cuts as in @small before fitting a slope. This short band shows transfer but cannot establish an inertial-range exponent.

#animation("tut_mmt_cascade", placement:none, width:93%, caption:[The focusing sea starts at rest. Compare times 0.50 and 8.00. The dotted curve averages up to the last 32 samples. Action spreads from the ochre band at two and three to the purple sink at thirteen and above. The online animation starts with an empty spectrum because zero has no logarithm.]) <fig-tut_mmt_cascade>

#drawing("tut_mmt_focus_defocus", placement:none, width:97%, caption:[The square marks the selected focusing peak. The right panel averages the powers of opposite modes per direction over the full late interval. Both signs populate the short waves, with more action there for the focusing sign in this run.]) <fig-tut_mmt_focus_defocus>
