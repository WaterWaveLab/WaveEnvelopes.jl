<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->
# From a wavemaker to a shoal

Predict the time record at a downstream gauge from the signal at the paddle, and decide how much confidence to place in its largest crests.

The flume is 4 m deep. The paddle makes ten carrier cycles in 40 s, with a slow modulation that places neighbours at nine and eleven cycles. Give the waves room to exchange energy by keeping harmonics 7 to 13. After 30 m the fourth-order equation more than halves the difference from spatial Zakharov for this signal. See [fetch-shoaling](@manual) and repeat the comparison in [Tutorial 2](tutorial-flume.md).

[The left panel compares the complex free waves, including phase. All three relative flux changes stay below one part in ten to the fourteenth power. The right panel shows a single wave and the moments of 64 random wave records. The bed rises through the shaded interval. The random waves often exceed the steepness limit. Kurtosis continues to change on the flat top.](@drawing:shoaling)

Download the [flume differences and flux changes](@data:trackA_flume) and the [moments on the mild ramp](@data:trackA_ramp).

## Advance in metres

The period is in seconds and the nodes returned by [`surface_nodes`](@ref) are times within the record. A positive frequency has phase ``k x-\omega t``. The call [`solve_wavenumber`](@ref) inverts the gravity relation for depth in metres and angular frequency in rad/s. The inverse derivatives use the group speed ``c=\omega'(\kappa)`` at the carrier. Their derivation and the higher orders are in [inverse-dispersion](@manual).

```math
\omega^2=g k\tanh(k d),\quad k'(\omega_0)=\frac{1}{c},\quad k''(\omega_0)=-\frac{\omega''(\kappa)}{c^3}. \label{eq-fetch-inverse}
```

Use [`SpatialDysthe`](@ref) for a narrow band. Give the number of carrier cycles as `waves` and the odd number of harmonics as `modes`. For a prescribed free signal in metres use `signal=:real`. A bound component in the selected band will be mistaken for a free wave. An envelope in metres can instead be supplied with `signal=:envelope`.

```jldoctest
using WaveEnvelopes
tank = SpatialDysthe(period=40, waves=10, modes=7, depth=4)
inlet(t) = 0.25 * (1 + 0.4cospi(t/20)) * cospi(t/2)
a = coefficients(tank, inlet; signal=:real)
initial = conserved_quantities(tank, a)
evolve!(a, tank, 30; rtol=1e-12)
final = conserved_quantities(tank, a)
println(abs(final.action_flux/initial.action_flux - 1) < 1e-11)

# output
true
```

The cubic choice `order=3` uses the quadratic expansion of the inverse dispersion relation ``k(\omega)`` by default. The fourth-order default retains the exact linear phase and the first change in the nonlinear strength across the band. Both use the Stokes shift for a uniform train. A nonconstant group drives an additional current. Taking a very long group and setting its frequency difference to zero give different shifts. See [spatial-dysthe-sec](@manual).

The elevation choice `form=:elevation` follows [Lo1985](@cite), pp. 397–398, and [Kit2002](@cite), pp. 203–204. The default `form=:hamiltonian` uses the phase change of [Fedele2012d](@cite), p. 841, through fourth order. The finite-depth continuation and the phase convention are given in [fetch-gauge](@manual). On these spatial problems [`wavenumber`](@ref) and [`frequency`](@ref) both give the nonlinear phase rate in rad/m. For the constant-depth flume models, call [`sideband_growth`](@ref) as `sideband_growth(p, ω, Ω, a)` with frequency and separation in rad/s and amplitude in metres. The rate is in inverse metres. The two-neighbour calculation in [fetch-sidebands](@manual) extends [Trulsen1997](@cite), p. 363, Eqs. (2.21)–(2.24).

## Compare the same free wave

For a broader spectrum give [`SpatialZakharov`](@ref) the frequency indices directly, for example `modes=7:13`. Its [`envelope`](@ref) contains the full time phase. Multiply the narrow-band envelope by ``\exp(-i\omega_0 t)`` before taking the difference. Compare the resulting complex records on the same time grid.

Each frequency in the spatial equation of [Kit2002](@cite), p. 202, carries its own group speed. For free elevation coefficients ``A_j`` the flux amplitudes and interaction strength are

```math
a_j=\sqrt{\frac{g c_j}{2\omega_j}} A_j,\quad
\Lambda_{j123}=\frac{T_{\mathrm{sym}}}{\sqrt{c_j c_1 c_2 c_3}}. \label{eq-fetch-zakharov}
```

Matching four frequencies need not match their wavenumbers. The average over four choices of the distinguished wave extends the kernel of [Krasitskii1994](@cite), pp. 7–8 and 11, away from its original constraint. This choice preserves the pair symmetries. Other continuations are possible. See [spatial-zakharov-sec](@manual).

In the absence of damping both Hamiltonian models preserve ``\sum_j\lvert a_j\rvert^2``, ``\sum_j\omega_j\lvert a_j\rvert^2`` and the spatial Hamiltonian. The call [`conserved_quantities`](@ref) names these `action_flux`, `momentum_flux` and `energy_flux`. Hamiltonian Dysthe stores ``a_j=\sqrt{c}A_j``. The elevation form stores ``a_j=A_j`` and reports only `action_flux`, the mean squared envelope in m². Compare each flux with its own inlet value. See [fetch-invariants](@manual).

## Follow a rising bed

Give [`ShoalingDysthe`](@ref) a positive depth or a function of fetch in metres. The calls [`bathymetry`](@ref) and [`local_wavenumber`](@ref) return the depth and carrier wavenumber at a chosen station. For a prescribed envelope use `coefficients(p, A; x=x0, signal=:envelope)`. After `evolve!(a, p, (x0, x1))` use `envelope(p, a; x=x1)`. Omitting `x` applies the group speed at the origin.

The action balance of [Djordjevic1978](@cite), pp. 953–954, removes the change in amplitude due to the changing group speed. For one wave [`shoaling_factor`](@ref) gives the ratio

```math
B=\sqrt{c(x)} A,\quad
\frac{\lvert A(x_1)\rvert}{\lvert A(x_0)\rvert}=\sqrt{\frac{c(x_0)}{c(x_1)}}. \label{eq-fetch-shoaling}
```

Without damping the equation conserves both the action flux ``N=\sum_j\lvert B_j\rvert^2`` and the momentum flux ``M=\sum_j\omega_j\lvert B_j\rvert^2``. The frequencies stay fixed as depth changes. The spatial Hamiltonian can vary. The default variable-bed relaxation of [Ketcheson2019](@cite), pp. 2853–2854, enforces only the action-flux norm to rounding accuracy. The call `conserved_quantities(p, a; x=x1)` returns only `action_flux`. The state already includes the local scale. See [shoaling-sec](@manual).

The single-wave ratio tends formally to Green's law in shallow water. At intermediate depth the group speed can increase as the bed rises. On the plotted ramp a single wave shrinks to 0.913 of its initial amplitude.

## Decide what the gauge measures

The default strict choice rejects a local relative depth below 0.5 or a slope ratio ``\lvert d'\rvert/(\kappa d)>0.1``. On a mild slope reconstruct [`surface_elevation`](@ref) with `level=:zeng` for the potential contribution to the level in [Zeng2012](@cite), p. 633, Eq. (16). The choice `level=:bernoulli` also includes the local pressure correction. These are the respective defaults at orders three and four. The correction vanishes for a single wave and lowers the largest groups.

The narrow-band reconstruction of [Shemer2008a](@cite), p. 933, Eqs. (11)–(16), adds a bound second harmonic proportional to the square of the envelope. For `SpatialZakharov` each pair of free waves contributes at its sum and difference frequencies. The pair equations in [bound-pair](@manual) give the coefficients derived in [fetch-bound-pair](@manual).

On the ramp of [Zeng2012](@cite), pp. 634–635, Figs. 6–7, use an incident envelope root mean square of 0.1 in scaled units. The skewness falls from 0.342 to 0.189 and recovers to 0.211 in the 64 records. Ordinary kurtosis falls from 5.471 to 3.498 and then to 2.533. The measurements at scaled fetch 0, 200 and 600 show why depth alone cannot determine either statistic.

The ramp is mild but the waves are often steep. The plotted comparison allows steepness above 0.35. At the inlet and 61 stations, 63 of the 64 records exceed that limit at least once. Reducing the incident root mean square to 0.04 with the same phases keeps the sampled maximum at 0.218. With the strict limits active, skewness still dips and recovers, from 0.109 to 0.084 and then 0.088. Kurtosis falls from 4.158 to 3.770 and then 2.739.

The [steep-bar comparison](@data:trackA_bar) deliberately goes outside the slope limit. For run 3, [Trulsen2019](@cite), p. R2-4, Table 1, reports a deep-side significant height of 2.5 cm averaged over the upstream gauges, excluding the slope edges. We use that average as the prescribed inlet height. Between the foot and 0.6 m onto the bar the cubic prediction of skewness rises from 0.0529 to 0.0607 with the potential alone. It falls from 0.0497 to −0.0087 with the pressure correction. Ordinary kurtosis reaches about 3.09 at the second station in either case. The measured peaks in [Trulsen2019](@cite), Figs. 4–5, are about 0.8 and 4.2. Higher-order calculations in [Lawrence2021b](@cite), Fig. 8, reach about 0.7 and 3.8. These peaks are estimates from the plots. A local bound harmonic and a mean level tied to the instantaneous group cannot travel independently after a sudden depth change. See [shoaling-limits](@manual) for the paired comparison and its limitations.

[fetch](@notation)
