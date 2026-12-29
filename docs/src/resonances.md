<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->
# Wind, viscosity and capillary–gravity resonance

Use the spectral budget to identify a downshift, then compare two detunings to decide whether a second wave must evolve independently.

A viscous train loses its shortest waves first. A resonant train can lose most of its fundamental and recover it without external input. The measurements that distinguish these mechanisms are a centred spectral moment and a weighted sum of two intensities. See [forcing-resonances](@manual).

[At fixed relative depth kd = 2 the frequency and speed gaps vanish at different tensions. At right an exactly matched deep-water fundamental and its second harmonic exchange intensity over a full cycle. The two plotted contributions sum to a constant.](@drawing:resonances)

The [two signed gaps](@data:trackB_gaps) are ``\omega(2k)/\omega(k)-2`` and ``c^2/(gd)-1``. The [harmonic intensities](@data:trackB_exchange) are divided by the incident fundamental intensity, with the second weighted by two.

## Measure the change of spectral mean

Give [`ViscousWindDysthe`](@ref) a kinematic `viscosity` in m²/s, `wind_speed` in m/s, and air and water densities in kg/m³. The surface amplitude in metres includes its fast phase. At each positive physical wavenumber ``j=k+q``, let ``w`` be the intrinsic angular frequency and ``c_p=w/j`` the phase speed. The gain and loss in reciprocal seconds are amplitude rates,

```math
G(j)=\frac{s_J\rho_a}{2\rho_w}w\max(0,U_w/c_p-1)^2, \quad L(j)=2\nu j^2. \label{eq-res-gain}
```

The sheltering pressure follows [Manna2014](@cite), Eq. (1), with wind input switched off below phase speed. The same rule at finite depth is a closure. The atmospheric profile calculation of [KHARIF2010](@cite), pp. 140–143, reproduced in [Thomas2012a](@cite), needs further inputs. The gain convention is discussed in [Onorato2012](@cite), p. 3058.

The loss of [Dias2007](@cite), p. 1301, contains the selective term ``4\nu kq`` of the temporal equation of [Carter2016](@cite), Eq. (7), and the remainder ``2\nu q^2``. The induced current at fourth order is inviscid. Choose `order=3` for finite depth. The sideband rate freezes the present amplitude. A positive rate can disappear as the train decays, as in [Segur2005](@cite), pp. 231–233, Eqs. (2.1)–(2.11b).

With ``P_j=\lvert a_j\rvert^2`` and ``I=\sum_j P_j>0``, the call [`spectral_mean`](@ref) returns the mean wavenumber in rad/m. The call [`budget`](@ref) separates the contributions to both derivatives,

```math
\bar{j}=\frac{\sum_j jP_j}{I}, \quad
\frac{d\bar{j}}{dt}=\frac{1}{I}\sum_j (j-\bar{j})\frac{dP_j}{dt}. \label{eq-res-mean}
```

Subtract `damping` from `growth` and add `nonlinear` for the mean rate. The nonlinear action rate vanishes. A viscous spectrum with at least two occupied lines has a strictly negative viscous contribution to the mean rate, since each pair contributes a factor ``(j-l)^2(j+l)`` to the loss. See [viscous-wind](@manual) for the proof. The mean of a flat surface is undefined. The two shifts measured after 40 s in [Tutorial 4](tutorial-resonances.md) show the effect of wind over that interval. Neither result by itself establishes a permanent shift.

## Check for two different resonances

For [`CapillaryGravityNLS`](@ref) the default tension is 0.0728 N/m and the density is 1000 kg/m³. Put ``\tau=\sigma/\rho``. Compute the carrier frequency, group velocity and curvature from

```math
\omega^2=(g+\tau k^2)k\tanh(kd), \quad c=\omega'(k), \quad \alpha=\omega''(k)/2. \label{eq-res-wave}
```

Use quadratic dispersion or `dispersion=:exact`. Read the group coefficient `p.β` in 1/(m² s). Its nonlinear response is ``\beta\lvert A\rvert^2 A``. The formulas of [Djordjevic1977](@cite), pp. 704–707, and the deep limit in [Hogan1985](@cite), pp. 363–364, lead to [capillary-gravity](@manual). With ``G=g+\tau k^2``, ``r=\mathrm{sech}^2(kd)`` and ``c_p=\omega/k`` the mean-flow subtraction inside the coefficient is

```math
M=\frac{8}{gd-c^2}\left(\frac{gc_p^2}{G}+c_pcr+\frac{dGr^2}{4}\right). \label{eq-res-return}
```

The factor one quarter comes from squaring the source after eliminating the potential. At zero tension it is required for agreement with [Hasimoto1972](@cite), p. 807, Eq. (4.7). The longitudinal derivation in [djordjevic-correction](@manual) and the planar calculation in [ds-djordjevic-erratum](@manual) resolve the differing printed factors in Eqs. (2.12), (2.14) and (2.17) of the capillary paper.

Compare ``\lvert\omega(2k)-2\omega(k)\rvert/\omega(k)`` and ``\lvert c^2/(gd)-1\rvert`` with 0.05. The first small gap calls for a free harmonic. The second calls for a real long wave. These margins select a model before division by zero becomes an issue.

## Follow the two harmonics

Use [`wilton_wavenumber`](@ref) to set the length of [`WiltonRipple`](@ref). A positive root exists at finite depth if ``gd^2>3\tau``. The deep root ``k_W=\sqrt{g/(2\tau)}`` gives a wavelength of about 2.42 cm with the default fluid. The keyword `detuning` adds an angular frequency in rad/s to the second harmonic.

Pass `z = coefficients(p, A0, B0)` and read `A, B = envelope(p, z)`. Both fields include their fast rotations. Their surface is the real part of ``A e^{ikx}+B e^{2ikx}``. Write ``J_j=(g+\tau(jk)^2)/(2\omega(jk))``. The conserved quantity `manley_rowe` is

```math
E_{\mathrm{MR}}=\langle\lvert A\rvert^2+2(J_2/J_1)\lvert B\rvert^2\rangle. \label{eq-res-wilton}
```

The second weight `p.weight` includes the factor two. The sum in m² is a weighted action, proportional to the linear energy for uniform waves at matching. The Hamiltonian also contains an interaction term. At exact deep-water resonance the weight is two. Start the uniform waves in phase at ``A=a`` and ``B=a/\sqrt{40}``. The first fundamental minimum is ``\lvert A\rvert^2=a^2/4``, and the second intensity then reaches ``2a^2/5``. Periodic intensity exchange needs two nondegenerate turning points. An elliptic integral gives the return time here. Starting with a vanishing second harmonic gives a double root and infinite return time. See [McGoldrick1970](@cite), pp. 195–198, and [wilton-ripples](@manual) for the finite-depth energy and turning points.

## Follow a short group over a long depression

Use [`LongShortResonance`](@ref) near speed matching. The first column holds a short amplitude in the group frame without its carrier rotation. The second holds the Fourier coefficients of a real elevation ``L``. Use `z = coefficients(p, A0, L0)` with real `L0` so that the second column is Hermitian. Read `A, L = envelope(p, z)` and supply `time=t` in seconds to [`surface_elevation`](@ref) to restore the phase.

The interaction in [Djordjevic1977](@cite), pp. 710–711, with relative transport as in [Benney1977](@cite), pp. 88–90, has the form of [Yajima1976](@cite) and [Ablowitz1981](@cite), p. 97. Write ``c_L=\sqrt{gd}``. In the short-wave group frame the equations are

```math
i A_t+\alpha A_{xx}=\gamma AL, \quad L_t+v L_x=-\mu(\lvert A\rvert^2)_x, \quad v=c_L-c. \label{eq-res-pair}
```

Read `p.drift` in m/s for ``v``, `p.α` in m²/s, `p.γ` in 1/(m s) and `p.μ` in 1/s. The last two coefficients use ``J=G/(2\omega)``, ``ℓ=k^2rJ`` and ``E=k+cℓ/g``.

### Why the long-wave drive contains a transport term

Let ``I=\lvert A\rvert^2``. The positive harmonics of elevation and horizontal velocity are ``A/2`` and ``kJA``. Their mean product adds ``kJI`` to the mass flux. The quadratic term in Bernoulli's condition is ``k^2 r J^2 I=ℓ J I``. Thus the laboratory mean level and velocity satisfy

```math
(\eta_0)_t+dU_x=-kJ I_x,\quad U_t+g(\eta_0)_x=-ℓ J I_x. \label{eq-res-balances}
```

Multiply the second equation by ``c_L/g``, add the first and halve. The forward elevation ``L=(\eta_0+c_L U/g)/2`` travels at ``c_L`` with source ``-J(k+c_Lℓ/g)I_x/2``. At matching, the short wave feels ``EU=gEL/c``. The two couplings are therefore

```math
\gamma=\frac{gE}{c},\quad
\mu=\frac{JE}{2}=\frac{c k^2 r J^2}{2g}+\frac{kJ}{2}. \label{eq-res-drive}
```

The first term of the drive is the printed result in elevation units. Equations (4.10) and (4.13) on p. 711 omit the Stokes transport ``kJ/2``. In the paper's potential units put ``a=-iJA`` and ``U=gL/c`` at matching. The corrected coefficient of ``-(\lvert a\rvert^2)_x`` in the equation for ``U_t`` is ``k^2r/2+gk/(2cJ)``. Multiplying by ``E`` gives the corrected coefficient for ``B=EU``.

An independent check comes from the scalar cubic. Completing the square in the mean subtraction gives ``M=2r^2G/g+8g(c_p E/k)^2/(G(gd-c^2))``. The cubic subtracts ``\omega k^2 M/(16\tanh^2(kd))``. Using ``\omega^2=Gk\tanh(kd)`` and ``gd-c^2=(c_L+c)v`` therefore gives

```math
\beta_{\mathrm{sing}}=-\frac{gJE^2}{(c_L+c)v},\quad
\lim_{v\to 0}(-v\beta)=\frac{gJE^2}{2c}=\gamma\mu. \label{eq-res-residue}
```

Here the harmonic stays off resonance. For a steady localised group at nonzero drift, integration gives ``L=-\mu I/v`` and hence the cubic contribution ``-\gamma\mu/v``. This recovers the same drive. The limit fixes the leading coefficient at matching. For small detuning the model continues these expressions at the local group speed. See [long-short-transport](@manual) for the derivation.

### When the pair can stand still

A localised pulse of speed ``V`` satisfies ``(v-V)L=-\mu\lvert A\rvert^2``. With positive curvature a bright short wave over a depression requires ``V<v``. A stationary pulse needs positive mismatch. At exact matching the pulse travels backwards relative to the group. See [long-short](@manual) for the analytic profiles, momentum and energy. Try both speeds in [Tutorial 4](tutorial-resonances.md).

[resonances](@notation)
