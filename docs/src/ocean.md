<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->
# Crossing seas, vertical shear and currents

Separate the growth of a disturbance in crossing swell from the increase in wave height caused by a slowing current.

A high crest at the intersection of two trains can arise from their phases alone. Measure the neighbouring Fourier modes to decide whether a disturbance grows. Along an opposing current, compare wave-action flux at the two gauges before interpreting a change in height. The derivations begin in [ocean-env](@manual).

[At left the dispersion along the bisector and the coupling of two deep-water trains vanish at different half-angles. At right the height of a uniform train increases as an opposing current slows the group. The curve ends before blocking.](@drawing:crossing_current)

The [angle sweep](@data:trackB_angles) gives the dispersion scaled by ``8k^2/\omega`` and the coupling ratio. The [current curve](@data:trackB_current) gives the amplitude relative to its value in still water.

## Choose a direction and a band for each train

Give [`CrossingSeas`](@ref) the **full angle** in radians. The figure uses the **half-angle**. Scalar `length` and `modes` keep the bisector coordinate, except at exact opposition where it keeps the common propagation line. A pair `length=(Lx,Ly)` and `modes=(Mx,My)` retains both dimensions. Use odd mode counts and well separated, narrow bands. The magnitude of each carrier is ``k=2\pi\,\mathrm{waves}/L_x``. The envelopes are periodic even if the projected carriers are incommensurate with the box.

The two amplitudes in metres include their fast rotation in time. Pass the fields as two separate arguments to `z = coefficients(p, A0, B0)`. The last axis selects the band. Recover the fields with `A, B = envelope(p, z)`. The call [`surface_elevation`](@ref) combines the free waves with their self harmonics and both the sum and difference waves. The reconstruction and the exact limit at opposition are in [crossing-seas](@manual).

For deep water put ``h=\cos(\theta/2)``, ``z=2h`` and ``\omega=\sqrt{gk}``. The quadratic dispersion along the bisector and the ratio of cross to self frequency shift per unit intensity are

```math
D_x = \frac{\omega(2-3h^2)}{8k^2}, \quad
\frac{2\zeta}{\xi} = -\frac{1}{8}\left(z^4-20z^2+48+\frac{8(z^2-4)^2}{z-4}\right). \label{eq-sea-angle}
```

The dispersion changes sign at a half-angle of 35.264°. The cross shift vanishes at 46.017°. The first concerns a modulation and the second a uniform train. The cubic equations follow [Onorato2006](@cite), [Onorato2010](@cite), pp. 48 and 50, and [Shukla2006](@cite), p. 094501-2. The option `order=4` uses exact dispersion, both induced flows and the carrier derivatives of [Gramstad2011a](@cite), pp. 062102-3 to 5 and 062102-8. This option requires deep water.

## Predict growth before evolving the sea

For uniform amplitudes ``a,b`` the first frequency is ``\omega+\xi\lvert a\rvert^2+2\zeta\lvert b\rvert^2``. Exchange the amplitudes for the second. A small perturbation of wavenumber ``K`` has two upper sidebands and two conjugate lower sidebands. For equal real amplitudes in deep water along the bisector the cubic branches have squared growth

```math
s_{\pm}^2 = -D_x K^2 \left(D_x K^2+2(\xi\pm 2\zeta)a^2\right), \quad \xi=\omega k^2/2. \label{eq-sea-branches}
```

Only a positive square gives growth. At a half-angle of 40° both branches are stable for equal trains along the bisector. The call `sideband_growth(p,K,(a,b))` uses real amplitudes in metres and spatial offsets in rad/m. It returns the largest imaginary part of the four frequencies in 1/s, including for unequal trains and for a vector `K=(Kx,Ky)`. See [crossing-stability](@manual). Follow the two actions separately with `conserved_quantities(p,state)`. Either train can feed its own sidebands while both total actions remain fixed. Multiply the reported normalised momentum by ``g/(2\omega)`` for momentum per unit density.

For finite depth choose `order=3`. Each intensity drives a flow along the modulation direction. The geometry is shown in [Toffoli2007](@cite), p. 784, Fig. 1. The kinetic energy in [Krasitskii1994](@cite), Eq. (4.7), yields the symmetric kernel in Eq. (3.25) after eliminating cubic interactions. The limit in [crossing-depth](@manual) averages the two responses at the projected transport speeds. Both pair centres must approach their carriers within ``O(\epsilon)`` when the modulation wavenumber has size ``\epsilon``. A spatially constant intensity drives no return flow. Its response differs from the limit through nonzero wavenumbers.

## Specify the sign of the shear

Use [`VorticityEnvelope`](@ref) for ``U(z)=U_0+\Omega z`` with height measured upwards. Give `vorticity=Ω` in reciprocal seconds and `current=U₀` in m/s. With ``s=\tanh(kd)`` the intrinsic and observed frequencies are

```math
w = \sqrt{gks+(\Omega s/2)^2}-\Omega s/2, \quad \omega = w+kU_0. \label{eq-ocean-shear}
```

The sign agrees with [Thomas2012](@cite), Eq. (37). The surface velocity translates the group. The gradient changes both ``\alpha=w''/2`` and the cubic coefficient ``\beta``. A perturbation grows when ``\alpha K^2(\alpha K^2+2\beta a^2)<0``. At zero shear the depth transition is near ``kd=1.362783``. The differentiation and nonlinear coefficient are in [vorticity-shear](@manual). See also [Touboul2016a](@cite), Eqs. (11)–(14).

## Carry the elevation envelope between gauges

Give [`CurrentEnvelope`](@ref) a `period` in seconds and `current=x -> U(x)` in m/s. Supply the complex elevation envelope in metres after removing the carrier ``e^{-i\omega t}``. A pure 1 cm carrier enters as `coefficients(p, 0.01)`. Even a real function is interpreted as an envelope. The current model cannot take a raw gauge trace or `signal=:real`. Check the recovered inlet amplitude before advancing.

Each station keeps the carrier frequency fixed. Rows increase in temporal offset ``q`` in rad/s. The mode ``e^{iqt}`` has physical frequency ``\omega-q``. In the crossing problem the offset ``q`` is spatial and measured in rad/m. The call [`current_carrier`](@ref) returns the forward root and its flux factor,

```math
\omega=Uk+w(k), \quad w=\sqrt{gk\tanh(kd)}, \quad V=U+w'(k)>0, \quad F=V/w. \label{eq-ocean-fetch}
```

Read the wavenumber `.k` in rad/m, frequency `.intrinsic` in rad/s, speed `.velocity` in m/s and factor `.flux` in metres. The same record gives half the dispersion curvature `.α` in m²/s, the cubic coefficient `.β` in 1/(m² s) and the harmonic coefficient `.bound` in 1/m.

The state contains ``B=\sqrt{F/F_0} A``, where the subscript denotes the inlet. Use `coefficients(p,A; fetch=x)` to initialise at a given station and `envelope(p,a; fetch=x)` to read the physical amplitude there. The calls `surface_elevation(p,a; fetch=x)` and `steepness(p,a; fetch=x)` also default to the inlet. Use `sideband_growth(p,Ω,b; fetch=x)` for the local growth in 1/m at temporal separation Ω in rad/s and amplitude b in metres. The quantity `conserved_quantities(p,a; fetch=x).action_flux` equals ``F\langle\lvert A\rvert^2\rangle``. For a uniform undamped train its amplitude grows by the factor ``\sqrt{F_0/F}``. Use `evolve!(a,p,(x₀,x₁))` for successive reaches so the next reach starts at the correct current.

The scaling of [Ruban2011a](@cite), Eqs. (1)–(6), and the current problem of [Hjelmervik2009](@cite), pp. 269–271, Eq. (2.5), lead to [current-fetch](@manual). On deep water the increasing branch ends at ``U=-g/(4\omega)``. Wave blocking stops the calculation even with `regime_check=:off`. Reduce the opposing speed or use a description that admits reflection.

## Follow refraction across a jet

For a lateral jet give two lengths in metres and `current=y -> U(y)`. Evolution is now in time. The default `shear=:doppler` contributes ``-U A_x-ikUA`` to the time derivative and preserves the unweighted action. On deep water `shear=:full` adds ``i U_y A_y/(2k)`` as in [Hjelmervik2009a](@cite), pp. 29–30, Eq. (148). The additional term can change that action. See [lateral-jet](@manual) for its rate and [Tutorial 3](tutorial-ocean.md) for a comparison on identical data.

[ocean](@notation)
