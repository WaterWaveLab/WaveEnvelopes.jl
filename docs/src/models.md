<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->
# Models

Choose the equation for your waves. This page says what each one describes, when it holds, what stays constant and which exact wave can test a run.

The twenty equation entries below cover all sixteen constructors (including alternative scalings, forms and forcing) across unidirectional temporal seas, two-dimensional packets, spatial wave-flume and shoaling envelopes, crossing wave trains, sheared currents, wind and viscosity, capillary–gravity waves and quadratic resonances. Means are line, period or area averages over one periodic cell, a bar (or a star in plain text) marks the complex conjugate, and subscripts denote derivatives or mode indices according to context. Displayed equations omit the retained-band Fourier projection for readability; the solvers apply exact dealiased projection at every step. Standard defaults where constructors show `nothing` are gravity `9.80665` m/s², fresh-water density `1000` kg/m³ and surface tension `0.0728` N/m (`DaveyStewartson` defaults to zero surface tension). For complete proofs see [models](@manual).

The first two entries are the cubic Schrödinger equation of [Zakharov1968](@cite), in units of your choice and in metres. The next five follow unidirectional gravity waves in metres and seconds, covering the compact deep-water form of [Dyachenko2017](@cite), the reduced four-wave equation of [Zakharov1968](@cite) with the symmetric finite-depth kernel of [Krasitskii1994](@cite), and the fourth-order envelope equations of [Dysthe1979](@cite), [Trulsen2000](@cite) and [Gramstad2011](@cite). The following eleven entries cover two-dimensional packets ([Davey1974](@cite); [Djordjevic1977](@cite)), spatial flume and shoaling equations ([Lo1985](@cite); [Kit2002](@cite); [Fedele2012d](@cite); [Djordjevic1978](@cite); [Zeng2012](@cite)), crossing seas ([Onorato2010](@cite); [Gramstad2011a](@cite)), vorticity and currents ([Thomas2012](@cite); [Hjelmervik2009](@cite); [Ruban2011a](@cite)), wind and viscosity ([Segur2005](@cite); [Carter2016](@cite); [KHARIF2010](@cite)), and capillary–gravity waves with Wilton and long–short resonances ([McGoldrick1970](@cite); [Benney1977](@cite)). The last two present the wave-turbulence model of [Majda1997](@cite) and general modal forcing, damping and stochastic drive.

[schrodinger](@model)

[deep-water-envelope](@model)

The page on [real water](water.md) turns a train of given height and length into this form and back.

[compact](@model)

The page [Derive the equation](derivation.md) leads to it step by step.

[zakharov](@model)

[dysthe](@model)

[dysthe-elevation](@model)

[dysthe-depth](@model)

[davey-stewartson](@model)

[spatial-dysthe](@model)

[spatial-zakharov](@model)

[shoaling-dysthe](@model)

[crossing-seas](@model)

[vorticity-envelope](@model)

[current-envelope](@model)

[viscous-wind-dysthe](@model)

[capillary-gravity-nls](@model)

[wilton-ripple](@model)

[long-short-resonance](@model)

[mmt](@model)

[driven-envelopes](@model)

## How can one check the waves?

The MMT carrier of [Majda1997](@cite) at `q = 4` and amplitude one half has frequency `33/16` and coefficient error [carrierError](@number) at time five. For the bright soliton packet of [Zakharov1972](@cite), p. 62, Eqs. (3) and (6), use `f = A sech(Ax)` and `f″ = A²f − 2f³`. The maximum error for unit amplitude at time four on a period of 40 is [packetError](@number). Conjugating and rescaling gives the dimensional packet of [Peregrine1983](@cite), p. 24, Eq. (5.2).

The periodic breather of [Akhmediev1986](@cite), p. 1090, Eq. (11), is `exp(it)(−√2 sinh t + i cos(√2 x))/(√2 cosh t − cos(√2 x))`. Its period is `√2 π`. Use `p = CubicSchroedinger(length=sqrt(2)*π, points=63)` and initialise the coefficients `a` at time −2. After `evolve!(a, p, (-2.0, 0.0); rtol=1e-10)` the largest absolute difference between `envelope(p, a)` and the exact complex field at the nodes is [breatherError](@number). The peak modulus at the origin is `1 + √2`. See [single-test](@manual) for the substitution.

For dispersion one half the fourth invariant in the infinite hierarchy of [Zakharov1972](@cite), p. 68, and [Faddeev1987](@cite), pp. 11–12 and 38, is the mean of ``\mathrm{Im}(\overline{\psi_x}\,\psi_{xx}) + 3\lambda\lvert\psi\rvert^2\,\mathrm{Im}(\overline{\psi}\,\psi_x)``. With `λ = −1` and `ψ = 1 + exp(ix) + 2i exp(−ix)`, omitting waves beyond ±1 removes contributions of 96 and −24. Its rate becomes −72 even with exact time integration. See [fourth](@manual).
