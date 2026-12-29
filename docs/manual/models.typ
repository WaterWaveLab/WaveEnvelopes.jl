// Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
#import "/WaterWaveDocs/manual.typ": *
= Which equation is it? <models>

The library covers sixteen constructors presented in twenty equation entries across one- and two-dimensional periodic envelopes as well as spatial fetch and shoaling equations. Means are line, period or area averages over one periodic cell, a bar marks the complex conjugate, subscripts denote derivatives or mode indices by context, and displayed equations omit the dealiased retained-band projection applied at every step. Standard defaults where constructors show `nothing` are gravity 9.80665 m/s², fresh-water density 1000 kg/m³ and surface tension 0.0728 N/m (`DaveyStewartson` defaults to zero surface tension).

#figure(placement: none, {
  set text(size:9pt)
  set par(justify:false)
  table(columns:(1.1fr, 1.35fr, 1.15fr), align:left,
    table.header([*Physical regime*],[*Constructors*],[*State ordering*]),
    [Dimensionless 1D envelopes],[`CubicSchroedinger`, `MajdaMcLaughlinTabak`],[FFT order (`0, 1..J, -J..-1`)],
    [Unidirectional temporal gravity],[`Dysthe`, `DyachenkoZakharov`, `Zakharov`],[Increasing positive modes],
    [Two-dimensional packets],[`DaveyStewartson`],[2D FFT order (`[1, 1]` carrier)],
    [Wave flume and mild shoaling],[`SpatialDysthe`, `SpatialZakharov`, `ShoalingDysthe`],[Increasing positive frequencies],
    [Crossing seas, shear and currents],[`CrossingSeas`, `VorticityEnvelope`, `CurrentEnvelope`],[Increasing offsets (2 columns in crossing)],
    [Wind, viscosity and resonances],[`ViscousWindDysthe`, `CapillaryGravityNLS`, `WiltonRipple`, `LongShortResonance`],[Increasing offsets (2 columns in resonant pairs)],
  )
}, caption:[Overview of all sixteen constructors grouped by physical regime together with their internal Fourier-array ordering. Use `envelope(p, a)` whenever comparing physical fields.]) <tab-constructor-map>

#model("schrodinger")

*Which integrals survive?* @proof-grid proves that a finite sum of waves keeps the first three. The next one is the mean of $"Im"(overline(ψ_x) ψ_(x x))+3λ abs(ψ)^2 "Im"(overline(ψ) ψ_x)$ for $c=1\/2$. Take $λ=-1$, the period $2π$ and $ψ=1+e^(i x)+2i e^(-i x)$. Substitution into the full equation gives the rate zero for this mean. With the wavenumbers $-1$, $0$ and $1$ alone it starts to change at the rate $-72$. The calculation is in @fourth. A run on few points can therefore keep the energy and still leave the exact wave.

*Growth.* The rate of a modulation is derived in @band and measured in @measured.

#model("deep-water-envelope")

*How narrow, how deep?* @phase fixes the sign of the phase, @scales derives the equation with its units, @deep-enough finds what the depth changes and @limits follows a whole focus. A wave of wavenumber $κ(1+r)$ has the frequency $ω_c sqrt(1+r)$ on deep water, and the equation gives $ω_c (1+r\/2-r^2\/8)$. The two agree within one per cent for $-0.44⩽r⩽0.66$. For the carrier the bed multiplies the frequency by $sqrt(tanh(κ d))$, above 0.99 for $κ d>2.31$.

#model("compact")

*Where is it derived?* @derivation goes from the motion of the water to this equation. @equations-in-space gives both of its forms with their energies, @projection explains the operator $P^+$, and @whole-sum returns to the surface.

#model("zakharov")

*What is the strength on deep water?* The first line of @kernels gives it for waves that run one way. The same section shows why other choices describe the same sea.

#model("dysthe")

#model("dysthe-elevation")

#model("dysthe-depth")

#model("davey-stewartson")

#model("spatial-dysthe")

#model("spatial-zakharov")

#model("shoaling-dysthe")

#model("crossing-seas")

#model("vorticity-envelope")

#model("current-envelope")

#model("viscous-wind-dysthe")

#model("capillary-gravity-nls")

#model("wilton-ripple")

#model("long-short-resonance")

#model("mmt")

*Where are the proofs?* @model defines the weight and its value on the mean. @proof-grid proves the integrals for a finite sum of waves. @powers finds the resonances and the slopes that a constant flux allows.

#model("driven-envelopes")

*Mean rates.* @drift derives them. Without interaction put $ν=γ_k-r_k$. The rule of Itô, see #cite(<Gardiner2004>,supplement:[pp. 83–85 and 95–96, Eqs. (4.3.17)–(4.3.18)]), gives
$ (dif)/(dif t) chevron.l abs(a_k)^2 chevron.r=-2ν chevron.l abs(a_k)^2 chevron.r+σ_k^2, $
where the angle brackets average over many runs. The Ornstein–Uhlenbeck mean square of the entry, see #cite(<Gardiner2004>,supplement:[pp. 106–107, Eqs. (4.4.22) and (4.4.29)]), solves this equation from rest.

== What tests a single wave? <single-test>

Start with the uniform MMT wave of @frequency, $q=4$, $A=1\/2$, in the model of #cite(<Majda1997>,supplement:[p. 11]). Then $Ω=2+1\/16=33\/16$. On 31 points of a period $2π$ at tolerance $10^(-11)$ the absolute error of its coefficient after five time units is #number("carrierError"). This check sees a phase error even if the action is exact.

For the default cubic equation write $ψ=f(x)e^(i A^2 t\/2)$. The bright soliton choice $f=A thin sech(A x)$ of #cite(<Zakharov1972>,supplement:[p. 62, Eqs. (3) and (6)]) gives $f''=A^2 f-2f^3$ by differentiation. This is exactly the equation left for $f$. Taking $A=1$ and applying @scale and the conjugation in @scales gives the dimensional packet of #cite(<Peregrine1983>,supplement:[p. 24, Eq. (5.2)]). The line solution has tails. Centre it in a period of 40 on 255 points and advance to time four at tolerance $10^(-10)$. The largest nodal error is #number("packetError"), including the effect of making the tails meet.

For a periodic test take the breather of #cite(<Akhmediev1986>,supplement:[p. 1090, Eq. (11)]) with the carrier phase restored. Put $C=cosh t$, $S=sinh t$, $X=cos(sqrt(2)x)\/sqrt(2)$ and $d=C-X$. Then
$ ψ=e^(i t) u, quad u=(-S+i X)/d. $
The denominator is positive and $u$ tends to opposite constants as $t$ tends to either infinity. To check the equation write $u=R\/d-i$ with $R=-S+i C$. We have $X''=-2X$, $(X')^2=1-2X^2$ and $abs(u)^2-1=(2C X-1)\/d^2$. Hence
$ d^3(i u_t+u_(x x)\/2)=i R' d^2-i R S d-R X d+R(1-2 X^2)=(1-2C X)(-S+i X). $
Expanding the middle expression in powers of $X$ and using $C^2-S^2=1$ leaves the terms $-S$, $(2C S+i)X$ and $-2i C X^2$, and these are the terms of the right side. This cancels the remaining term $(abs(u)^2-1)u$ after division by $d^3$. On 63 points of a period $sqrt(2)π$ from $-2$ to zero at the same tolerance the largest nodal error is #number("breatherError"). This wave returns to a uniform background. The opening disturbance has different initial data.

For the free noisy wave the integrating factor $e^(2ν t)$ gives $σ_k^2 (1-e^(-2ν t))\/(2ν)$ from rest. The limit at zero loss is $σ_k^2 t$. In a step of length $h$ each of the two independent increments in @advance has variance $V=σ_k^2 tanh(ν h)\/(2ν)$, or $σ_k^2 h\/2$ at zero loss. Their combined variance $(1+e^(-2ν h))V$ gives exactly the free answer at $t=h$. The interaction can still introduce a step error.

For $ν=σ_k=0.4$ at time two the prediction is #number("exactPower"). The mean of 400 independent powers is #number("samplePower") with standard error #number("powerError"). Use the cubic model with $λ=0$, seven points, growth $0.1$, damping $0.5$ and equal noise strengths, step $1\/64$, wave one and `Xoshiro` seeds one through 400. The test concerns the mean over paths.

== Why can the fourth integral drift? <fourth>

The projection removes waves that contribute to the fourth invariant in the integrable hierarchy of #cite(<Zakharov1972>,supplement:[p. 68, Section 8]) and #cite(<Faddeev1987>,supplement:[pp. 11–12 and 38, Eqs. (1.1), (1.6) and (4.33)–(4.35)]). Write $u=ψ$, $r=abs(u)^2$, $v=u_x$. For the fourth mean $I$ above and a periodic variation $w$ we have
$ δ I=2 "Im" ⟨overline(w)(-u_(x x x)+6λ r v)⟩_x. $
Indeed integrate once on the first varied derivative and twice on the second. For the quartic term vary $r "Im"(overline(u)v)$ and integrate the term containing $w_x$ by parts. The result under the imaginary part is $overline(w)(2r v+r_x u)+2 "Re"(overline(w)u)overline(u)v$. Expanding $2 "Re"(overline(w)u)=overline(w)u+w overline(u)$ and $r_x=overline(u)v+u overline(v)$ yields $4overline(w)r v+(w overline(u)^2 v+overline(w)u^2 overline(v))$, whose parenthesised sum is real and drops from the imaginary part.

Set $w=i u_(x x)\/2-i λ r u$. The terms independent of $λ$ and quadratic in it are the means of $(abs(u_(x x))^2)_x\/2$ and $2λ^2(r^3)_x$, both zero. For the mixed term divide out $-2λ$. Integrate $"Re"(r overline(u)u_(x x x))$ once by parts and use $"Re"(overline(u)u_(x x))=r_(x x)\/2-abs(v)^2$. Including the other mixed term leaves the mean of
$ r (abs(v)^2)_x-r_x (r_(x x)\/2-abs(v)^2)=(r abs(v)^2-r_x^2\/4)_x, $
again zero.

For the three-wave example the discarded part of $w$ is the corresponding part of $i r u$. Convolution at indices $-3,-2,2,3$ gives
$ (r u)_j &: quad -4, -4+4i, 1-4i,-2i, \
  (6i r v)_j &: quad -24,-24+12i,-6+12i,12i. $
Since $2 "Im"(overline(i (r u)_j)(-6(r v)_j))=2 "Re"(overline((6i r v)_j) i (r u)_j)$, evaluating this product at those four indices gives $0,96,-24,0$. Removing these contributions from zero leaves $-72$. No reduction of the time step can restore this conservation law on that grid.
