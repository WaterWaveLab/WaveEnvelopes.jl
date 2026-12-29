// Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
#import "/WaterWaveDocs/manual.typ": *
= Which equation should I use? <choose-equation>

Suppose the predicted elevation must be accurate to five per cent in root mean square over the whole interval. For the gentler group in @fig-choice, the cubic Schrödinger equation is still within that tolerance after fifty periods. By seventy periods it has missed the target. With a steeper carrier it reaches the same margin in about twenty periods. A choice of equation needs a time horizon.

#drawing("choice",placement:none,caption:[Relative error of the elevation against the water calculation, on a logarithmic scale. Each group has a 50 m carrier and two neighbours of one tenth its amplitude. Each mark compares the entire surface at one time. The Zakharov and Hamiltonian Dysthe curves nearly coincide on the right.]) <fig-choice>

== Start two equations from the same waves <match-waves>

Forty wavelengths fit in a period of length $ℓ=2000$ m. Put $κ=2π\/(50 thin "m")$. The initial free elevation is the real part of $A(x)e^(i κ x)$, where
$ A(x)=a(1+0.2cos(κ x\/10)), quad κ a=0.06 " or " 0.10. $ <modulated-train>
The three waves occupy modes 36, 40 and 44. At the centre their amplitudes add to $1.2a$. In the first case this is about 57 cm. The water surface rises a little higher because the bound waves sharpen the crests.

#example("compare")

The last line measures the distance between two predictions, relative to Zakharov. Two solutions can agree and both be wrong. To measure the error of each we need the water itself.

*What was held fixed?* The call `coefficients(q, p, a)` matches the absolute mode number $j$, hence the physical wavenumber $k=2π j\/ℓ$. It preserves the complex free amplitude in metres. For a canonical coefficient $b_k$ this amplitude is $sqrt(2ω_k\/g) b_k$, with the water frequency even if the evolution uses a Taylor polynomial. The elevation form stores the amplitude directly. A change of carrier only changes which exponential is factored out. The transfer does not include a higher-order canonical transformation.

New waves start at zero. A narrower band discards waves, with a warning above one per cent of the free elevation variance and an error above ten per cent by default. The period, depth, gravity and number type must agree. The grids used to display the surface may differ.

== Can a small wave matter? <cut-band>

Suppose we can tolerate a relative root mean square error of five per cent in the elevation. Add a short wave of amplitude four centimetres to a group on deep water. Can we discard it? The carrier, its two neighbours and the short wave have amplitudes $0.50$, $0.05$, $0.05$ and $0.04$ m at modes 40, 36, 44 and 100. The last wave is 20 m long.

The elevation $η$ in metres and surface potential $Ψ$ in square metres per second are synthetic measurements at the same 1201 positions for both bands. The first assertion checks recovery of the free waves. The second checks that we get the same short band by reading the measurements directly or by transferring the recovered coefficients.

#example("filter")

The cutoff at 79 drops mode 100. Orthogonality gives its fraction of the free elevation variance as
$ r=0.04^2/(0.50^2+2 times 0.05^2+0.04^2) ≈ 0.00624. $
The library gives no warning at this loss. Yet the relative root mean square error in the free elevation is $sqrt(r)≈0.079$. This exceeds the target before any wave has moved. The first line includes the bound waves as well, so the square root is a guide to that number.

After twenty carrier periods the second line compares the two surfaces relative to the full one. The third takes as its reference the surface `late`, reconstructed after discarding the short waves at the final time. Both reconstructions then use the same free modes. Their difference measures the effect of the omitted interactions on the waves we kept. Try raising the cutoff to 120. The initial data then fit, but interactions can still make shorter waves. Both calculations solve the same model.

== Compare the crests, including their phase <compare-crests>

A useful test is to read the highest crest in @fig-profiles after seventy periods. The highest sampled elevation of the water is 1.50 m. Both Zakharov and the Hamiltonian form of Dysthe predict it within 2 cm. Even the cubic equation gives 1.47 m. Yet its profile differs from the water by more than eighty per cent. What has gone wrong?

The two equations in the program allow the strength of an interaction to vary with the four wavenumbers. The cubic approximation loses this dependence. The faster advance of the largest waves in @ahead is then absent. A large crest may arrive at the wrong place even if its height is accurate.

#drawing("profiles",placement:none,caption:[A portion of the steeper group at two times on the same scales. The origin moves 25 m per carrier period, at the linear group velocity. The water and the Hamiltonian form of Dysthe remain close. The cubic approximation puts a large crest in the wrong place.]) <fig-profiles>

At each time we reconstruct the elevation with bound waves and form
$ E(t) = norm(η_"model"(·,t)-η_"water"(·,t))_2 / norm(η_"water"(·,t))_2. $ <elevation-error>
The norm is the Euclidean norm over 601 equally spaced positions in the whole interval. We do not align crests or adjust the time. For a sinusoid shifted in phase by $φ$, the difference is a sinusoid of amplitude $2a abs(sin(φ\/2))$. Thus $E=2abs(sin(φ\/2))$ even when the height is exact. A phase slip alone can give an error above one.

== How much of the spectrum matters? <short-waves>

A broad spectrum gives a different problem. For the last two columns of @choice-table we use the same synthetic sea on deep water and over 16 m, shaped after the JONSWAP spectrum of #cite(<Hasselmann1973>,supplement:[pp. 32 and 37, Eqs. (2.4.1)–(2.4.2) and (2.4.5)]) with the equilibrium wavenumber tail of #cite(<Phillips1958>,supplement:[p. 430, Eqs. (5)–(6)]). The carrier scale is still 50 m. A period is $2π\/sqrt(g κ tanh(κ d))$ with the corresponding depth. To convert the frequency spectrum put $r=k\/κ$. In deep water $f\/f_p=sqrt(r)$, so $f^(-5) dif f\/(dif k)$ is proportional to $k^(-3)$ and the peak cutoff becomes $exp(-1.25\/r^2)$. Equivalently, the radial factor $k$ changes the two-dimensional equilibrium density $k^(-4)$ to $k^(-3)$ after angular integration. With the JONSWAP peak enhancement we take the variance in each mode from 12 to 79 proportional to
$ r^(-3) exp(-1.25\/r^2) 3.3^("exp"(-(sqrt(r)-1)^2\/(2s^2))), quad
  s=cases(0.07 & "if " r<1, 0.09 & "if " r⩾1). $
The phases are uniform random angles drawn once with `Xoshiro(1)`. The moduli are fixed and scaled so the root mean square $σ_η$ of the free elevation satisfies $κ σ_η=0.03$. We keep this deep-water shape at 16 m too, so a change of bed leaves the initial wavenumber spectrum and phases fixed.

#figure(kind:table,placement:none,numbers-table("choice",compact:true),caption:[Elevation error in per cent on modes 1 to 79. The two groups run for 70 periods on deep water and the two seas for 40 periods at their respective depths. A dot marks an equation restricted to deep water.]) <choice-table>

Here *Dysthe* is the Hamiltonian form and *Elevation* is the deep-water equation for the first harmonic, initialised from the same free amplitudes. Both use exact linear dispersion. *Schrödinger* uses quadratic dispersion and *Cubic exact* restores the exact frequencies while keeping the same cubic interaction. *Linear* propagates each free mode separately before the same surface reconstruction.

For the two seas exact dispersion removes much of the error of the cubic equation. For the steeper group that change buys little. There, the dependence of the interaction on wavenumber matters more. At a five per cent tolerance the two Dysthe predictions pass for this group and Zakharov just misses. That small difference at one time gives little reason to prefer one equation in general.

*Leave room above the input band.* The sea starts with energy all the way to mode 79. Nonlinear motion generates still shorter waves. At a fixed cutoff their absence also changes the evolution of the waves we kept.

#drawing("cutoff",placement:none,caption:[Zakharov predictions for the same initial sea after 40 periods. Left, the discrepancy with the water levels off near 0.4 per cent at both depths. Right, the distance to the prediction with 200 waves continues to decrease. The vertical scale on the right is logarithmic.]) <fig-cutoff>

For this comparison all reconstructions use 1202 nodes and we read every second one. With 200 waves the error is 0.396 per cent on deep water and 0.383 per cent over 16 m. The last increase from 160 to 200 waves changes either profile by less than 0.0013 per cent. The same increase changes the steeper group by less than 0.000002 per cent and leaves its error near five per cent.

Why be wary of a broad band even with exact linear dispersion? Consider just the interaction of one deep-water wave with itself. At $k=κ\/2$ the exact strength $k^3$ is $κ^3\/8$. The tangent $κ^3+3κ^2(k-κ)$ used by the Hamiltonian equation of Dysthe gives $-κ^3\/2$. Far from the carrier even the sign can be wrong.

For swell, try the Hamiltonian equation of Dysthe and compare it with Zakharov over the time of interest. For a broader spectrum start with Zakharov and increase the upper cutoff before judging the equation. The compact forms provide a second calculation on deep water. If the two predictions differ on the scale of the required accuracy, compare with the full equations. Agreement alone supplies no error bound. A wide spectrum over a bed can also feed a backward wave by @echo, which all the one-way models omit.

== How was the water calculated? <water-comparison>

The initial elevation and potential are those reconstructed from the Zakharov amplitudes. We evolve inviscid irrotational water with gravity $g=9.80665$ m/s², no surface tension and a horizontal bed. In the deep case the velocity decays at depth. The calculation uses the conformal representation of #cite(<Dyachenko1996a>,supplement:[pp. 76–77, Eqs. (4.5)–(4.10)]) on deep water. The strip below gives the corresponding finite-depth calculation, following #cite(<Choi1999>,supplement:[pp. 757–758, Eqs. (6)–(35)]) and #cite(<Li2004>,supplement:[pp. 306–308, Eqs. (2)–(7)]).

Write $z(u,t)=x+i y$ for the surface of the conformal strip, $ψ$ for the potential there and $h=d+⟨y⟩_u$ for the strip depth. Assume a regular injective analytic map with $z_u≠0$ and a surface graph with $x_u>0$ for comparison at fixed positions. Harmonic extension with a reflecting bed gives the normal derivative times the surface metric as $v=K ψ$, where $K$ has symbol $abs(k)tanh(abs(k)h)$. The kinematic condition fixes the imaginary part of $z_t\/z_u$ as $χ=v\/abs(z_u)^2$ on the surface.

For the real part $R$, differentiate the fixed bed condition $"Im" z(u-i h(t),t)=-d$. Since $z_u$ is real there, $"Im"(z_t\/z_u)=h'(t)$ on the bed. Each nonzero Fourier mode of the imaginary part thus vanishes there. At strip height $ξ$ between $-h$ and zero it equals $hat(χ)_k sinh(k(ξ+h))\/sinh(k h)$. The Cauchy–Riemann equations at the surface give $i k hat(R)_k=k coth(k h)hat(χ)_k$, hence $hat(R)_k=-i coth(k h)hat(χ)_k$. Choose the mean of $R$ so that $⟨x_t⟩_u=⟨x_u R-y_u χ⟩_u=0$, preserving $⟨x-u⟩_u=0$. Bernoulli's equation along these moving nodes gives
$ z_t=z_u (R+i χ), quad ψ_t=-g y+ψ_u R-(ψ_u^2+v^2)/(2abs(z_u)^2)+v χ. $
Indeed the tangential and normal contributions of the moving point are $ψ_u R$ and $v χ$. The speed squared is $(ψ_u^2+v^2)\/abs(z_u)^2$.

We adapt the exponential filter of #cite(<Hou2007>,supplement:[p. 382, Eq. (5)]), who filter the solution with power 36. For $r=abs(k)\/k_"max"$ we multiply the rates of $y$ and $ψ$ by $exp(-36r^12)$. Separately we damp the state coefficients at rate $sqrt(g k_"max") r^16\/2$. We integrate with `LawsonVerner(8)` (combining #cite(<Lawson1967>,supplement:[p. 372]) with #cite(<Verner1978>,supplement:[pp. 786–789])) and compare at fixed physical positions every ten carrier periods. The reference uses 4096 nodes and relative tolerance $10^(-10)$. The water grid test doubles 2048 nodes at $10^(-8)$ and the time test tightens that tolerance on 4096 nodes.

#figure(kind:table,placement:none,numbers-table("refinement",compact:true),caption:[Relative changes as fractions. The first two columns of numbers give the largest sampled changes in the water elevation. Energy is its largest relative drift. Model time tightens the tolerance from $10^(-9)$ to $10^(-11)$ for each model and takes the maximum. Surface doubles the reconstruction grid for Zakharov at the last time, keeping 79 modes.]) <refinement-table>

These tests measure numerical sensitivity. They share the same initial reconstruction, so they cannot detect an error in the conversion from free waves to an observed sea.

== Can two packets pass through one another? <encounter>

A single steady packet tests the balance of dispersion and interaction. A pair tests the equation during overlap. Take the parameters of #cite(<Dyachenko2013a>,supplement:[p. 3208, Fig. 4]) for the compact equation. In units with $g=1$ the period is $2π$. The two solutions of @steady have $(V,Ω)=(1\/16,4.01)$ and $(1\/18,4.51)$. Their carrier wavenumbers are 64 and 81. Translate them to $π\/2$ and $3π\/2$ by multiplying their coefficients by $exp(-i k x_0)$, and add them. Without interaction the faster packet would gain $π$ in time $π\/(1\/16-1\/18)=144π$.

#drawing("encounter",placement:none,caption:[Computed modulus of the free wave field in a frame travelling at the average group speed. The origin starts at the midpoint. Both packets travel to the right in the laboratory. The calculation uses metres and seconds with $g=1$ m/s². The field is sampled at 181 times on 512 positions.]) <fig-encounter>

#figure(kind:table,placement:none,numbers-table("encounter"),caption:[Maximum relative changes of the complex field when increasing the number of modes from 256 to 384 at tolerance $10^(-9)$ and when tightening the tolerance to $10^(-11)$ at 256 modes. The last column is the largest relative drift of the action in the original run.]) <encounter-table>

The largest sampled free amplitude is 1.89 mm at about 442 s, ten seconds before the estimated meeting of the centres. A maximum of the oscillating sum need not mark that meeting. Two packets emerge. Action is a property of their sum. Its conservation cannot tell us how much each packet lost, whether its phase changed, or how much radiation travelled away.

== Does the peak survive refinement? <project-packet>

The compact equation retains only waves with positive physical wavenumber. A negative offset from a positive carrier is quite admissible until the *sum* reaches zero. What changes if we omit that projection?

Consider the stationary calculation of #cite(<Fedele2012>,supplement:[pp. 648 and 651, Eq. (2.3) and Fig. 2]). Use their dimensionless slow variables $X,T$, $ε=0.2$, zero speed in the moving frame and quadratic dispersion. We work on a period $8π$ in $X$. The envelope frequency is $Ω$ and the solution sought is $b(X)e^(-i Ω T)$. The index $j$ corresponds to $K=j\/4$ and to the physical wavenumber $k=1+ε K$ in carrier units. Positive waves therefore satisfy $j> -20$.

Let $D=1-i ε ∂_X$, $M=ε abs(∂_X)$, $u=D b$ and $v=D u$. Substituting $cal(S)=i D$ in their Eq. (2.3) and using $D(u^2)=2u v-u^2$ gives
$ F(b)=1/2 (overline(b)u v+D(b abs(u)^2)-b M(abs(u)^2)-D(u M(abs(b)^2))). $
On $abs(j)⩽J$ the stationary equation is $L b=P F(b)$, with multiplier $L_j=Ω+K^2\/8$. The operator $P$ keeps either the positive waves or the entire interval of indices. We use more than $4J$ points for cubic products so that none folds into the retained interval.

For one mode both terms with $M$ vanish. The cubic strength $k^3$ changes sign at zero.

*Which amplitude?* We use Eq. (2.3) directly. For a uniform envelope its cubic coefficient is one. To check the scaling, put $b_"phys"=C B(T) e^(i(k_0 x-ω_0 t))$ in the paper's Eq. (1.1), with $C>0$ and $T=ε^2 ω_0 t$. Its two local terms each give $k_0^3\/4$ and the nonlocal terms vanish. The coefficient of $abs(B)^2 B$ is therefore $k_0^3 C^2\/(2 ε^2 ω_0)$. With $ω_0^2=g k_0$, $ε=k_0 a_0$ and $C=ε sqrt(2g\/ω_0)a_0$ from Eq. (2.1), this gives $ε^2$. Dropping the prefactor $ε$ in $C$ restores one for Eq. (1.1) as printed. The comparison uses only the dimensionless modulus.

The two terms containing $M$ in $F$ each give $-ε b abs(∂_X)abs(b)^2\/2$ at first order, since $u=b+O(ε)$ and $D=1+O(ε)$. Together they give the mean-flow coefficient $-ε$. Equations (2.7) and (2.9) of the same paper print $-ε\/2$.

At each cutoff we start afresh with coefficients proportional to $P "sech"(π K\/(2sqrt(8Ω)))$. For $Ω>0$ each $L_j$ is positive. We use the stabilisation introduced by #cite(<Petviashvili1976>,supplement:[p. 258, Eqs. (10)–(12)]) for a quadratic nonlinearity, with the cubic exponent analysed in #cite(<Pelinovsky2004>,supplement:[pp. 1111–1112 and 1116, Eqs. (1.8)–(1.9) and Theorem 2.8]). Each step replaces $b$ by $r^(3\/2) L^(-1)P F(b)$, where $r="Re"⟨b,L b⟩\/"Re"⟨b,P F(b)⟩$ uses the complex inner product. The ratio $r$ must be finite and positive. A positive rescaling by $λ$ multiplies $F$ by $λ^3$ and $r$ by $λ^(-2)$. The factor cancels this rescaling but gives no guarantee of convergence in other directions. We stop at $norm(L b-P F(b))_2\/norm(L b)_2<10^(-9)$.

#drawing("projection",placement:none,caption:[Stationary compact equation at $Ω=1$. Left, maximum sampled modulus. Right, one side of the packet. The positive calculation uses $J=4096$. The other three curves retain both signs at the indicated cutoffs. At the larger cutoffs the maximum with both signs is slightly away from the centre.]) <fig-projection>

#figure(kind:table,placement:none,numbers-table("projection",compact:true),caption:[Stationary packets at $J=4096$. The excluded share is the fraction of squared Fourier norm in nonpositive modes. The tail is the fraction of the norm at $abs(j)>0.8J$. The last column measures the residual of the discrete equation.]) <projection-table>

The first three tails in @projection-table are at the level of double-precision roundoff. Repeating the calculation with 356-bit working precision and 310 fractional bits in the convolutions brought them below $10^(-90)$ at the same stopping tolerance. The fourth remained near $0.00188546$. The first three entries therefore give no resolved measure of the tails.

At $Ω=0.4$ the two profiles have nearly the same peak. At $Ω=1$ the positive calculation settles near 1.128. With both signs the peak falls from 1.111 at $J=256$ to 0.502 at $J=4096$, despite the small residual. The iterates may select different branches. Figure 2 of the paper shows the real part and uses continuation, whereas we plot the modulus and restart at each cutoff. This test leaves the origin of the reported peak open. It gives no evidence of convergence to a peaked wave from this initial guess.
