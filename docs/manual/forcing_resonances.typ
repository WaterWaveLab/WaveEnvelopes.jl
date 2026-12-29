// Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
#import "/WaterWaveDocs/manual.typ": *
= Wind, viscosity and resonant waves <forcing-resonances>

A shift of a spectrum towards longer waves can be caused by unequal losses. The shortest waves fade first. A quite different change takes place when the second harmonic travels with its parent. The two waves can then exchange energy repeatedly in a basin without wind or dissipation. A measurement of the fundamental alone misses the return journey.

The two zeros in @fig-resonances mark two failures of the same approximation. One usually deduces a bound harmonic and a mean level from the local amplitude of a short wave. Near either zero the corresponding response has a time scale of its own. The choice of which wave to follow is determined by the frequency or speed that nearly matches.

#drawing("resonances",placement:none,caption:[Two resonances and one exchange cycle. At left the depth is fixed at $k d=2$. The gaps are $ω(2k)\/ω(k)-2$ and $c^2\/(g d)-1$. The frequency of the second harmonic matches first. At right two uniform harmonics on deep water start in phase at exact frequency matching. The fundamental reaches a quarter of its incident intensity half a cycle later. Twice the second intensity compensates for the loss.]) <fig-resonances>

#notation(key:"resonances")

== Why does the spectral mean move? <viscous-wind>

Consider a gravity wave with carrier $k>0$. Write $D=-i ∂_x$, $ρ_A=abs(A)^2$, and let $cal(P)$ project on the band of envelope wavenumbers $q$. Each physical wavenumber $j=k+q>0$ has $w(j)=sqrt(g j tanh(j d))$ and phase speed $c_p=w(j)\/j$. The variable $A$ gives the surface amplitude in metres and includes the carrier rotation.

The weakly viscous surface conditions of #cite(<Dias2007>, supplement:[p. 1301, Eqs.~(37)–(40)]) give the amplitude loss $L(j)=2ν j^2$ for kinematic viscosity $ν$. For wind we choose the slope pressure of #cite(<Manna2014>, supplement:[p. 013006-1, Eq.~(1)]) with sheltering coefficient $s_J$ and switch it on only above phase speed. A wave $η=a cos(j x-w t)$ feels pressure $p=s_J ρ_a max(0,U_w-c_p)^2 η_x$. Its mean power input is
$ -⟨p η_t⟩=1/2 s_J ρ_a max(0,U_w-c_p)^2 j w a^2. $
The mean energy per unit area is $ρ_w g a^2\/2$. Dividing the power by twice this energy converts it to amplitude gain. On deep water $j w\/g=w\/c_p^2$. Thus the rate used in `ViscousWindDysthe` is
$ G(j)=s_J/2 ρ_a/ρ_w w(j) max(0,U_w\/c_p-1)^2, quad r(j)=G(j)-2ν j^2. $ <wind-rates>
At finite depth the same phase-speed rule is a prescribed closure. A calculation of the atmospheric profile, as in #cite(<KHARIF2010>, supplement:[pp. 140–143, Eqs.~(2.6)–(3.5)]) reproduced in #cite(<Thomas2012a>), would require further information. The distinction between amplitude and energy rates is also important in the forced equation of #cite(<Onorato2012>, supplement:[p. 3058]).

=== Which terms contain viscosity?

At fourth order the temporal elevation equation of #cite(<Carter2016>, supplement:[p. 178, Eq.~(7)]) uses the opposite carrier phase and a complex coefficient of one exponential. Write $A=2 overline(B)$ for that convention and restore the fast rotation. With $ω=w(k)$ and $β=ω k^2\/2$ the deep-water equation takes the form
$ i A_t &= W(D) A+i r(k+D) A \
 &quad +β cal(P) [ρ_A A+(3ρ_A D A-A^2 overline(D A)\/2-A abs(D)ρ_A)/k]. $ <wind-dysthe>
The multiplier $abs(D)$ on the intensity has symbol $abs(q)$. It represents the induced current and remains present when $ν=0$. Expanding the loss gives $2ν k^2+4ν k q+2ν q^2$. The term linear in $q$ distinguishes the two neighbours in the viscous Dysthe equation. Keeping the full square also retains the last term. The default $W(q)=w(k+q)$ can be replaced by its Taylor polynomial. At cubic order discard the fraction inside the projection and take $β$ from @shear-cubic with zero shear. This order admits finite depth.

=== Separate gain, loss and redistribution

Let $a_j$ be the complex amplitude at $j$, $P_j=abs(a_j)^2$, $I=sum_j P_j$ and $macron(j)=sum_j j P_j\/I$ for $I>0$. The spatial experiment of #cite(<Carter2016>, supplement:[pp. 179–180, Eqs.~(14)–(17)]) monitors frequency. The temporal experiment here measures wavenumber. For the nonlinear part $N_j$ of $dot(a)_j$ the real dispersion drops out of $2"Re"(overline(a_j)dot(a)_j)$. Therefore
$ dot(P)_j=2G(j)P_j-2L(j)P_j+2"Re"(overline(a_j)N_j), quad
  (dif macron(j))/(dif t)=1/I sum_j (j-macron(j)) dot(P)_j. $ <wind-budget>
The second identity is the quotient rule. The function `budget` applies both sums separately to each contribution and reports the loss with a positive sign for subtraction. The function `spectral_mean` returns $macron(j)$ in radians per metre.

The nonlinear action rate vanishes. The cubic and induced-flow terms multiply $A$ by a real field on the right of $i A_t$. For the other terms put $z=overline(A) A_x$ with $"Re" z=(ρ_A)_x\/2$. Their real contribution to $2 overline(A) A_t$ is proportional to $ρ_A "Re"(3z+overline(z)\/2)$, a derivative of $ρ_A^2$. Its periodic mean vanishes. Projection leaves these inner products unchanged. The nonlinear moment rate can still have either sign.

Viscosity alone contributes $-4ν sum_j (j-macron(j))j^2 P_j\/I$ to the mean rate. Expand the symmetric double sum to obtain
$ 1/I sum_j (j-macron(j))j^2 P_j=1/(2 I^2) sum_(j,l) P_j P_l (j-l)^2 (j+l). $
Every summand is nonnegative because all physical wavenumbers are positive. For $ν>0$ the viscous contribution is strictly negative whenever two distinct lines carry action. A single line decays without moving the mean.

=== When is a growth rate local in time?

The changing amplitude of the carrier makes a constant exponential rate a local prediction. Freeze the amplitude $a$ while following its phase. Put $b=β a^2$, $D_2=(W(K)+W(-K))\/2-W(0)$, $r_±=r(k±abs(K))$ and $x=abs(K)\/k$ at fourth order or zero at cubic order. The intensity perturbation contributes $b$ and its induced flow subtracts $b x$, giving $s=b(1-x)$. The conjugate derivative contributes opposite off-diagonal corrections $±b x\/2$. The odd dispersion and the derivative $3ρ_A D A$ give a common imaginary shift to the two time eigenvalues. After its removal the diagonal entries are $r_+-i(D_2+s)$ and $r_-+i(D_2+s)$, and the off-diagonal product is $(s+b x\/2)(s-b x\/2)$. Half the trace plus the real part of the square root of the squared half-difference plus this product gives the maximum rate
$ (r_+ + r_-)/2+"Re" sqrt(((r_+ - r_-)/2-i(D_2+s))^2+s^2-(b x\/2)^2). $ <wind-sideband>
For equal losses at cubic order, the unforced rate is reduced by the common loss. As the carrier decays, $b$ itself decreases. A positive initial rate need not persist, as in the damped stability problem of #cite(<Segur2005>, supplement:[pp. 231–233, Eqs.~(2.1)–(2.11b)]). In @tutorial-resonances the opposite shifts of the mean wavenumber measured after forty seconds establish the direction of the net change over that interval. They do not establish permanence.

== Which wave is close to resonance? <capillary-gravity>

Surface tension changes the dispersion even for infinitesimal waves. Use $τ=σ\/ρ$ for the surface tension in newtons per metre divided by density in kilograms per cubic metre. Put $T=τ k^2$, $G=g+T$, $s=tanh(k d)$ and $r=1-s^2$. Evaluate $r$ as $"sech"^2(k d)$ to avoid subtracting nearly equal numbers. The linear relation of #cite(<Djordjevic1977>, supplement:[pp. 704–705, Eqs.~(2.4), (2.7)]) gives
$ ω^2=G k s, quad c_p=ω\/k, quad c=((g+3T)s+G k d r)/(2ω). $ <capillary-root>
Differentiation uses $s'=d r$, $s''=-2d^2 s r$ and $(G k)''=6τ k$. Since $(ω^2)''=2c^2+2ω ω''$, the quadratic dispersion is
$ α=ω''/2=(3τ k s+(g+3T)d r-G k d^2 s r-c^2)/(2ω). $
For `CapillaryGravityNLS` the surface amplitude satisfies $i A_t=W(D)A+β cal(P)(abs(A)^2 A)$ with $W(q)=ω+c q+α q^2$ or the exact root at $k+q$. The scalar sideband criterion of @crossing-stability uses $D_2=(W(K)+W(-K))\/2-ω$ and $S_A=β a^2$. The sign of $α β$ decides long-wave focusing away from zeros and poles.

There are two denominators to inspect before computing $β$. Define
$ Δ=g s^2-T(3-s^2), quad D_L=g d-c^2. $ <capillary-poles>
The identity $tanh(2k d)=2s\/(1+s^2)$ gives $ω(2k)^2-4ω^2=-4k s Δ\/(1+s^2)$. The first zero therefore excites the second harmonic. The second lets a long gravity wave accompany the group. Strict mode redirects $abs(ω(2k)-2ω)\/ω<0.05$ to `WiltonRipple` and $abs(c^2\/(g d)-1)<0.05$ to `LongShortResonance`. These are margins for model selection. The exact singularities are at zero detuning.

Away from both zeros the elevation is $"Re"(Z+b Z^2)$, with $Z=A e^(i k x)$. Write $J=G\/(2ω)$. The surface potential coefficient of the positive exponential is $a=-i J A$, since the elevation coefficient is $A\/2$ and the linear dynamic condition gives $-i ω a=-G A\/2$. Substituting $a^2=-J^2 A^2$ in the second harmonic of #cite(<Djordjevic1977>, supplement:[p. 705, Eq.~(2.10b)]) and doubling to form a real part gives
$ b=(k G(3-s^2))/(4s Δ). $ <capillary-bound>

== How much does the induced current subtract? <djordjevic-correction>

The coefficient is sensitive to a square of a small depth correction. We derive it by eliminating the mean flow before changing from potential to surface amplitude. The gravity limit then gives an independent way to fix the coefficient of that square.

#proposition[For a one-dimensional group with zero background response at infinity, the longitudinal reduction of @ds-djordjevic-erratum gives the following cubic coefficient for an elevation amplitude in metres,
$ β&=(ω k^2)/(16s^2) (S-M), \
  S&=(g r(9-s^2)+T(3-s^2)(7-s^2))/Δ+8s^2-(3s^2 T)/G, \
  M&=8/(g d-c^2) (c_p^2 g/G+c_p c r+(d G r^2)/4). $ <capillary-cubic>
At infinite depth take $M=0$.]
#proof[First fix the source for the mean potential $Φ$ in the frame moving at $c$. Write $P=abs(a)^2$, $H=G\/g$ and let $η_0$ denote the mean level. The mean dynamic condition in Eq.~(2.10b) gives $g η_0=c Φ_x-k^2 r P$. To see the quadratic term directly, the surface horizontal and vertical velocities have coefficients $i k a$ and $k s a$. Half the difference of their mean squares is $k^2(1-s^2)P$.

The depth-integrated mass equation follows by integrating incompressibility from the impermeable bed to the moving surface and using the kinematic condition. Its flux is the integral of the horizontal velocity. To second order its mean is $d Φ_x+⟨η_1 ∂_x φ_1⟩$, with the oscillatory velocity taken at the undisturbed level. The positive coefficients of the two factors are $i ω a\/G$ and $i k a$, by Eqs.~(2.9a,b). Pairing each with the conjugate of the other gives $2ω k P\/G$. Integration in the moving coordinate with vanishing background gives $-c η_0+d Φ_x+2ω k P\/G=0$. Multiply by $g$ and substitute the dynamic condition. This gives
$ D_L Φ_x=-k^2 (c r+2c_p\/H) P. $ <capillary-mean>
This step resolves a discrepancy on p. 706 of #cite(<Djordjevic1977>, supplement:[Eqs.~(2.12)–(2.14)]). The last fraction inside the bracket of the printed Eq.~(2.12) has numerator $2 T\/g$ in our notation. The mass balance gives $2$ over the same denominator $H$. The latter is also the choice required for the quantity in Eq.~(2.14) to vanish for a localised one-dimensional group.

In the same frame Eq.~(2.13) reads
$ 2i ω a_t+ω ω'' a_(x x)
  =2k^2 (c_p+c r H\/2) Φ_x a+k^4/2 (S-2r^2 H) P a. $
Use $c r+2c_p\/H=2(c_p+c r H\/2)\/H$ in @capillary-mean. The first term on the right then contributes $-4k^4 (c_p+c r H\/2)^2 P a\/(H D_L)$. Factoring out $k^4 P a\/2$ leaves the subtraction
$ M &= 2r^2 H+8/(H D_L) (c_p+c r H\/2)^2 \
    &= 8/D_L (c_p^2/H+c_p c r+H r^2/4 (c^2+D_L)). $
Now $c^2+D_L=g d$ and $g H=G$. This proves the quarter in @capillary-cubic. Division by $2ω$ and substitution of $P=J^2 abs(A)^2$ give $k^4 J^2\/(4ω)=ω k^2\/(16s^2)$ by @capillary-root.]

*An independent gravity limit.* Replace the quarter in @capillary-cubic by an unknown $l$ and set $T=0$. Then $S=(9-10s^2+9s^4)\/s^2$. In potential units the coefficient of #cite(<Hasimoto1972>, supplement:[p. 807, Eqs.~(4.5)–(4.7)]) has opposite sign in the equation for $i a_t$. In our convention it is
$ -ν=k^4/(2ω) [(9-10s^2+9s^4)/(2s^2)-(4c_p^2+4r c_p c+g d r^2)/(g d-c^2)]. $
Multiplying by $J^2$ gives $ω k^2\/(16s^2)$ times $S-(8c_p^2+8r c_p c+2g d r^2)\/D_L$. Equality therefore requires $8l g d r^2=2g d r^2$. For every finite positive $k,d$ the factor $g d r^2$ is positive, so $l=1\/4$ is necessary. Substitution gives equality term by term, proving sufficiency. The printed Eq.~(2.17) on p. 707 of the capillary paper has $l=1$. Infinite depth alone cannot distinguish the two choices.

*The deep limit.* Set $s=1$, $r=0$ and $t=T\/g$. The formulas reduce to
$ α=ω/(8k^2) (3t^2+6t-1)/(1+t)^2, quad β=(ω k^2)/16 (8+t+2t^2)/((1-2t)(1+t)). $
These agree with the leading coefficients of #cite(<Hogan1985>, supplement:[pp. 363–364, Eqs.~(2.20)–(2.21)]) in elevation units. Dispersion changes sign at $t=2\/sqrt(3)-1$, while the nonlinear coefficient changes sign through a pole at $t=1\/2$. For dominant surface tension $β\/(ω k^2) -> -1\/16$. Crossing the pole with a scalar equation would lose the exchange pictured in @fig-resonances.

== How do Wilton ripples exchange energy? <wilton-ripples>

When the harmonic is free to propagate with the fundamental, its initial phase and amplitude matter. The resonant interaction of #cite(<McGoldrick1970>, supplement:[pp. 195–198, Eqs.~(2.8)–(2.15)]) gives two independent complex amplitudes. We first locate the carrier, then derive the finite-depth coefficients by retaining the resonant part of the water energy.

=== Is there a positive resonant wavenumber?

Setting $Δ=0$ in @capillary-poles and dividing by $τ s^2$ gives
$ 3(k\/tanh(k d))^2-k^2=g\/τ. $ <wilton-root>
The deep-water solution is $k_W=sqrt(g\/(2τ))$, about 260 radians per metre for fresh water with $σ=0.0728$ N/m. The wavelength is about 2.42 cm. At finite depth write $m=k d$. The left side times $d^2$ is $f(m)=2m^2+3m^2\/sinh^2 m$, with limit 3 at zero. Multiplying $f'(m)$ by $sinh^3 m\/(2m)$ gives $2sinh^3 m+3sinh m-3m cosh m$. This vanishes at zero and has derivative $3sinh m (sinh(2m)-m)>0$ for $m>0$. Thus $f$ increases to infinity and there is exactly one positive root if $g d^2>3τ$, none otherwise. The positive second term in $f$ places the root below the deep-water value. The call `wilton_wavenumber(d)` uses this bracket.

=== Why does the second intensity carry a different weight?

Let $A_1=A$, $A_2=B$. For $j=1,2$ define $G_j=j k tanh(j k d)$, $ω_j=ω(j k)$ and $J_j=(g+τ(j k)^2)\/(2ω_j)=ω_j\/(2G_j)$. Use $W_1 (q)=ω_1+ω'(k)q$ and $W_2 (q)=ω_2+ω'(2k)q+δ$ with the optional additional detuning $δ$ in radians per second. The observed elevation is $"Re"(A e^(i k x)+B e^(2i k x))$.

#proposition[Put $R=J_2\/J_1$. The resonant cubic kinetic energy gives
$ λ=(J_1^2 (k^2+G_1^2)+2J_1 J_2 (2k^2-G_1 G_2))/4, quad
  C_1=(2λ)/J_1, quad C_2=λ/J_2. $ <wilton-coefficient>
Here $λ$ is in s⁻² and the couplings are in 1/(m s). The two-band equations and their Manley--Rowe invariant are
$ i A_t &= W_1 (D) A+C_1 cal(P)(overline(A)B), \
  i B_t &= W_2 (D) B+C_2 cal(P)(A^2), quad
  E_"MR"=⟨abs(A)^2+2R abs(B)^2⟩. $ <wilton-motion>]
#proof[The gravity energy is quadratic and the capillary energy $τ⟨sqrt(1+η_x^2)-1⟩$ is even in the slope. The cubic term is therefore exactly the kinetic term of @depth-parts,
$ cal(H)_3=1/2 ⟨η (Ψ_x^2-(hat(G) Ψ)^2)⟩. $
Keep only carrier derivatives at this order. For a positive exponential the three coefficients of $η,Ψ_x,hat(G) Ψ$ are $A_j\/2$, $j k J_j A_j$ and $-i G_j J_j A_j$. Negative coefficients are their conjugates. The term $A^2 overline(B)$ has two sources. Choosing $overline(B)\/2$ from $η$ gives $J_1^2(k^2+G_1^2)\/4$, since $(-i)^2=-1$. Choosing $A\/2$ from $η$ leaves the two orders of the pair with indices $1,-2$. Their product has $(-i)i=1$, giving $2J_1 J_2(2k^2-G_1 G_2)\/4$. Their sum is @wilton-coefficient. The conjugate triple supplies the real counterpart.

Divide the physical Hamiltonian per unit density by $J_1$. With Fourier coefficients $a_q,b_q$ this gives
$ cal(H)=sum_q [W_1 (q)abs(a_q)^2+R W_2 (q)abs(b_q)^2]+C_1 "Re"⟨A^2 overline(B)⟩. $ <wilton-energy>
Its gradients in $overline(A),overline(B)$ are $i A_t,i R B_t$. The cubic term gives $C_1 overline(A)B$ and $C_1 A^2\/2$ before projection. Since $C_1\/(2R)=C_2$, this proves @wilton-motion. The energy derivative is $2"Re"⟨-i abs(A_t)^2-i R abs(B_t)^2⟩=0$.

Set $Z=⟨A^2 overline(B)⟩$. The two intensity derivatives are $-2 C_1 "Im" Z$ and $2 C_2 "Im" Z$. Orthogonal projection may be moved onto the retained factor in the mean, and the real linear symbols contribute zero. The identity $C_1=2R C_2$ cancels these derivatives in $E_"MR"$. To see the momentum, translate both envelopes by the same distance. Every term of @wilton-energy stays fixed. Its derivative along $(A_x,B_x)$ is $2"Re"⟨-i overline(A_t)A_x-i R overline(B_t)B_x⟩$. By integration by parts this is the time derivative of $sum_q q(abs(a_q)^2+R abs(b_q)^2)$. Adding $k E_"MR"$ gives the conserved momentum
$ sum_q [(k+q)abs(a_q)^2+R(2k+q)abs(b_q)^2]. $]

At exact resonance $G_1=k s$, $G_2=4k s\/(1+s^2)$ and $ω_2=2ω_1$. Hence $2R=1+s^2$. Substituting these values in @wilton-coefficient gives $C_1=ω_1 k(3-s^2)\/(4s)$. On deep water $R=1$ and $C_1=ω_1 k\/2$, $C_2=ω_1 k\/4$. The corresponding group speeds from @capillary-root are $5ω_1\/(6k)$ and $7ω_1\/(6k)$. These are the deep-water coefficients of McGoldrick in full surface amplitudes. The equal phase speeds allow exchange even though the two groups separate.

=== When does the fundamental return?

For uniform waves at exact frequency matching remove the two rotations $e^(-i ω_1 t)$ and $e^(-2i ω_1 t)$. Keep the letters $A,B$ for the rotating amplitudes. The linear part of @wilton-energy is then accounted for by $ω_1 E_"MR"$. Thus $E=E_"MR"$ and $L="Re"(A^2 overline(B))$ are constant. Put $y=abs(A)^2$. Squaring $dot(y)=-2 C_1 "Im"(A^2 overline(B))$ gives
$ dot(y)^2=4C_1^2 [y^2 (E-y)/(2R)-L^2]. $ <wilton-cubic>
On the physical interval the polynomial $y^2(E-y)$ has derivative $y(2E-3y)$ and maximum $4E^3\/27$ on $[0,E]$. For $0<2R L^2<4E^3\/27$ the equation $y^2(E-y)=2R L^2$ has one negative root $y_1$ and two positive roots $y_2<y_3$ below $E$. Positivity of @wilton-cubic confines the motion to $[y_2,y_3]$. Periodic exchange requires these two distinct, nondegenerate turning points. At the maximum the positive roots coalesce and the intensities are constant.

Start at $y_3$ and set $y=y_3-(y_3-y_2)u^2$. The factors $y-y_1$, $y-y_2$, $y_3-y$ are $(y_3-y_1)(1-m u^2)$, $(y_3-y_2)(1-u^2)$ and $(y_3-y_2)u^2$ respectively, with $m=(y_3-y_2)\/(y_3-y_1)$. Cancelling $4(y_3-y_2)^2 u^2$ away from a turning point gives $dot(u)^2=Ω^2(1-u^2)(1-m u^2)$ where $Ω=C_1 sqrt((y_3-y_1)\/(2R))$. Integration from zero to $u$ and inversion define the Jacobi sine. Reflection at the turning points extends the solution,
$ y=y_3-(y_3-y_2) "sn"^2 (Ω t | m), quad
  K(m)=integral_0^(π\/2) (dif φ)/sqrt(1-m sin^2 φ). $ <wilton-exchange>
The first minimum occurs at $K(m)\/Ω$ and the period of the intensity is $2K(m)\/Ω$.

For the deep-water example in @fig-resonances take $A(0)=a>0$ and $B(0)=a\/sqrt(40)$. Then $E=21a^2\/20$, $L^2=a^6\/40$. In units of $a^2$ the roots are $-1\/5$, $1\/4$ and $1$ by multiplication of the three factors. Thus $m=5\/8$, $Ω=C_1 a sqrt(3\/5)$, and at the first minimum $abs(B)^2=2a^2\/5$. Starting instead with $B=0$ gives $L=0$, a double root at zero and infinite return time. In that limit the fundamental decays as $a "sech"(C_1 a t\/sqrt(2R))$.

== Can a long depression carry a short group? <long-short>

At the other zero in @capillary-poles the elevation under a short group cannot be recovered by division by $g d-c^2$. Instead let a real long wave $L$ evolve in the frame of the short group. A small difference of propagation speeds then decides whether the pulse can stand still.

=== What drives the long wave? <long-short-transport>

The short waves transport water as well as changing the mean pressure. Both effects enter at the same order. Write $c_L=sqrt(g d)$, $v=c_L-c$, $ℓ=∂_d ω=k^2 r J$ and $E=k+c ℓ\/g$. At matching a right-moving long elevation $L$ has horizontal velocity $Φ_x=g L\/c$. In the notation of #cite(<Djordjevic1977>, supplement:[pp. 710–711, Eqs.~(4.4)–(4.9)]) the coefficient $δ$ of $Φ_x a$ is $k[1+c r G\/(2c_p g)]=E$. Conversion by $a=-i J A$ gives the short-wave coupling $γ=g E\/c$.

#proposition[At $c_L=c>0$ with $Δ≠0$, the forcing of the forward long elevation by the short intensity $I=abs(A)^2$ is $-μ I_x$, where
$ μ=(J E)/2=μ_"print"+(k J)/2, quad μ_"print"=(c k^2 r J^2)/(2g). $ <long-short-drive>
The same coefficient satisfies $lim_(v -> 0) (-v β)=γ μ$ for a regular approach to this match.]

#proof[*Mass and pressure.* Use laboratory coordinates for the mean elevation $η_0$ and velocity $U=Φ_x$. In the mass flux the moving surface adds $⟨η_1 ∂_x φ_1⟩=k J I$, since the first-harmonic coefficients are $A\/2$ and $k J A$. The quadratic Bernoulli term is $k^2 r abs(a)^2=ℓ J I$ as in the derivation of @capillary-mean. Thus depth integration and differentiation of $Φ_t+g η_0=-ℓ J I$ give
$ (η_0)_t+d U_x=-k J I_x, quad U_t+g (η_0)_x=-ℓ J I_x. $ <long-short-balances>
In the scaling of Eqs.~(4.1)–(4.5) the intensity is of order $ε^2$, the long elevation of order $ε^(4\/3)$ and spatial differentiation contributes $ε^(2\/3)$. Slow time differentiation contributes $ε^(4\/3)$. Both sources therefore have order $ε^(8\/3)$, the order of the slow evolution of the elevation.

Multiply the velocity balance by $c_L\/g$, add the mass balance and halve. Since $c_L^2=g d$, the right-going component satisfies
$ L=(η_0+c_L U\/g)/2, quad L_t+c_L L_x=-J/2 (k+c_L ℓ\/g) I_x. $
At matching the left-going component separates from the group. In the frame moving at $c$ this gives @long-short-drive. To compare directly with the potential convention on p. 711, put $U=g L\/c$ for the resonant component and use $I=abs(a)^2\/J^2$. The corrected Eq.~(4.10) and the corresponding coefficient in Eq.~(4.13) are
$ U_t=-((k^2 r)/2+(g k)/(2c J)) ∂_x abs(a)^2, quad
  α_"paper"=E ((k^2 r)/2+(g k)/(2c J)). $
The second coefficient follows by setting $B=E U$ as in Eq.~(4.11). The printed expressions retain only the first summand inside each parenthesis. Multiplication of the first equation by $c\/g$ identifies the missing contribution as $k J\/2$ in elevation units.

*The nonresonant pole.* Independently, use the completed square in the proof of @capillary-cubic. The identity $c_p+c r H\/2=c_p E\/k$ and $ω^2=G k s$ give
$ β=(ω k^2)/(16s^2)(S-2r^2 H)-(g J E^2)/D_L, quad D_L=(c_L+c)v. $ <long-short-residue>
The first term stays bounded as long as the limiting depth and wavenumber are positive and finite and the harmonic stays off resonance. Multiplication by $-v$ gives the limit $g J E^2\/(2c)$. For a steady localised intensity in the group frame the long balance at nonzero $v$ integrates to $L=-μ I\/v$. Its contribution to the short cubic is $-γ μ\/v$. Equating residues and using $γ=g E\/c$ gives $μ=J E\/2$ again. A rescaling of $L$ changes the two couplings reciprocally and leaves this check unchanged.]

The pole fixes the leading coefficient at matching. For small mismatch `LongShortResonance` evaluates the same expressions at the local group speed and keeps the relative transport of #cite(<Benney1977>, supplement:[pp. 88–90, Eqs.~(3.8)–(3.9)]). Higher corrections in $v$ are outside this approximation. In the group frame the projected equations are
$ γ&=(g E)/c, quad μ=(J E)/2, quad v=c_L-c, \
  i A_t+α A_(x x)&=γ cal(P)(A L), quad L_t+v L_x=-μ ∂_x cal(P)(abs(A)^2). $ <long-short-pair>
The system has the Yajima--Oikawa form of #cite(<Yajima1976>), given also by #cite(<Ablowitz1981>, supplement:[p. 97, Eq.~(2.1.16)]). The second Fourier column is Hermitian since the long elevation is real. The short amplitude here excludes the fast rotation. At elapsed time $t$ the surface in the group frame is $L+"Re"(A e^(i(k x+(k c-ω)t)))$.

=== What is exchanged between the fields?

The long wave can supply momentum without supplying short-wave action. Put $ρ_A=abs(A)^2$ and define the following two means,
$ P&=⟨"Re"(overline(A)D A)+γ/(2μ) L^2⟩, \
  cal(H)&=⟨α abs(A_x)^2+γ L ρ_A+(v γ)/(2μ) L^2⟩. $ <long-short-energy>

#proposition[Under @long-short-pair without damping the quantities $⟨ρ_A⟩$, $⟨L⟩$, $P$ and $cal(H)$ are constant on a period.]
#proof[The mean of $overline(A)i A_t$ equals $α⟨abs(A_x)^2⟩+γ⟨L ρ_A⟩$, a real number, so $2"Re"⟨overline(A) A_t⟩=0$. The mean of $L_t$ vanishes as the mean of a derivative. For the short momentum, integration by parts gives $2"Re"⟨overline(A_t)D A⟩$. Substituting @long-short-pair, the dispersion gives the mean of a derivative of $abs(A_x)^2$. The interaction gives $γ⟨L(ρ_A)_x⟩$. Differentiating the long term gives $-γ⟨L (ρ_A)_x⟩-(v γ\/μ)⟨L L_x⟩$. The first term cancels the short contribution and the second integrates to zero.

The energy gradients in $overline(A)$ and $L$ are $i A_t$ and $Q=γ cal(P)ρ_A+v γ L\/μ$. The long equation is $L_t=-(μ\/γ) Q_x$. Hence the two contributions to the energy derivative are $2"Re"⟨-i abs(A_t)^2⟩$ and $-(μ\/(2γ))⟨(Q^2)_x⟩$, both zero. The argument holds on retained bands because projection commutes with differentiation and is self-adjoint.]

=== When can the pulse stand still?

A localised solution on the line gives a reference profile for a wide periodic interval. Take $α>0$, $γ,μ>0$, an inverse width $b>0$ and a relative speed $V=2α q$. Define $f="sech"(b(x-V t))$. Then, for $V<v$,
$ A=b sqrt((2α(v-V))/(γ μ)) f e^(i[q x+α(b^2-q^2)t]), quad L=-(2α b^2)/γ f^2. $ <long-short-pulse>
The short-wave modulus peaks where the long elevation reaches its minimum.

#proof[For a travelling intensity and long wave decaying at infinity, integrate the second unprojected equation once to get $(v-V)L=-μ abs(A)^2$. For $V=v$ this requires $A=0$. Otherwise insert $A=a f e^(i[q x+α(b^2-q^2)t])$ into the first equation. The terms in $f_x$ cancel because $V=2α q$. The identity $f_(x x)=b^2 f-2b^2 f^3$ leaves $-2α b^2 f^2 A$ on the left. Matching $γ L A$ fixes $L$ and the integrated long equation gives $a^2=2α b^2(v-V)\/(γ μ)$.

More generally a decaying profile of fixed shape has constant phase gradient after the transport phase is removed. Indeed the imaginary part gives $(f^2 φ')'=0$ for the residual phase $φ$, and finite gradient energy forces the constant to vanish at infinity. For a real profile $F$ the remaining equation has form $α F''-λ F+γ μ F^3\/(v-V)=0$. Multiplication by $2 F'$ gives $α(F')^2=λ F^2-γ μ F^4\/(2(v-V))$, with zero constant by decay. If $v-V<0$, a positive $λ$ precludes a turning point, a negative $λ$ precludes a small tail, and zero also precludes a nonzero turning point. Thus a nontrivial bright pulse requires $V<v$.]

A stationary pulse therefore needs positive mismatch $v>0$. At exact matching a localised pair travels towards negative $x$ in the group frame. The analytic solution concerns the continuous line. A short periodic box can disturb the tail, while too narrow a band distorts the centre even when all four invariants are accurate.

The transport term has a measurable effect on the matched group of @tutorial-resonances. For unit wavenumber, gravity and density in SI units at depth 2 m, the positive tension ratio is $τ≈0.896335387486$ m³/s². The printed drive is $0.0245679$ s⁻¹. Including mass transport gives $0.375201$ s⁻¹ and $γ μ≈0.28389648$ m⁻¹ s⁻². The short amplitude at fixed pulse speed and width varies as $1\/sqrt(γ μ)$ by @long-short-pulse. For the prescribed speed and width the predicted short peak is 7.7735 mm.
