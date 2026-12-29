// Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
#import "/WaterWaveDocs/manual.typ": *
= When the bottom is near <near-bottom>

Every sea ends at a coast. Where the water is less than half a wavelength deep the waves feel the bottom, and the short formulas of @derivation no longer hold. The structure of @one-way-equation, built on the Hamiltonian formulation of #cite(<Zakharov1968>,supplement:[pp. 190–192]), survives with different frequencies and interaction strengths. This chapter finds the strength at any depth. One thing is new. Near the bottom a wide sea sends a weak wave back, and an equation for one direction leaves it out.

The answer is one formula that tells a story. Two waves push the water. The water answers at the second order, with a wave that is bound to the two. This answer does work on two other waves, and half of the work is the interaction. The formula gives the frequency that Stokes found for a single wave. It also has a surprise. The strength jumps when two waves become equal, because a group drives a current and a uniform train does not.

The program follows a group of waves of 50 m for twenty minutes on deep water, over 16 m and over 9 m. It prints the strength of the interaction for equal waves and for near neighbours, in units of $κ^3$. The second number decides. Where it is negative the group spreads, and where it is large the group focuses.

#example("shoal")

#notation(key:"bottom")

== What does the bottom change? <bed>

Let the water have the constant mean depth $d$. No water passes the bed, so $φ_z=0$ at $z=-d$. A wave $e^(i k x)$ then decays downwards like $cosh(k(z+d))$. At the mean level its upward velocity is its potential times
$ G_k=abs(k)tanh(abs(k)d). $ <bottom>
On deep water this is $abs(k)$. Let the operator $hat(G)$ multiply each Fourier component by $G_k$, and let $w=hat(G)Ψ$ from now on. A free wave has the frequency $ω_k=sqrt(g G_k)$.

#lemma[At the depth $d$ the energy of @canonical has the parts
$ cal(H)_2=1/2 ⟨Ψ w+g η^2⟩, quad cal(H)_3=1/2 ⟨η (Ψ_x^2-w^2)⟩, quad
  cal(H)_4=1/2 ⟨(η w)hat(G)(η w)+η^2 w Ψ_(x x)⟩ $ <depth-parts>
up to terms of the fifth order.] <depth-energy>
#proof[Use the formal expansion of @expansion with the bed fixed. Let $f$ be the series of traces of the successive potentials on the flat reference surface $z=0$. There the potential has the first derivative $φ_z=hat(G)f$ and the second one $φ_(z z)=-f_(x x)$. Taylor's formula gives $Ψ=f+η hat(G)f-η^2 f_(x x)\/2$ up to the third order in $η$. Insert this equation into itself twice to find
$ f=Ψ-η w+η hat(G)(η w)+1/2 η^2 Ψ_(x x). $
As in the proof of @expansion, twice the kinetic energy is $⟨Ψ_x J⟩$ with the discharge $J=integral_(-d)^η φ_x dif z$. The signed integral from zero to $η$ contributes $η f_x+η^2 hat(G)f_x\/2$ to $J$. The integral from the bed to zero gives a flux $J_0$ whose divergence is supplied through $z=0$, that is $-J_(0,x)=φ_z=hat(G)f$. Hence $⟨Ψ_x J_0⟩=-⟨Ψ J_(0,x)⟩=⟨Ψ hat(G)f⟩$, and twice the kinetic energy is
$ ⟨Ψ hat(G)f⟩+⟨η Ψ_x f_x⟩+1/2 ⟨η^2 Ψ_x hat(G)f_x⟩. $
Insert $f$. In a mean $hat(G)$ may move from one factor to the other, and it commutes with the derivative, so that $hat(G)Ψ_x=w_x$. The terms without $η$ give $⟨Ψ w⟩$. Those with one factor $η$ give $-⟨η w^2⟩+⟨η Ψ_x^2⟩$. Those with two of them are
$ ⟨(η w)hat(G)(η w)⟩+1/2 ⟨η^2 w Ψ_(x x)⟩-⟨η Ψ_x (η w)_x⟩+1/2 ⟨η^2 Ψ_x w_x⟩. $
Write $(η w)_x=η_x w+η w_x$ in the third term. It becomes $-⟨(η^2)_x Ψ_x w⟩\/2-⟨η^2 Ψ_x w_x⟩$, and an integration by parts turns this into $⟨η^2 w Ψ_(x x)⟩\/2-⟨η^2 Ψ_x w_x⟩\/2$. The sum is $⟨(η w)hat(G)(η w)+η^2 w Ψ_(x x)⟩$.]

== Which waves can resonate? <no-triads>

#lemma[Let $k_1$ and $k_2$ be different from zero. At every depth $ω_(k_1+k_2)<ω_(k_1)+ω_(k_2)$. For $k>0$ the frequency is a strictly concave function of $k$.] <no-three>
#proof[On deep water $ω_k=sqrt(g abs(k))$ has both properties. For a finite depth put $ξ=k d$ and $T=tanh ξ$, so that $ω_k=sqrt(g\/d) thin f(ξ)$ with $f=sqrt(ξ T)$ for $ξ>0$. The function $f\/ξ=sqrt(T\/ξ)$ falls with $ξ$, because the derivative of $T\/ξ$ has the sign of $ξ-sinh ξ cosh ξ<0$. Thus $ω_k\/abs(k)$ falls with $abs(k)$, while $ω_k$ grows. With $K=abs(k_1)+abs(k_2)$ we find
$ ω_(k_1+k_2)⩽ω_K=abs(k_1) ω_K/K+abs(k_2) ω_K/K<ω_(k_1)+ω_(k_2). $
For the second statement let $h=ξ T$. Then $h'=T+ξ(1-T^2)$, $h''=2(1-T^2)(1-ξ T)$ and $4f^3 f''=2h h''-h'^2$. The square of $T-ξ(1-T^2)$ is not negative, hence
$ h'^2⩾4ξ T(1-T^2)>4ξ T(1-T^2)(1-ξ T)=2h h'', $
and $f''<0$.]

Three consequences decide what is left of the last chapter at any depth. Two nonzero free waves can create bound harmonics but cannot force a third free wave resonantly, so the cubic energy can be removed again. Four waves that run one way resonate only in pairs. To see this let $k<k_2⩽k_3<k_1$ with $k+k_1=k_2+k_3$. A strictly concave function has the smaller sum at the outer points, $ω_k+ω_(k_1)<ω_(k_2)+ω_(k_3)$. The terms of @opposite never resonate either. There $k_2<k+k_1$, so that $ω_(k_2)<ω_(k+k_1)<ω_k+ω_(k_1)$ and $Δ>0$ as before.

On deep water these are the only terms with a single wave to the left, because @left joins two positive wavenumbers to two others. At finite depth there is one more kind, $overline(b_(k_3)b_(-m))b_k b_(k_1)$ with $k_3=k+k_1+m$. It can resonate.

#proposition[Let $k,k_1>0$. Exactly one real wavenumber $m>0$ satisfies $ω_(k+k_1+m)+ω_m=ω_k+ω_(k_1)$. It is smaller than $k$ and $k_1$.] <echo>
#proof[The left side grows with $m$, because $ω$ grows with the wavenumber. At $m=0$ it is $ω_(k+k_1)$, which is smaller than the right side by @no-three. At $m=k$ it is $ω_(2k+k_1)+ω_k>ω_(k_1)+ω_k$, and at $m=k_1$ it is $ω_(k+2k_1)+ω_(k_1)>ω_k+ω_(k_1)$. A continuous growing function takes the value in between once.]

Two waves to the right can thus feed a shorter wave $k_3$ and a wave $-m$ that runs back. In a periodic box the real root must also lie on the wavenumber lattice for exact resonance. Its strength is @depth-strength below, which holds for wavenumbers of both signs. For two equal waves $κ$ the strength vanishes on deep water. At $κ d=0.87$ its magnitude divided by the self-interaction is about $0.174999$. Solving @echo and evaluating this ratio at the 501 values of $κ d$ from 2 to 12 in steps of 0.02 gave a largest sample of about $0.0290035$. The water does send this wave back. At the depth where the waves 4 and 9 of a box and the wave $-1$ resonate, the full equations let the wave $-1$ grow steadily over eighty periods, at #number("backRate") times the rate of the formula.

The resonance requires $k_3>k+k_1$. It is absent within a fixed band whose largest wavenumber is at most twice the smallest. A narrow initial spectrum alone gives no such guarantee once the spectrum spreads. A wider sea near the bottom can lose energy to waves that run back. We leave them out. What remains is @one-way-equation, and only the strength is unknown.

== How does the water answer two waves? <answer>

A free wave is
$ η=p thin e^(i(κ x-ν_w t)), quad Ψ=-(i g)/ν_w p thin e^(i(κ x-ν_w t)), quad w=-i ν_w p thin e^(i(κ x-ν_w t)), quad ν_w^2=g G_κ. $ <signed>
It solves the linear equations $η_t=hat(G)Ψ$ and $Ψ_t=-g η$ for either sign of $ν_w$. By @amplitude each amplitude $b_k$ enters the sea as the wave with $κ=k$, $ν_w=ω_k$ and $p=sqrt(ω_k\/(2g)) thin b_k$. Its conjugate enters as the wave with $κ=-k$, $ν_w=-ω_k$ and $p=sqrt(ω_k\/(2g)) thin overline(b_k)$. This sign convention saves us a table of cases.

Take two of them, $(κ_1,ν_1,p_1)$ and $(κ_2,ν_2,p_2)$, and put $q=κ_1+κ_2$ and $ν=ν_1+ν_2$. The cubic energy @depth-parts adds the quadratic terms to the motion @canonical,
$ η_t=hat(G)Ψ-(η Ψ_x)_x-hat(G)(η w), quad Ψ_t=-g η-1/2 (Ψ_x^2-w^2). $ <second-order>
In them the two waves meet. The product of their amplitudes appears with the numbers
$ X=q(κ_1/ν_1+κ_2/ν_2)-(G_q ν)/g, quad Y=-(g κ_1 κ_2)/(ν_1 ν_2)-(ν_1 ν_2)/g. $ <push>

#lemma[The two waves add $-i g X p_1 p_2 e^(i(q x-ν t))$ to the rate of $η$ and $g Y p_1 p_2 e^(i(q x-ν t))$ to that of $Ψ$. If $q≠0$, the water answers with
$ η_2=(G_q Y-ν X)/(g G_q-ν^2) g p_1 p_2 e^(i(q x-ν t)), quad
  Ψ_2=i (g X-ν Y)/(g G_q-ν^2) g p_1 p_2 e^(i(q x-ν t)), $ <response>
and the denominator is never zero. If $q=0$, nothing moves.] <bound-pair>
#proof[*The push.* By @signed the slope $Ψ_x$ of a wave is $g κ p\/ν_w$ times its exponential. The products $η Ψ_x$ and $η w$ of the two waves have the coefficients $g(κ_1\/ν_1+κ_2\/ν_2)p_1 p_2$ and $-i ν p_1 p_2$, since each wave may supply either factor. The rate of $η$ is $-i q$ times the first one and $-G_q$ times the second one, which is $-i g X p_1 p_2$. In $-(Ψ_x^2-w^2)\/2$ the product appears twice, and the coefficient is $-g^2 κ_1 κ_2 p_1 p_2\/(ν_1 ν_2)-ν_1 ν_2 p_1 p_2=g Y p_1 p_2$.

*The answer.* A field $η_2,Ψ_2$ that turns with the frequency $ν$ satisfies
$ -i ν η_2=G_q Ψ_2-i g X p_1 p_2, quad -i ν Ψ_2=-g η_2+g Y p_1 p_2. $
Multiply the first equation by $i ν$ and insert $η_2$ from the second one, and the other way round. This gives @response.

*The denominator.* It is $ω_q^2-ν^2$. If $ν_1$ and $ν_2$ have one sign, then $abs(ν)=ω_(κ_1)+ω_(κ_2)>ω_q$. If they differ, then $abs(ν)=abs(ω_(κ_1)-ω_(κ_2))<ω_q$, because $κ_1=q-κ_2$ and $κ_2=q-κ_1$. Both inequalities are those of @no-three.

*No wavenumber.* For $q=0$ we have $G_q=X=0$, and $Y$ adds to $Ψ$ a term that is constant in space but may vary in time. Only $Ψ_x$ and $w$ enter the motion, so nothing changes.]

The last case includes a wave and its conjugate, as well as opposite waves of equal length. Volume fixes the mean level and the periodic potential excludes a mean current. *Both stay zero in our box.*

*Shallow water.* The two squares in @response can agree to machine precision. Put $τ_j=tanh(κ_j d)$ with the sign of $κ_j$. The addition law gives $G_q (1+τ_1 τ_2)=q(τ_1+τ_2)$. With $ν_j^2=g κ_j τ_j$, expansion of the square gives the form used to recover the surface,
$ g G_q-ν^2=τ_1 τ_2 (g^2 (κ_1\/ν_1-κ_2\/ν_2)^2-g G_q). $ <shallow-denominator>

If a wave meets itself, its square holds each product once and not twice. The answer is then half of @response.

== What is the strength at any depth? <strength>

New fields without a cubic energy are the free waves, and the water carries their answers on top of them. An answer costs energy, as a spring does under a load. The load gives its full work, and half of it stays in the spring. What remains is the quartic energy of the free waves and half the work of the cubic part on the answer.

#lemma[In the new fields the quartic energy is
$ cal(H)'_4=cal(H)_4 (u)+1/2 thin dif cal(H)_3 (u)[u_2], $ <half-work>
where $u$ stands for the free waves $η,Ψ$, and $u_2$ is the sum of the answers @response of all their pairs.] <spring>
#proof[By @no-three the frequency $Δ$ left over by three waves is never zero, and no term of $cal(H)_3$ contains the wavenumber zero. As in the proof of @opposite we may divide each of its terms by $-i Δ$. The result is a cubic functional $cal(S)$ with ${cal(H)_2,cal(S)}=cal(H)_3$. The first step in the proof of @left-over needs nothing else, and it gives
$ cal(H)'_4=cal(H)_4-1/2 {cal(H)_3,cal(S)}. $
The bracket is the rate of $cal(H)_3$ along the motion of $cal(S)$. Hence it is $dif cal(H)_3 (u)[u_τ]$, where $u_τ$ is the rate of the fields. The water corresponds to the flow parameter $τ=-1$. Its fields are $u-u_τ$ up to terms of third order. So $u_2=-u_τ$ is what the water adds to the free waves at the second order. The new fields have no cubic energy, and up to this order they move as free waves. The sum $u+u_2$ then solves @second-order up to terms of the third order. Each pair in $u_2$ turns with its frequency $ν$, and @bound-pair determines it.]

#theorem[Let the four nonzero wavenumbers satisfy $k+k_1=k_2+k_3$, and take the waves $(-k,-ω_k)$, $(-k_1,-ω_(k_1))$, $(k_2,ω_(k_2))$ and $(k_3,ω_(k_3))$. They can be split into two pairs $A$ and $B$ in three ways. Then
$ Λ=1/8 sqrt(ω_k ω_(k_1) ω_(k_2) ω_(k_3)) thin sum_(A|B) (C_A+C_B-(G_q ν_A ν_B)/g^2+W_(A B)+W_(B A)), $ <depth-strength>
where $q$ is the wavenumber of the pair $A$, the numbers $X$ and $Y$ of each pair are those of @push, and
$ C=1/g (κ_2^2 ν_1/ν_2+κ_1^2 ν_2/ν_1), quad
  W_(A B)=(g X_A X_B-G_q Y_A Y_B+ν_A (X_A Y_B-X_B Y_A))/(2(g G_q-ν_A^2)). $ <work>
A split with $q=0$ contributes $C_A+C_B$ only.] <strength-theorem>
#proof[Let the four waves have the amplitudes $p_1,…,p_4$. We collect the terms of @half-work that contain the product $p_1 p_2 p_3 p_4$. In one split let $A$ hold the first two waves and $B$ the others. Their wavenumbers are $q$ and $-q$.

*The quartic part.* The pair $A$ contributes $-i ν_A p_1 p_2$ to $η w$, and $B$ contributes $-i ν_B p_3 p_4$. In $⟨(η w)hat(G)(η w)⟩\/2$ the two orders cancel the factor one half and give $-G_q ν_A ν_B p_1 p_2 p_3 p_4$. In $⟨η^2 w Ψ_(x x)⟩\/2$ one pair supplies $w Ψ_(x x)$ and the other one $η^2$, which holds its product twice. By @signed the second derivative $Ψ_(x x)$ of a wave is $i g κ^2 p\/ν_w$ times its exponential. The pair $A$ gives $w Ψ_(x x)$ the coefficient $g(κ_2^2 ν_1\/ν_2+κ_1^2 ν_2\/ν_1)p_1 p_2=g^2 C_A p_1 p_2$. Together with the exchanged roles this makes $g^2 (C_A+C_B)p_1 p_2 p_3 p_4$.

*The work.* For a small change $η_2,Ψ_2$ of the fields
$ dif cal(H)_3[u_2]=⟨1/2 (Ψ_x^2-w^2)η_2-((η Ψ_x)_x+hat(G)(η w))Ψ_2⟩. $
Let $A$ answer and let $B$ push. By @bound-pair the factor of $η_2$ is $-g Y_B p_3 p_4$ and that of $Ψ_2$ is $-i g X_B p_3 p_4$. With @response the sum is
$ (-Y_B (G_q Y_A-ν_A X_A)+X_B (g X_A-ν_A Y_A))/(g G_q-ν_A^2) g^2 p_1 p_2 p_3 p_4=2g^2 W_(A B) p_1 p_2 p_3 p_4. $
Half of it, and the same with exchanged roles, gives $g^2 (W_(A B)+W_(B A))$.

*The factor.* The product of the four numbers $p$ is $sqrt(ω_k ω_(k_1) ω_(k_2) ω_(k_3)) thin overline(b_k b_(k_1))b_(k_2)b_(k_3)\/(4g^2)$. The sum in @natural holds each such term four times with the factor $Λ\/2$, which makes $2Λ$. Divide by two to find @depth-strength. If some of the four waves are equal, treat them as different ones with the same wavenumber. Both sides are linear in each of the four amplitudes, and the formula stays.]

The proof never uses that the waves run along one line. In two horizontal directions read $κ_1 κ_2$ and $q κ_1$ as scalar products and $κ_1^2$ as the square of a length. Two waves of equal length that meet head on have $q=0$. Their contribution to $Ψ$ oscillates in time but has no spatial gradient. The call `interaction(k, k₁, k₂; depth)` evaluates the formula for numbers and for vectors.

The symmetric strength at any depth is due to #cite(<Krasitskii1994>,supplement:[p. 11, Eq. (3.25)]). His number is ours divided by $4π^2$. He writes it with the coefficients of pp. 15–16 and with a function $Z^((2))$ whose appendix was left with the journal, see the footnote on p. 10. The page number following Eq. (3.23) on p. 11 is a placeholder. Reconstructing the function from Eqs. (2.13) and (2.17) gave agreement with @depth-strength in a calculation at 75 decimal places on sampled quartets in one and two horizontal dimensions. For a scalar example set $g=1$ and $d≈0.2378870917492425$. The quartet $(9,-1;4,4)$ then gives $Λ≈-20.89915719$.

On deep water the sum over the three splits must shrink to @natural for waves that run one way. It does, although no single term shows it. A calculation should use the short form there.

== Does one wave keep the frequency of Stokes? <one-at-depth>

One wave tests the theorem by hand. The four waves are $(-κ,-ω)$ twice and $(κ,ω)$ twice. With $σ=tanh(κ d)$ we have $ω^2=g κ σ$.

*Two splits* join a wave to its conjugate. They have $q=0$ and contribute $C_A+C_B=-4κ^2\/g$ each.

*One split* joins equal waves. Here $C_A+C_B=4κ^2\/g$. The pair $(κ,ω),(κ,ω)$ has $q=2κ$ and $ν=2ω$. The double-angle formula gives $G_q=4κ σ\/(1+σ^2)$, and
$ X=(4κ^2)/ω (1-σ^2)/(1+σ^2), quad Y=-κ (1+σ^2)/σ, quad g G_q-ν^2=-(4g κ σ^3)/(1+σ^2). $ <double>
The conjugate pair has the numbers $-X$ and $Y$ and the frequency $-ν$. Therefore
$ W_(A B)+W_(B A)=-(g X^2+G_q Y^2-2ν X Y)/(g G_q-ν^2)
  =κ^2/(g σ^4) (4(1-σ^2)^2/(1+σ^2)+(1+σ^2)^2+4(1-σ^4)). $
The last term of the bracket in @depth-strength is $-G_q ν_A ν_B\/g^2=16κ^2 σ^2\/(g(1+σ^2))$. Since
$ 4(1-σ^2)^2+16σ^6=4(1+σ^2)(1-3σ^2+4σ^4), $
the whole sum over the splits is
$ κ^2/(g σ^4) (4-12σ^2+16σ^4+(1+σ^2)^2+4-4σ^4-4σ^4)=κ^2/(g σ^4) (9-10σ^2+9σ^4). $
Multiply by $ω^2\/8=g κ σ\/8$ to find the strength of a wave with itself,
$ Λ(κ,κ;κ,κ)=S(κ)=κ^3 (9-10σ^2+9σ^4)/(8σ^3). $ <stokes-strength>
A wave of the amplitude $a$ in metres has $abs(b)^2=g a^2\/(2ω)$, so its frequency is
$ ω+S abs(b)^2=ω(1+(9-10σ^2+9σ^4)/(16σ^4) κ^2 a^2). $ <stokes-depth>
This is the result for zero mean level and zero mean current, see #cite(<Whitham1974>,supplement:[p. 474, Eq. (13.123)]). On deep water $σ=1$, and the shift is $κ^2 a^2\/2$, reviewed in #cite(<Craik2005>,supplement:[p. 32, Eq. (4a)]).

*The second harmonic.* The answer of the wave to itself is half of @response with the numbers @double and $p=a\/2$. The numerator is $G_q Y-ν X=-4κ^2 (3-σ^2)\/(1+σ^2)$, and
$ η=a cos θ+(3-σ^2)/(4σ^3) κ a^2 cos 2θ+…, quad θ=κ x-ω t. $ <second-harmonic>
In shallow water the factor grows like $3\/(4(κ d)^3)$, as noted in #cite(<Craik2005>,supplement:[p. 30]). We shall need it.

== Why does the strength jump? <jump-section>

Let two waves $κ$ feed their neighbours $κ-m$ and $κ+m$. One expects that the strength tends to $S(κ)$ as $m$ tends to zero. @fig-jump shows that it does not.

#drawing("jump",caption:[The strength of the interaction at finite depth. Left, two waves $κ$ feed the waves $κ-m$ and $κ+m$. The curves do not end at the values for equal waves, which are the hollow circles at $m=0$. Right, the two values at $m=0$ against the depth. For near neighbours the sign changes at $κ d≈1.363$, and in shallower water a long modulation no longer grows.]) <fig-jump>

#proposition[Let $c=dif ω\/dif κ$ be the group speed and $ω_d=∂ω\/∂d=g κ^2 (1-σ^2)\/(2ω)$. As $m$ tends to zero through nonzero values,
$ Λ(κ,κ;κ-m,κ+m) -> S(κ)-(g κ^2+2c κ ω_d+d thin ω_d^2)/(g d-c^2). $ <close-waves>] <jump>
#proof[All parts of @depth-strength are continuous at $m=0$ except $W$ in the two splits that join a wave $κ$ to a neighbour. In one of them $A$ holds $(-κ,-ω)$ and $(κ-m,ω_(κ-m))$, and $B$ holds $(-κ,-ω)$ and $(κ+m,ω_(κ+m))$. To the lowest order in $m$
$ q=-m, quad ν_A=-c m=-ν_B, quad X_A=-(2κ m)/ω=-X_B, quad Y_A=Y_B=(ω^2)/g-(g κ^2)/ω^2=-(2ω_d)/ω, $
where the last step uses $ω^2=g κ σ$. The numerator of $W_(A B)$ is
$ -(4g κ^2 m^2)/ω^2-d m^2 (4ω_d^2)/ω^2-c m (4κ m)/ω (2ω_d)/ω=-(4m^2)/ω^2 (g κ^2+2c κ ω_d+d thin ω_d^2), $
and its denominator is $2(g d-c^2)m^2$. By strict concavity in @no-three the group speed $c$ lies below the right derivative $sqrt(g d)$ at zero. Thus $g d-c^2>0$ and the factor $m^2$ cancels for $m≠0$. The number $W_(B A)$ has the same limit, and the other split gives the same two numbers. Four such terms times $ω^2\/8$ make the last term of @close-waves. For equal waves the theorem leaves them out.]

*Where does the water go?* Under a group the waves carry water forward at a rate $κ abs(B)^2$ per unit width. Here $B$ is the slowly varying sum of the canonical amplitudes $b_k$ after removing the carrier. Where the group ends, so does the transport. A return current $U$ develops and the mean surface moves by $ζ$. Both change the frequency of each short wave, by $κ U+ω_d ζ$.

#drawing("return",placement:none,caption:[Schematic of a uniform train and an isolated group at finite depth. The upper arrows show the wave transport. The lower arrow shows the return current. The dashed curve gives the local mean level, with its depression exaggerated. A uniform train with prescribed zero mean current can carry water round a periodic interval.]) <fig-return>

For a group much longer than the depth the current is nearly uniform from surface to bed. Write $I=abs(B)^2$. The long waves obey the mass and momentum balances
$ ζ_t=-(d U+κ I)_x, quad U_t=-(g ζ+ω_d I)_x. $ <long-waves>
To obtain the sources, write $U=φ_x$ for the gradient of the long-wave potential. A depth change and a current give the local wave energy $[ω(κ,d+ζ)+κ U]I$ per unit density and area. Expanding to first order in the long fields and adding their own energy gives the density
$ cal(E)=1/2 (g ζ^2+d U^2)+(ω+ω_d ζ+κ U)I. $
Hamilton's equations for $ζ$ and $φ$ give $ζ_t=-∂_x (∂cal(E)\/∂U)$ and $φ_t=-∂cal(E)\/∂ζ$. Differentiating the second in $x$ gives the pressure gradient in @long-waves. For the response travelling at the group speed $c$ take $∂_t=-c ∂_x$. For an isolated group with water at rest far away, integration gives $c ζ=d U+κ I$ and $c U=g ζ+ω_d I$. Thus
$ U=-(g κ+c ω_d)/(g d-c^2) I, quad ζ=-(c κ+d thin ω_d)/(g d-c^2) I. $ <under-group>
These are the balances and solution of #cite(<Longuet-Higgins1962a>,supplement:[p. 490, Eqs. (3.22)–(3.26)]), with their $h=d$ and $c_g=c$. The current runs against the waves and the level is low. Insert both into $κ U+ω_d ζ$ to find the last term of @close-waves times $I$. In a periodic interval with prescribed zero mean level and current, replace $I$ in @under-group by $I-⟨I⟩$. Only the varying part of the intensity drives this response.

For a uniform train that varying part vanishes. A different start is easy to describe. A current $U$ and a level $ζ$ change the frequency of each wave $k$ by $k U+ω_d ζ$. In a tank with closed ends, for instance, no water is carried through a section on average, and one adds $U=-sum k abs(b_k)^2\/d$.

The two values have worried the literature, because a formula for the continuous plane needs one number at $m=0$. For waves along one line #cite(<Janssen2007a>,supplement:[p. 2394, Eq. (34)]) took the limit of near neighbours. They found the number of @close-waves, and with it the critical depth $κ d≈1.363$ established in #cite(<Whitham1967>,supplement:[p. 410]) and #cite(<Benjamin1967a>,supplement:[p. 429]). The analysis by #cite(<Gramstad2014>,supplement:[pp. 255–256]) relates the choice to the mean level and the mean current and gives them equations of their own (pp. 263–264, Eq. (3.20)). Another choice averages the limit over all directions of approach, as in #cite(<Pezzutto2023>,supplement:[pp. 7–8, Eqs. (2.18) and (2.26)]). *A periodic box needs no choice.* Its waves are either equal or a finite step $2π\/ℓ$ apart, and each case has its number.

== How does the surface come back at finite depth? <surface-depth>

On deep water the change of variables was the flow of Burgers' equation, and the characteristics gave the surface in closed form. At finite depth no such form is known, but the flow is. By the proof of @spring the fields move with the rate $-u_τ$, which is the sum of the answers of all pairs. *Start from the free waves and add the answers of the momentary fields for one unit of the parameter.* The result is the surface with its bound waves. The fields hold waves of both directions on the way. By @signed the coefficients $η_κ$ and $Ψ_κ$ are the sum of two free waves with the frequencies $ν_w=±ω_κ$ and the amplitudes $(η_κ+i ν_w Ψ_κ\/g)\/2$. To go from a measured surface to the free waves, follow the same flow backwards for one unit. The calls `surface_elevation`, `surface_potential` and `coefficients(p, η, ψ)` do this with a solver of high order. On deep water the same flow is the equation of Burgers again.

What is left out? The second change of variables, which removes the terms without resonance, also moves the surface at the third order. On deep water it does nothing to a single wave. Here it does, and @fig-shallow shows how much.

#drawing("shallow",caption:[A wave in shallow water. Left, a free wave of the steepness 0.15 at $κ d=1$ and the surface with its bound waves. Right, the root mean square error of the rates $η_t$ and $Ψ_t$ of such a surface against the full equations, for the steepness 0.025, 0.05 and 0.1 at three depths. It stays below $0.3 thin s^2$, where $s$ is the share of the second harmonic.]) <fig-shallow>

== How shallow is too shallow? <too-shallow>

The derivation wants the answers to be small against the free waves. For a single wave their ratio is the share of the second harmonic in @second-harmonic,
$ s=(3-σ^2)/(4σ^3) κ a. $ <share>
On deep water $s=κ a\/2$. At $κ d=1$ it is $1.4κ a$ and at $κ d=1\/2$ already $7.1κ a$. @stokes-table compares the motion of the surface with the full equations. Its error is less than $0.3 thin s^2$ in all these cases. The free wave alone is wrong by between a quarter and seven tenths of $s$.

#figure(kind:table,placement:none,numbers-table("stokes",compact:true),caption:[The relative error of the rates $η_t$ and $Ψ_t$ as a root mean square, whichever is larger, for one wave on shallow water. The third column is the share $s$ of the second harmonic. The last two hold the error of the free wave alone and of the surface with its bound waves.]) <stokes-table>

*A rule.* Compute $s$ from the depth and from the height of your waves, with $a$ as half the height from trough to crest. In the single-wave tests with $s<0.1$, the error of the rates stays below a third of a per cent. The solver measures the same share for the whole sea at the start of a run, as the ratio of the root mean squares of the bound and of the free elevation. It refuses a sea above 0.175. In water that is shallower still, the waves are long, and an equation for long waves is the better choice.

*The cost.* On deep water the four waves could be summed by products of fields. For the strength in @depth-strength no product form is known. The solver keeps the strengths of all quartets, about $N^3\/6$ numbers for $N$ waves, and sums over them. For 256 waves the stored strengths take about 23 megabytes. Each doubling multiplies both storage and the number of terms by about eight.
