// Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
#import "/WaterWaveDocs/manual.typ": *
= From the water to one equation <derivation>

The Schrödinger equation follows a narrow band about one carrier. On deep water a sea with long and short waves obeys an equation that is hardly longer, as long as all its waves run one way. The equation is due to #cite(<Dyachenko2011>). This chapter derives it from the motion of the water, step by step, because the printed forms differ. The first one has lost a factor of two and a projection, and without them the equation belongs to another sea.

Three facts carry the derivation. The cubic terms of the energy disappear in a change of variables, and this change is a flow of Burgers' equation. The quartic terms that are left join two waves to two others by one short formula. Four waves that run one way never resonate, except in pairs, and this leaves us a choice of the interaction. We take the one that turns the sum over four waves into products of fields.

Lengths are in metres and times in seconds here, $x$ is the position along the train and $t$ the time. All fields have the period $ℓ$, and $⟨f⟩$ is the mean over one period. A subscript $x$, $z$ or $t$ marks a derivative and an overline the complex conjugate.

#notation(key:"derivation")

== What is the energy of the waves? <water-energy>

The water is infinitely deep, without viscosity and without vorticity. Its velocity is the gradient of a potential $φ(x,z,t)$ with $φ_(x x)+φ_(z z)=0$ below the surface $z=η(x,t)$, and the motion dies out far below. Write $Ψ(x,t)=φ(x,η(x,t),t)$ for the potential at the surface. As shown in #cite(<Zakharov1968>,supplement:[p. 190, Eq. (1.6)]), these two functions of $x$ and $t$ carry the whole motion,
$ η_t=(δ cal(H))/(δ Ψ), quad Ψ_t=-(δ cal(H))/(δ η), quad
  cal(H)=1/2 ⟨ integral_(-∞)^η (φ_x^2+φ_z^2) dif z+g η^2 ⟩. $ <canonical>
The variational derivative $δ cal(H)\/δ η$ is the function whose product with a small change of $η$ has the mean $δ cal(H)$. Thus $cal(H)$ is the energy per unit length and width, divided by the density. We measure $η$ from the mean level, so $⟨η⟩=0$ at all times.

The operator $hat(k)$ multiplies the Fourier component of wavenumber $k$ by $abs(k)$. A wave dies out downwards like $e^(abs(k)z)$. To first order the field
$ w=hat(k)Ψ $
is therefore the upward velocity of the surface.

We expand about the flat surface, multiplying both fields by the same small parameter. Take smooth periodic data with fixed zero mean elevation and fix the additive constant of the potential. For trigonometric polynomials each homogeneous order involves finite sums. Keep all intermediate harmonics in products and brackets before restricting the result to a band. The expansion identifies coefficients order by order and supplies no uniform bound on the remainder.

#lemma[For small waves $cal(H)=cal(H)_2+cal(H)_3+cal(H)_4$ up to terms of the fifth order, with
$ cal(H)_2=1/2 ⟨Ψ w+g η^2⟩, quad cal(H)_3=1/2 ⟨η (Ψ_x^2-w^2)⟩, quad
  cal(H)_4=1/2 ⟨(η w)hat(k)(η w)+η^2 w Ψ_(x x)⟩. $ <parts>] <expansion>
#proof[Let $f$ collect the traces at $z=0$ of the successive potentials on the flat reference domain. There $φ=e^(z hat(k))f$ order by order. This construction requires no continuation of the physical potential above a trough. Taylor's formula gives $Ψ=f+η hat(k)f+η^2 hat(k)^2 f\/2$ up to the third order in $η$. Solve for $f$ by inserting the equation into itself twice, and use $hat(k)^2=-∂_x^2$. Then
$ f=Ψ-η w+η hat(k)(η w)+1/2 η^2 Ψ_(x x). $
By Green's formula the mean of the integral in @canonical is the mean of $Ψ(φ_z-η_x φ_x)$ at the surface. This flux through the surface is $-J_x$, where $J=integral_(-∞)^η φ_x dif z$ is the discharge, because $φ_(z z)=-φ_(x x)$. One integration by parts leaves $⟨Ψ_x J⟩$. The integral up to $z=0$ contributes $hat(k)^(-1)f_x$ to $J$, and the signed integral from zero to $η$ contributes $η f_x+η^2 hat(k)f_x\/2$. Since $-∂_x hat(k)^(-1)∂_x=hat(k)$, twice the kinetic energy is
$ ⟨Ψ hat(k)f⟩+⟨η Ψ_x f_x⟩+1/2 ⟨η^2 Ψ_x hat(k)f_x⟩. $
Insert $f$. In a mean $hat(k)$ may move from one factor to the other, and $hat(k)Ψ_x=w_x$. The terms without $η$ give $⟨Ψ w⟩$. The terms with one factor $η$ give $-⟨η w^2⟩+⟨η Ψ_x^2⟩$. The terms with two of them are
$ ⟨(η w)hat(k)(η w)⟩+1/2 ⟨η^2 w Ψ_(x x)⟩-⟨η Ψ_x (η w)_x⟩+1/2 ⟨η^2 Ψ_x w_x⟩. $
An integration by parts turns the third of them into
$ -1/2 ⟨(η^2)_x Ψ_x w⟩-⟨η^2 Ψ_x w_x⟩=1/2 ⟨η^2 w Ψ_(x x)⟩-1/2 ⟨η^2 Ψ_x w_x⟩, $
and the sum is $⟨(η w)hat(k)(η w)+η^2 w Ψ_(x x)⟩$.]

== Why can the cubic terms be removed? <cubic-terms>

Two nonzero free waves on deep water can generate bound harmonics but cannot excite a third free wave resonantly. The three frequencies would have to satisfy $sqrt(abs(k_1+k_2))=sqrt(abs(k_1))+sqrt(abs(k_2))$, but the left side is smaller unless one wave is missing. The cubic part of the energy therefore only distorts the waves, and new variables can take the distortion in.

Let $tilde(f)$ be the field whose component of wavenumber $k$ is that of $f$ times $-i$ for $k>0$, times $i$ for $k<0$ and zero for $k=0$. The definition gives five rules, the first three for fields of zero mean and the last two for any field,
$ tilde(tilde(f))=-f, quad ⟨tilde(f)tilde(g)⟩=⟨f g⟩, quad ⟨tilde(f)g⟩=-⟨f tilde(g)⟩, quad
  hat(k)f=tilde(f)_x, quad hat(k)tilde(f)=-f_x. $ <rules>
The sum $f+i tilde(f)$ has no negative wavenumbers, and neither has a product of two such sums. If a field $R+i I$ with real $R$ and $I$ has no negative wavenumbers, then $I=tilde(R)$ up to a constant. In particular $Ψ_x+i w$ is such a sum, because $w=hat(k)Ψ$ is the field $tilde(Ψ_x)$. Its square shows that
$ 2Ψ_x w=tilde((Ψ_x^2-w^2)) $ <square>
up to a constant.

For a functional $cal(S)$ let the two fields move with a parameter $s$ by $η_s=δ cal(S)\/δ Ψ$ and $Ψ_s=-δ cal(S)\/δ η$. To see why the motion keeps the form of @canonical, write $J$ for the canonical matrix with $J^⊤=-J$ and $J^2=-I$. The derivative $M$ of the flow obeys $M'=J cal(S)'' M$ with $M(0)=I$. Symmetry of the Hessian gives $(M^⊤ J M)'=0$, so $M^⊤ J M=J$. Along it another functional $cal(F)$ changes at the rate
$ {cal(F),cal(S)}=⟨(δ cal(F))/(δ η) (δ cal(S))/(δ Ψ)-(δ cal(F))/(δ Ψ) (δ cal(S))/(δ η)⟩. $ <bracket>

#proposition[Take $cal(S)=⟨w tilde(η)^2⟩\/2$. Its motion is
$ tilde(η)_s+tilde(η) tilde(η)_x=0, quad tilde(Ψ)_s+tilde(η) tilde(Ψ)_x=0, $ <flow>
where the second equation holds up to a constant in $x$, and ${cal(H)_2,cal(S)}=cal(H)_3$.] <burgers>
#proof[A change of $Ψ$ gives $δ cal(S)\/δ Ψ=hat(k)(tilde(η)^2)\/2$. Hence $η_s=hat(k)(tilde(η)^2)\/2$, and the last rule of @rules makes this $tilde(η)_s=-(tilde(η)^2)_x\/2$. A change of $η$ gives $⟨w tilde(η) tilde(δ η)⟩=-⟨tilde((w tilde(η)))δ η⟩$, so that $Ψ_s$ is the field $tilde((w tilde(η)))$. Apply the first rule to find $tilde(Ψ)_s=-w tilde(η)+⟨w tilde(η)⟩$, where $w=tilde(Ψ)_x$.

The functional $cal(H)_2$ has the derivatives $g η$ and $w$. Hence
$ {cal(H)_2,cal(S)}=g/2 ⟨η hat(k)(tilde(η)^2)⟩+⟨w tilde((w tilde(η)))⟩. $
The first mean is that of $tilde(η)_x tilde(η)^2$, a third of $(tilde(η)^3)_x$, and vanishes. The second one is $-⟨tilde(w)w tilde(η)⟩$, and $tilde(w)=-Ψ_x$. By @square and the second rule
$ ⟨Ψ_x w tilde(η)⟩=1/2 ⟨(Ψ_x^2-w^2)η⟩=cal(H)_3. $]

The first equation is that of Burgers without viscosity, and the second carries $tilde(Ψ)$ along with it. This form of the change of variables is due to #cite(<Craig2016a>,supplement:[Theorem 3.9]). It can be solved in closed form. Let the motion start at $s=0$ from new fields $η'$ and $Ψ'$, and let the water have the fields at $s=-1$. Each value moves with the constant speed $tilde(η)'$, so that
$ tilde(η)(x)=tilde(η)'(y), quad tilde(Ψ)(x)=tilde(Ψ)'(y), quad x=y-tilde(η)'(y). $ <characteristics>
The second relation holds up to a constant, which moves nothing. The map from $y$ to $x$ is one to one as long as the slope of $tilde(η)'$ stays below one. @fig-steepening shows what the change does to a single wave.

#drawing("steepening",caption:[The change of variables at work on a wave of the steepness 0.3. Left, each value of the conjugate field moves by its own height along the thin lines, to the left where it is positive and to the right where it is negative. Right, the surface that belongs to it. Its crests become narrow and high, and its troughs wide and flat.]) <fig-steepening>

== Which quartic terms are left? <left-terms>

#theorem[In the new fields the energy has no cubic part. Its quartic part is
$ cal(H)'_4=cal(H)_4 (η,Ψ)-cal(H)_4 (tilde(η),Ψ)
  =-2 "Re" sum min(k,k_1,k_2,k_3) overline(w_k w_(k_1)) η_(k_2) η_(k_3), $ <left>
where $w_k$ and $η_k$ are the Fourier coefficients of $w$ and $η$, and the sum runs over the positive wavenumbers with $k+k_1=k_2+k_3$.] <left-over>

The first equality is Theorem 4.1 of #cite(<Craig2016a>). One wave checks the factor in the second. Take $η=Ψ=cos x$ on a period $2π$. The two quartic energies per unit length are $-1\/16$ and $1\/16$, so the difference is $-1\/8$. The integral over the period is $-π\/4$.

In the edition published online on 9 May 2016, Theorem 4.2 gives twice this integral. Each of the two surviving quartets in (4.17) has four coefficients $sqrt(π\/2)$ and weight $1\/π$ from (4.18). The factor can be traced to the Fourier sum for $H^((4))$ just above Section 2.2. The two halves in (2.3) and (2.5) and the integral of four normalised modes give the prefactor $-1\/(8π)$ there. This halves the printed weights in (4.18)–(4.20).

The following proof avoids a table of signs. We drop the primes in it.

#proof[*The expansion.* Let $cal(F)$ be any functional. Its value at $s=-1$ is $cal(F)-{cal(F),cal(S)}+{{cal(F),cal(S)},cal(S)}\/2$ up to terms with three brackets, by Taylor's formula in $s$. Each bracket raises the order by one. By @burgers the terms of the third order are $cal(H)_3-{cal(H)_2,cal(S)}=0$. Those of the fourth order are
$ cal(H)_4-{cal(H)_3,cal(S)}+1/2 {cal(H)_3,cal(S)}=cal(H)_4-1/2 {cal(H)_3,cal(S)}. $

*The bracket.* The derivatives of $cal(H)_3$ are $(Ψ_x^2-w^2)\/2$ with respect to $η$ and $-(η Ψ_x)_x-hat(k)(η w)$ with respect to $Ψ$. By @square and the first rule the former is the field $-tilde((Ψ_x w))$ up to a constant. The rules of @rules and integrations by parts give
$ {cal(H)_3,cal(S)} &= -1/2 ⟨tilde((Ψ_x w))hat(k)(tilde(η)^2)⟩-⟨((η Ψ_x)_x+hat(k)(η w))tilde((w tilde(η)))⟩ \
  &= 1/2 ⟨(Ψ_x w)_x tilde(η)^2⟩+⟨w tilde(η)(hat(k)(η Ψ_x)-(η w)_x)⟩. $
The product of $η+i tilde(η)$ and $Ψ_x+i w$ has no negative wavenumbers. Hence $η w+tilde(η)Ψ_x$ is the field $tilde((η Ψ_x-tilde(η)w))$ up to a constant. Its derivative is
$ (η w)_x+(tilde(η)Ψ_x)_x=hat(k)(η Ψ_x)-hat(k)(tilde(η)w). $
The last bracket above is therefore $hat(k)(tilde(η)w)+(tilde(η)Ψ_x)_x$. Moreover
$ ⟨w tilde(η)(tilde(η)Ψ_x)_x⟩=1/2 ⟨w Ψ_x (tilde(η)^2)_x⟩+⟨tilde(η)^2 w Ψ_(x x)⟩=-1/2 ⟨(Ψ_x w)_x tilde(η)^2⟩+⟨tilde(η)^2 w Ψ_(x x)⟩. $
The sum is ${cal(H)_3,cal(S)}=⟨(tilde(η)w)hat(k)(tilde(η)w)+tilde(η)^2 w Ψ_(x x)⟩=2cal(H)_4 (tilde(η),Ψ)$, which proves the first equality.

*The cancellation.* Let $η_+$ and $w_+$ be the parts of $η$ and $w$ with positive wavenumbers. Then
$ η=η_++overline(η_+), quad tilde(η)=-i η_++i overline(η_+), quad w=w_++overline(w_+), quad Ψ_x=i w_+-i overline(w_+). $
Put $X=η_+w$. Then $η w=X+overline(X)$ and $tilde(η)w=-i(X-overline(X))$, hence
$ ⟨(η w)hat(k)(η w)⟩-⟨(tilde(η)w)hat(k)(tilde(η)w)⟩=4 "Re" ⟨X hat(k)X⟩, quad η^2-tilde(η)^2=4 "Re" (η_+^2), $
and the difference of the two energies is
$ cal(H)'_4=2 "Re" ⟨X hat(k)X+η_+^2 w Ψ_(x x)⟩. $
A product of fields with positive wavenumbers has the mean zero. In $⟨X hat(k)X⟩$ this leaves the square of $η_+overline(w_+)$ and the mixed term. On a field with positive wavenumbers $hat(k)=-i∂_x$. The mixed term is
$ 2⟨η_+overline(w_+)hat(k)(η_+w_+)⟩ &= -i⟨(η_+^2)_x overline(w_+)w_++2η_+^2 overline(w_+)w_(+,x)⟩ \
  &= -i⟨η_+^2 (overline(w_+)w_(+,x)-overline(w_(+,x))w_+)⟩. $
The other product gives
$ ⟨η_+^2 w Ψ_(x x)⟩=i⟨η_+^2 (overline(w_+)w_(+,x)-w_+overline(w_(+,x)))⟩-i⟨η_+^2 overline(w_+w_(+,x))⟩. $
Its first part cancels the mixed term. In this cancellation all terms disappear in which three wavenumbers have one sign and the fourth has the other. In the last part $overline(w_+w_(+,x))$ is half the derivative of $overline(w_+)^2$. Integrate it by parts to find
$ cal(H)'_4=2 "Re" ⟨(η_+overline(w_+))hat(k)(η_+overline(w_+))+i overline(w_+)^2 η_+η_(+,x)⟩. $ <in-space>

*The minimum.* Write this as a sum over $overline(w_k w_(k_1))η_(k_2)η_(k_3)$. In the first term $hat(k)$ gives $abs(k_2-k)$ or $abs(k_3-k)$, depending on which $η$ stands beside which $w$, and each has the weight one half. In the second the derivative gives $-k_3$ or $-k_2$. The coefficient is
$ -1/2 (k_2+k_3-abs(k-k_2)-abs(k-k_3)). $
It does not change when the names within a pair are exchanged, because $k_1-k_2=k_3-k$ and $k_1-k_3=k_2-k$. Let therefore $k⩽k_1$ and $k_2⩽k_3$. Then $k⩽k_3$, since $2k⩽k+k_1=k_2+k_3⩽2k_3$. If $k⩽k_2$, the bracket is $2k$, and $k$ is the smallest of the four because $k_1=k_2+k_3-k⩾k_3$. If $k>k_2$, the bracket is $2k_2$, and $k_2$ is the smallest. Both cases give twice the minimum.]

== What remains when all waves run one way? <one-way>

Give each wavenumber $k≠0$ its frequency $ω_k=sqrt(g abs(k))$ and one complex amplitude $b_k$,
$ η'_k=sqrt(ω_k/(2g)) (b_k+overline(b_(-k))), quad Ψ'_k=-i sqrt(g/(2ω_k)) (b_k-overline(b_(-k))). $ <amplitude>
The wave $b_k$ runs to the right for $k>0$ and to the left for $k<0$.

#lemma[In these amplitudes the energy is $cal(H)=sum ω_k abs(b_k)^2+cal(H)'_4$, and the motion is $i dot(b)_k=∂cal(H)\/∂overline(b_k)$. The quartic part is
$ cal(H)'_4="Re" sum min(k,k_1,k_2,k_3) sqrt(ω_k ω_(k_1) ω_(k_2) ω_(k_3))/(2g^2) ω_k ω_(k_1) thin (overline(b_k)-b_(-k)) \
  times (overline(b_(k_1))-b_(-k_1))(b_(k_2)+overline(b_(-k_2)))(b_(k_3)+overline(b_(-k_3))), $ <both-ways>
with the sum of @left.] <canonical-amplitudes>
#proof[The definition gives $b_k=sqrt(g\/(2ω_k))η'_k+i sqrt(ω_k\/(2g))Ψ'_k$. Insert @amplitude into $cal(H)_2$. The coefficient at $k$ contributes $g abs(η'_k)^2\/2+abs(k)abs(Ψ'_k)^2\/2$. With $abs(k)=ω_k^2\/g$ this is
$ ω_k/4 abs(b_k+overline(b_(-k)))^2+ω_k/4 abs(b_k-overline(b_(-k)))^2=ω_k/2 (abs(b_k)^2+abs(b_(-k))^2), $
and the sum over both signs is $sum ω_k abs(b_k)^2$. The amplitude $overline(b_k)$ occurs in $η'_(-k)$ with the factor $sqrt(ω_k\/(2g))$ and in $Ψ'_(-k)$ with the factor $i sqrt(g\/(2ω_k))$. The derivatives of $cal(H)$ with respect to these two coefficients are the coefficients at $k$ of $δ cal(H)\/δ η'$ and of $δ cal(H)\/δ Ψ'$. By @canonical
$ (∂cal(H))/(∂overline(b_k))=-sqrt(ω_k/(2g)) dot(Ψ)'_k+i sqrt(g/(2ω_k)) dot(η)'_k=i dot(b)_k. $
Finally $w'_k=abs(k)Ψ'_k=-i ω_k sqrt(ω_k\/(2g))(b_k-overline(b_(-k)))$. The product of two such conjugates carries the factor $i^2=-1$, and this changes the sign of @left.]

Now let every wave run to the right. The terms of @both-ways without a wave to the left are
$ cal(H)_"4,one-way"=1/2 sum Λ(k,k_1;k_2,k_3) overline(b_k b_(k_1))b_(k_2)b_(k_3), \
  Λ=1/2 (k k_1 k_2 k_3)^(1\/4) (sqrt(k k_1)+sqrt(k_2 k_3)) min(k,k_1,k_2,k_3). $ <natural>
Indeed the real part is the average of a term and its conjugate, and exchanging the two pairs in the conjugate gives the second product of frequencies. We call $Λ$ the strength of the interaction. In the cubic equation of @model it is the constant $λ$.

*Waves both ways.* Waves that run in both directions can resonate. The wavenumbers 9 and $-1$ have the same sum as 4 and 4, and the frequencies agree too, $sqrt(9)+sqrt(1)=2sqrt(4)$. Yet these waves exchange nothing. In @both-ways the amplitudes $b$ with a positive wavenumber and the conjugates $overline(b)$ with a negative one stand in the last two brackets only, and $overline(b_9 b_(-1))b_4^2$ needs three of them. In fact all resonances of this kind have zero strength, as #cite(<Dyachenko1994>,supplement:[p. 147, Eq. (15)]) found.

May we leave out the waves that run to the left? The terms with two or more of them vanish together with these waves. A term with a single one could create it from the others. It has the form $overline(b_k b_(k_1))b_(k_2)overline(b_(-m))$ with $k+k_1=k_2+m$ and $m>0$, or it is the conjugate of such a term.

#lemma[Every surviving term of @both-ways with exactly one left-going amplitude is nonresonant. A further change of variables removes it, and this change alters the waves only from the third order on.] <opposite>
#proof[In the linear motion the term turns with the frequency $Δ=ω_k+ω_(k_1)+ω_m-ω_(k_2)$. Since $k_2<k+k_1$, we have $ω_(k_2)<sqrt(g(k+k_1))⩽ω_k+ω_(k_1)$, and $Δ>ω_m>0$. Let $M$ be the term and put $cal(R)=2"Re"(M\/(i Δ))$. This functional is real, as a motion of real fields demands. The rate of change of $M$ in the linear motion is $i Δ M={M,cal(H)_2}$, and that of $overline(M)$ is $-i Δ overline(M)$. Hence ${cal(H)_2,cal(R)}=-M-overline(M)$. The motion of $cal(R)$ from $s=0$ to $s=1$ changes the energy by ${cal(H)_2,cal(R)}$ in the fourth order and by higher terms. This cancels the term and its conjugate. The derivatives of $cal(R)$ are cubic, and so the amplitudes change in the third order.]

Up to this order the waves to the left stay absent if they are absent at the start, and the others obey
$ i dot(b)_k=ω_k b_k+sum_(k+k_1=k_2+k_3) Λ(k,k_1;k_2,k_3) overline(b_(k_1))b_(k_2)b_(k_3), quad k,k_1,k_2,k_3>0. $ <one-way-equation>
This is Zakharov's equation for waves in one direction. The three wavenumbers on the right determine the fourth one, and *only positive wavenumbers belong to the equation*.

*One wave.* With $b_k$ alone the frequency becomes $ω_k+Λ(k,k;k,k)abs(b_k)^2=ω_k+k^3 abs(b_k)^2$. By @amplitude the wave has the amplitude $a$ in metres with $a^2=2ω_k abs(b_k)^2\/g$. The frequency is $ω_k (1+k^2 a^2\/2)$, the third-order shift of #cite(<Stokes1847>,supplement:[Article 12, after Eq. (26)]) reviewed in #cite(<Craik2005>,supplement:[p. 32, Eq. (4a)]).

*Two waves.* Let a second wave have $k_1<k$ and the amplitude $a_1$. Two terms of the sum contain it, and the frequency of the first wave changes by $2Λ(k,k_1;k,k_1)abs(b_(k_1))^2=2k k_1^2 abs(b_(k_1))^2=k ω_(k_1) k_1 a_1^2$. The speed $ω_(k_1)k_1 a_1^2$ is the drift of the water at the surface under the long wave. The short wave rides on it.

== How free is the choice of the interaction? <freedom>

#lemma[Let four positive wavenumbers satisfy $k+k_1=k_2+k_3$ and put $ρ=(k_2-k)(k_3-k)$. Then $k_2 k_3=k k_1+ρ$ and
$ Δ=ω_k+ω_(k_1)-ω_(k_2)-ω_(k_3)=-(2g ρ)/((sqrt(k k_1)+sqrt(k_2 k_3))(ω_k+ω_(k_1)+ω_(k_2)+ω_(k_3))). $ <detuning>
In particular four waves that run one way resonate only if the two pairs are equal.] <resonance>
#proof[Insert $k_1=k_2+k_3-k$ to find $k_2 k_3-k k_1=k_2 k_3-k k_2-k k_3+k^2=ρ$. Since the sums of the squared frequencies are equal,
$ (ω_k+ω_(k_1))^2-(ω_(k_2)+ω_(k_3))^2=2ω_k ω_(k_1)-2ω_(k_2)ω_(k_3)=2g(sqrt(k k_1)-sqrt(k_2 k_3)). $
Multiply and divide the last bracket by $sqrt(k k_1)+sqrt(k_2 k_3)$. Division by the sum of the four frequencies gives $Δ$. It vanishes only for $k_2=k$ or $k_3=k$.]

#proposition[Fix a finite band $0<k_"min"⩽k⩽k_"max"$ and take a real kernel $Λ'$ unchanged by exchanges within either pair and by exchange of the pairs. Suppose $Λ'=Λ$ at $ρ=0$ and $(Λ-Λ')\/ρ$ is bounded elsewhere on the band. A canonical change starting at cubic order in the amplitudes replaces $Λ$ in @one-way-equation by $Λ'$ through cubic order in the force.] <choice>
#proof[Take
$ cal(R)=1/2 sum (Λ-Λ')/(i Δ) overline(b_k b_(k_1))b_(k_2)b_(k_3). $
The sum leaves out the terms with $ρ=0$, which are equal in both equations. By @detuning the factor $ρ\/Δ$ remains bounded on this band even as $ρ$ tends to zero. Multiplying by $(Λ-Λ')\/ρ$ bounds the coefficients of the generator. The functional $cal(R)$ is real, since conjugation exchanges the two pairs and changes the sign of both $i$ and $Δ$. In the linear motion each product turns by the factor $e^(i Δ t)$, so that ${cal(H)_2,cal(R)}$ is minus the sum without the denominator $i Δ$. The motion of $cal(R)$ from $s=0$ to $s=1$ therefore replaces $Λ$ by $Λ-(Λ-Λ')=Λ'$ in the fourth order. The derivatives of $cal(R)$ are cubic. Bracketing two quartic terms gives degree six in the energy. The calculation gives no exact conjugacy of the truncated evolutions beyond that order.]

Three choices are in use. Name the wavenumbers so that $k$ is the smallest. Then $k_1$ is the largest, and
$ Λ &=1/2 k ((k k_1)^(3\/4) (k k_1+ρ)^(1\/4)+(k k_1)^(1\/4) (k k_1+ρ)^(3\/4)), \
  Λ_s &=sqrt(k k_1 k_2 k_3) min(k,k_1,k_2,k_3)=k sqrt(k k_1 (k k_1+ρ)), \
  Λ_c &=1/4 (k k_1 (k+k_1)+k_2 k_3 (k_2+k_3)-k k_2 abs(k-k_2)-k k_3 abs(k-k_3) \
  &quad quad -k_1 k_2 abs(k_1-k_2)-k_1 k_3 abs(k_1-k_3))=k^2 k_1+1/4 (3k-k_1)ρ. $ <kernels>
For the last equality add the four products with a modulus, before they are subtracted,
$ (k_1-k)((k_1+k)(k_2+k_3)-k_2^2-k_3^2)=2(k_1-k)k_2 k_3. $
Hence $4Λ_c=k k_1 (k+k_1)+(3k-k_1)k_2 k_3$, and $k_2 k_3=k k_1+ρ$ gives the result. All three equal $k^2 k_1$ for $ρ=0$, and they are smooth functions of $ρ$ near zero. So @choice applies to each of them.

@fig-interaction compares them when two equal waves feed two others.

#drawing("interaction",caption:[Two waves $κ$ meet the waves $κ(1-q)$ and $κ(1+q)$. Left, the three strengths of the interaction. They agree to the second order in $q$ and part for wide bands. Right, the frequency left over, in units of the frequency of the wave $κ$. It vanishes only for $q=0$. All three descriptions agree through quartic energy after the change of variables.]) <fig-interaction>

The number $ρ$ is of the second order in the width of the band. For small $ρ$ the relative values are $1+r\/2-3r^2\/32$, $1+r\/2-r^2\/8$ and $1+r\/2-(k_1-k)r\/(4k)$, with $r=ρ\/(k k_1)$. The second choice differs from the first one only in the fourth order of this width, and the third one in the third order.

== Which equation holds in space? <in-x>

Collect the waves in the field $b(x,t)=sum_(k>0)b_k (t)e^(i k x)$, and let $ω(hat(k))$ multiply each of them by its frequency. The operator $P^+$ keeps the components with $k>0$ and removes all others.

#theorem[*The compact equation.* With the strength $Λ_c$ the energy and the motion are
$ cal(H)=sum_(k>0) ω_k abs(b_k)^2+1/2 ⟨abs(b_x)^2 (i/2 (b overline(b)_x-overline(b)b_x)-hat(k)abs(b)^2)⟩, $ <compact-energy>
$ i b_t=ω(hat(k))b+i/4 P^+ (overline(b)(b_x^2)_x-(overline(b)_x (b^2)_x)_x)
   -1/2 P^+ (b hat(k)abs(b_x)^2-(b_x hat(k)abs(b)^2)_x). $ <compact>

*The super compact equation.* With the strength $Λ_s$ and the field $χ$ of the amplitudes $χ_k=sqrt(k)b_k$ they are
$ cal(H)=sum_(k>0) ω_k/k abs(χ_k)^2+1/2 ⟨abs(χ)^2 (i/2 (χ overline(χ)_x-overline(χ)χ_x)-hat(k)abs(χ)^2)⟩, $ <super-energy>
$ χ_t+i ω(hat(k))χ=∂_x P^+ (i abs(χ)^2 χ_x+χ hat(k)abs(χ)^2). $ <super>] <equations-in-space>
#proof[A factor $k_2$ beside $b_(k_2)$ is the operator $-i∂_x$ acting on $b$, and a factor $k$ beside $overline(b_k)$ is $i∂_x$ acting on $overline(b)$. The factor $abs(k-k_2)=abs(k_1-k_3)$ is $hat(k)$ acting on the product of $overline(b_(k_1))$ and $b_(k_3)$. The condition $k+k_1=k_2+k_3$ means the mean over $x$.

*First energy.* In @kernels write $k+k_1$ as $k_2+k_3$ in the first term and $k_2+k_3$ as $k+k_1$ in the second. These two terms give
$ 1/4 ⟨(i overline(b)_x)^2 (-i)(b^2)_x⟩+1/4 ⟨(-i b_x)^2 i(overline(b)^2)_x⟩=i/2 ⟨abs(b_x)^2 (b overline(b)_x-overline(b)b_x)⟩. $
Each of the four terms with a modulus gives $-⟨abs(b_x)^2 hat(k)abs(b)^2⟩\/4$. Half of the sum is the quartic part of @compact-energy.

*First motion.* The sum in @one-way-equation leaves out the factor $overline(b_k)$. In it a factor $k$ is the operator $-i∂_x$ in front of the whole product. The six terms of $Λ_c$ give, in their order,
$ -i/4 (overline(b)_x (b^2)_x)_x, quad i/4 overline(b)(b_x^2)_x, quad 1/4 (b_x hat(k)abs(b)^2)_x " twice", quad -1/4 b hat(k)abs(b_x)^2 " twice". $
These are the products in @compact. The sum in @one-way-equation is defined for $k>0$ only, and so are the coefficients that we keep. This is the operator $P^+$.

*Second energy.* The factor $sqrt(k k_1 k_2 k_3)$ turns the four amplitudes $b$ into $χ$. The proof of @left-over writes the minimum as
$ min(k,k_1,k_2,k_3)=1/2 (k_2+k_3)-1/2 (abs(k-k_2)+abs(k-k_3)). $ <minimum>
The first part gives $⟨overline(χ)^2 χ(-i χ_x)⟩$, whose real part is the mean of $abs(χ)^2 (i\/2)(χ overline(χ)_x-overline(χ)χ_x)$. The energy is real, so the real part suffices. The second part gives $-⟨abs(χ)^2 hat(k)abs(χ)^2⟩$. Half of the sum is the quartic part of @super-energy.

*Second motion.* Leaving out the factor $overline(χ_k)$, the same formula gives the coefficient at $k>0$ of $-i abs(χ)^2 χ_x-χ hat(k)abs(χ)^2$. Multiply @one-way-equation by $sqrt(k)$. The two square roots make a factor $k$, which is $-i∂_x$. Divide by $i$.]

Dyachenko, Kachulin and Zakharov found the second form, see #cite(<Dyachenko2017>,supplement:[pp. 668–669, Eqs. (4.3)–(4.14)]). It has one derivative less in the interaction, and its products need fewer transforms.

== Why must the products be projected? <projection>

The energy is a function of the amplitudes $b_k$ with $k>0$, and only these can vary. Its derivatives exist for $k>0$ only. The products in @compact also contain other components. The formula for $Λ_c$ was derived for positive wavenumbers, and at $k⩽0$ it has no meaning for the water.

Two waves show how large the difference is. Let the period be $2π$. For $b=e^(i x)+e^(3i x)$ the products in @compact contain $-3e^(-i x)$, and for $b=e^(i x)+e^(2i x)$ they contain the constant $-1\/2$. Without $P^+$ the first sea creates a wave with $k=-1$ at once. It takes its action from the waves of the sea, it is no wave of the water, and it acts back on the others.

#proposition[The projected equations keep the action $sum abs(b_k)^2$, the momentum $sum k abs(b_k)^2$ and the energy. In the super compact form the action is $sum abs(χ_k)^2\/k$ and the momentum $sum abs(χ_k)^2$.] <kept>
#proof[Along the motion $dot(cal(H))=2"Re" sum overline((∂cal(H)\/∂overline(b_k)))dot(b)_k$. The equation $i dot(b)_k=∂cal(H)\/∂overline(b_k)$ makes each term purely imaginary, and $dot(cal(H))=0$.

For real numbers $v_k$ the equation gives
$ (dif)/(dif t) sum v_k abs(b_k)^2=2"Im" sum v_k Λ overline(b_k b_(k_1))b_(k_2)b_(k_3). $
The sum does not change if $k$ and $k_1$ exchange their names. If the two pairs exchange their names, each product becomes its conjugate and its imaginary part changes the sign. The average of these four forms is
$ 1/2 "Im" sum (v_k+v_(k_1)-v_(k_2)-v_(k_3))Λ overline(b_k b_(k_1))b_(k_2)b_(k_3). $
The bracket vanishes for $v_k=1$ and, since $k+k_1=k_2+k_3$, for $v_k=k$.]

*How many points?* Let the waves be $k_j=2π j\/ℓ$ with $1⩽j⩽J$. A product of two of them and a conjugate has indices from $2-J$ to $2J-1$, and an index in this range differs from a retained one by at most $2J-2$. On a grid of $M$ points two indices are confused only if they differ by a multiple of $M$. So $M=2J-1$ points give all retained coefficients without error, if every product on the grid has all its three factors, adapting the zero-padded dealiasing analysis of #cite(<Canuto2006>,supplement:[pp. 134–135, Section 3.4.2]). In @compact therefore write $(b_x^2)_x=2b_x b_(x x)$ and $(b^2)_x=2b b_x$ first. A square alone reaches the index $2J$ and would fold back before it meets its conjugate factor. The same number suffices for $abs(b)^2$, whose indices run from $1-J$ to $J-1$, and for the mean in the energy. A field with waves of both signs needs $M>4J$, see @padding.

== How does the surface come back? <surface-back>

The amplitudes $b_k$ give the fields $η'$ and $Ψ'$ by @amplitude, and @characteristics gives the surface. The relation $x=y-tilde(η)'(y)$ need not be solved point by point, because the Fourier coefficients of the surface are mean values along the characteristics.

#proposition[Write $F=tilde(η)'$ and $G=tilde(Ψ)'$, and let $F_y<1$ everywhere. For $k>0$ the surface of @characteristics has the coefficients
$ η_k=1/k ⟨e^(-i k(y-F(y)))⟩, quad Ψ_k=1/k ⟨G_y e^(-i k(y-F(y)))⟩. $ <along>] <whole-sum>
#proof[An integration by parts over one period gives $tilde(Ψ)_k=⟨tilde(Ψ)_x e^(-i k x)⟩\/(i k)$. The map $x=y-F(y)$ increases and takes one period onto another, and $tilde(Ψ)_x dif x=G_y dif y$ along it. Hence $tilde(Ψ)_k=⟨G_y e^(-i k(y-F))⟩\/(i k)$. For the elevation the same two steps give $tilde(η)_k=⟨F_y e^(-i k(y-F))⟩\/(i k)$. Here $F_y e^(i k F)=(e^(i k F))_y\/(i k)$, and a second integration by parts leaves $tilde(η)_k=⟨e^(-i k(y-F))⟩\/(i k)$. By the definition of the tilde the coefficient of a field is $i$ times that of its tilde for $k>0$.]

*One wave.* For $η'=a_0 cos θ$ with $θ=k y-Ω t$ we have $F=a_0 sin θ$. Write $ε=k a_0$. The integral of Bessel turns @along into
$ η=a_0 sum_(m⩾1) (2J_m (m ε))/(m ε) cos m θ=a_0 ((1-ε^2/8)cos θ+ε/2 cos 2θ+(3ε^2)/8 cos 3θ+…), $ <stokes-surface>
now with $θ=k x-Ω t$. The displayed harmonics through third order agree with #cite(<Stokes1847>,supplement:[Article 12, Eq. (27)]), reviewed in #cite(<Craik2005>,supplement:[p. 32, Eq. (4b)]). Reverse the downward vertical of Stokes and shift the phase by $π$ to obtain the positive second harmonic here. The first harmonic of @stokes-surface has amplitude $a$ given by
$ a\/a_0=2J_1 (ε)\/ε=1-ε^2\/8+ε^4\/192+O(ε^6). $
The relation between $x$ and $y$ is here the equation of Kepler for the motion of a planet with the eccentricity $ε$, and the sum is its classical solution.

*Many waves.* Expand the exponential in powers of $F$ to find the series of Lagrange, $tilde(η)=F+(F^2)_x\/2+(F^3)_(x x)\/6+…$ The derivation of our equation needs its first three terms. May we stop there? We may, up to the order of the derivation, but the whole sum costs no more and is closer to the water. To see this, let the equation move the amplitudes of a random sea and compute from @along how fast its surface moves. The full equations @canonical give the rates $η_t$ and $Ψ_t$ of the same surface without an expansion, when the water is mapped conformally onto a strip, see #cite(<Dyachenko1996a>,supplement:[pp. 76–77, Eqs. (4.5)–(4.10)]). @surface-table lists the difference.

The sea in @surface-table uses the shape of Pierson and Moskowitz as written in #cite(<Hasselmann1973>,supplement:[p. 32, Eq. (2.4.2)]), with no JONSWAP peak enhancement. In deep water $f\/f_p=sqrt(k\/κ)$, so $f^(-5) dif f\/(dif k)$ varies as $k^(-3)$ and the cutoff becomes $exp(-5κ^2\/(4k^2))$. The equilibrium laws of #cite(<Phillips1958>,supplement:[p. 430, Eqs. (5)–(6)]) give the same tail. Integrating the two-dimensional $k^(-4)$ density over direction contributes a radial factor $k$.

#figure(kind:table,placement:auto,numbers-table("surface",compact:true),caption:[The relative error of the rates $η_t$ and $Ψ_t$, whichever is larger, for a random sea with waves from 17 to 125 metres and the spectrum $k^(-3)exp(-5κ^2\/(4k^2))$, where $κ=2π\/50$ per metre. The first column is the root mean square of the slope. The next four belong to deep water, with one, two and three terms of the series and with the whole sum. The last two belong to water of the depths $2\/κ$ and $1\/κ$.]) <surface-table>

With the whole sum the error grows about like the square of the slope. Two omitted changes can contribute at this order because they move the surface at cubic order. Both vanish for a single wave. For a band of width $h$ about a fixed positive carrier, the term with one left-going amplitude in @both-ways combines with its conjugate after exchanging the pairs. Its coefficient contains $ω_k ω_(k_1)-ω_(k_2)ω_m$. The constant and linear parts cancel since $k+k_1=k_2+m$, and @opposite bounds the detuning away from zero. The resulting correction is of order $h^2$ in width.

For @choice the division by $Δ$ costs a factor of order $1\/abs(ρ)$ by @detuning. The natural and super compact strengths in @kernels both start with $k^2 k_1+k ρ\/2+O(ρ^2)$. Since $ρ=O(h^2)$ the super compact change is again of order $h^2$. The compact strength has an extra $-(k_1-k)ρ\/4$ at first order in $ρ$, so its change can be of order $h$. For example at $g=1$ and $(1-h,1+h;1,1)$ the two quotients $(Λ-Λ_c)\/Δ$ and $(Λ-Λ_s)\/Δ$ start with $-2h$ and $-h^2\/8$, respectively.

*The way back.* The inversion needs both the elevation and the surface potential. With $y=x+tilde(η)(x)$ the steps of the proof lead from the water to the new fields,
$ η'_k=-1/k ⟨e^(-i k(x+tilde(η)(x)))⟩, quad Ψ'_k=1/k ⟨tilde(Ψ)_x e^(-i k(x+tilde(η)(x)))⟩, $ <back-along>
for $k>0$. The first line of the proof of @canonical-amplitudes gives $b_k$ from them. The calls `surface_elevation`, `surface_potential` and `coefficients(p, η, ψ)` evaluate these formulas on a fine grid.

== What do the papers print? <printed>

The strength in #cite(<Dyachenko2011>,supplement:[p. 703, Eq. (9)]) agrees with $Λ_c$ after division by $2π$ for their normalisation. Their energy and their equation, p. 704, Eqs. (15) and (16), carry half of the quartic and cubic terms of @compact-energy and @compact, and no projection. A single wave with $b_k=B_0$ then has the frequency $ω_k+k^3 abs(B_0)^2\/2$, their Eq. (18), instead of $ω_k+k^3 abs(B_0)^2$. The paper still arrives at the shift of Stokes, because it takes $abs(B_0)^2$ twice as large as its own definition of the amplitudes gives.

The correction in #cite(<Dyachenko2013a>,supplement:[p. 3206, footnote 2 and Eq. (3)]) restores the factor. Their Eqs. (4)–(7) on p. 3207 give the projected form used in @equations-in-space. The inverse Fourier integral below Eq. (5) runs over $k$, so its differential should read $dif k$ in place of $dif x$. The earlier coefficients without projection also appear in #cite(<Fedele2012>,supplement:[p. 647, Eq. (1.1)]). See @project-packet for the corresponding envelope equation.
