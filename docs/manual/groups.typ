// Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
#import "/WaterWaveDocs/manual.typ": *
= When the waves are nearly equal <nearly-equal>

Swell from a distant storm arrives in groups. Its waves have nearly one length, and the strength of the interaction is needed only near one wavenumber. A few numbers describe it there. They give the equation of Dysthe, in a form that conserves energy. The expansion holds at fixed depth, with a narrower band and gentler waves needed as the depth decreases.

This equation goes one step beyond the cubic equation of Schrödinger. The experiment in @fig-front tracks a group of waves of 50 m on deep water for a hundred periods. Schrödinger's equation keeps the group symmetric and makes it too high. In the water the peak of the envelope runs ahead, and the front of the group grows steep. The Dysthe peak advances by the same distance to the nearest 2.5 m.

#drawing("front",placement:none,caption:[A group of waves of 50 m after a hundred periods on deep water. The curves give the amplitude of the free waves against the distance from the point that travels at the group speed. The dashed grey curve is the group at the start, with the steepness 0.1. The peak of the envelope lies 85 m ahead in both the water calculation and Dysthe's equation. Schrödinger's equation leaves it at the centre.]) <fig-front>

Both equations and the free waves recovered from the water use modes 1 to 79. We subtract 2500 m because the group travels half a wavelength, or 25 m, per carrier period.

#example("swell")

#notation(key:"groups")

== What is left of the strength? <few-numbers>

Let $κ$ be the wavenumber of the carrier. As in @jump, $c$ is the group speed and $ω_d$ the change of the frequency with the depth, and $S(κ)$ is the strength of a wave with itself in @stokes-strength. For a difference $m≠0$ of two wavenumbers put
$ P(m;κ)=-1/2 (g κ^2+2c κ ω_d+D ω_d^2)/(g D-c^2), quad D=tanh(abs(m)d)/abs(m), $ <answer-of-flow>
and $P(0;κ)=0$. The length $D$ is the depth that a flow of the wavenumber $m$ fills. It approaches $d$ under a long group and $1\/abs(m)$ under a short one. For two components and a deep carrier the ratio of the depth average of the current to its surface value is $θ=D\/d$. In the notation of #cite(<Longuet-Higgins1962a>,supplement:[p. 491, Eq. (3.29)]), eliminating the level from the two balances just above (3.29) gives $θ g h-c_g^2=g D-c^2$ as the common denominator. The first fraction for the current prints $g h-θ c_g^2$ in its place. The final expression for the current and the level are correct.

On deep water $S=κ^3$, and to the first order in $m$
$ P(m;κ)=-1/2 κ^2 abs(m). $ <deep-flow>

#theorem[Let $k+k_1=k_2+k_3$, let the four wavenumbers lie within $δ κ$ of $κ$, and let $K$ be their mean. At each fixed depth, finite or infinite,
$ Λ(k,k_1;k_2,k_3)=S(K)+P(k-k_2;K)+P(k-k_3;K)+O(δ^2). $ <narrow-strength>] <narrow-theorem>
#proof[Write $k=K+λ$, $k_1=K-λ$, $k_2=K+μ$ and $k_3=K-μ$ with $λ,μ=O(δ)$.

*Deep water.* In @natural the product of the four wavenumbers is $K^4+O(δ^2)$, because $k k_1=K^2-λ^2$ and $k_2 k_3=K^2-μ^2$. The smallest one is
$ K-max(abs(λ),abs(μ))=K-1/2 (abs(λ-μ)+abs(λ+μ))=K-1/2 (abs(k-k_2)+abs(k-k_3)). $
Thus $Λ=K^3-K^2 (abs(k-k_2)+abs(k-k_3))\/2+O(δ^2)$.

*Finite depth.* The factor in front of the sum @depth-strength is $ω(K)^2\/8+O(δ^2)$, since $ω_k ω_(k_1)$ and $ω_(k_2)ω_(k_3)$ do not change when $λ$ or $μ$ changes its sign. One split joins $k$ with $k_1$ and $k_2$ with $k_3$. Its wavenumber $2K$ is far from zero, so its terms are smooth functions of $λ$ and $μ$. They do not change with the sign of $λ$ or $μ$ either, because this only exchanges the two waves of a pair. Up to $O(δ^2)$ they are those of four equal waves.

*The two other splits.* Let $A$ join $(-k,-ω_k)$ with $(k_2,ω_(k_2))$, and let $B$ join $(-k_1,-ω_(k_1))$ with $(k_3,ω_(k_3))$. Put $m=k-k_2=k_3-k_1$. The means of the two pairs are $K+β$ and $K-β$ with $β=(λ+μ)\/2$. In @work the number $C_A$ does not change when $k$ and $k_2$ are exchanged, hence $C_A=-2(K+β)^2\/g+O(m^2)$ and $C_A+C_B=-4K^2\/g+O(δ^2)$, as for equal waves. The term $G_q ν_A ν_B\/g^2$ is of the order $m^4$.

There remains $W_(A B)+W_(B A)$. In @push the numbers $X$ and $ν$ of each pair are $m$ times a smooth function, $Y$ is smooth, and $G_q=m^2 D$ with $D=d+O(m^2)$. The factor $m^2$ drops out of @work, and the denominator tends to $2(g d-c^2)$. This is positive, because $ω$ is strictly concave by @no-three and has the slope $sqrt(g d)$ at $k=0$, so that $c<sqrt(g d)$. Thus the branch for $m≠0$ extends smoothly in $β$ and $m$ through $m=0$. This extension differs in general from the separately prescribed value for equal waves. It does not change when $A$ and $B$ exchange their names, which changes the signs of $β$ and $m$. It does not change when all four waves are conjugated, which changes the signs of $X$ and $ν$ and only the sign of $m$. Hence it is even in $β$ and in $m$. It differs by $O(δ^2)$ from its limit at $β=m=0$, which the proof of @jump gives. Two such terms with the factor $ω^2\/8$ are $P(0^+;K)=P(m;K)+O(m^2)$.

*The sum.* If $m=0$, the theorem of the last chapter leaves out $W$, and $P(0;K)=0$. Apply this rule separately to the two differences. The remaining smooth terms sum to $S(K)+O(δ^2)$ by @one-at-depth. Thus one vanishing difference removes one flow term. Both vanish only when all four waves coincide.]

Why keep $D$ when $d$ would do? For $abs(m)d ≫ 1$ the length $D$ approaches $1\/abs(m)$. In the deep-water equation we keep only @deep-flow, the first-order term. At finite depth the model requires $g D>c^2$ throughout the band. Since $tanh(z)\/z$ decreases for $z>0$, it suffices to check the largest difference of retained wavenumbers. Narrow the band if this test fails. The fraction $-2P\/S$ measures the return flow as in @return-flow.

The test excludes a pole introduced by the approximation. For $m=k-k_2≠0$ and positive $k,k_2$, the exact denominator $ω_(abs(m))^2-(ω_k-ω_(k_2))^2$ is positive by @no-three. Replacing the frequency difference by $c m$ gives $m^2(g D-c^2)$. The expansion at fixed depth gives no uniform accuracy near this pole.

== Which equation follows? <group-equation-section>

Collect the amplitudes in one envelope
$ B(x,t)=sum_k b_k e^(i(k-κ)x), quad J="Im"(overline(B)B_x). $ <envelope-of-amplitudes>
Let $cal(P)$ multiply the Fourier component of the wavenumber $m$ by $P(m;κ)$, and $cal(P)'$ by $∂P\/∂κ$. Let $S'=dif S\/dif κ$.

#theorem[Expand the right side of @narrow-strength through first order about $κ$, discarding the remainder. The resulting equation has the energy
$ cal(H)=⟨overline(B) ω(κ-i ∂_x)B⟩+1/2 ⟨S abs(B)^4+2abs(B)^2 cal(P)abs(B)^2+S' abs(B)^2 J+2J cal(P)' abs(B)^2⟩ $ <group-energy>
and the motion
$ i B_t&=ω(κ-i ∂_x)B+S abs(B)^2 B+2B cal(P)abs(B)^2 \
  &quad -i(S' abs(B)^2 B_x+B_x cal(P)'abs(B)^2+B cal(P)'(overline(B)B_x)), $ <group-motion>
where the products are projected on the waves of the band. The means of $abs(B)^2$ and of $κ abs(B)^2+J$ are conserved with $cal(H)$.] <group-theorem>
#proof[Write $k=κ+q$ and so on for the four waves. By the theorem above and Taylor's formula
$ Λ=S+P(k-k_2)+P(k-k_3)+1/4 (q+q_1+q_2+q_3)(S'+P'(k-k_2)+P'(k-k_3)) $
with an error $O(δ^2)$. The component of $abs(B)^2$ with the wavenumber $m$ is $sum overline(b_k)b_(k+m)$. That of $J$ is $sum (q_k+m\/2)overline(b_k)b_(k+m)$, where $q_k=k-κ$, because $J=(overline(B)B_x-B overline(B_x))\/(2i)$. Insert this expansion into $1/2 sum Λ overline(b_k b_(k_1))b_(k_2)b_(k_3)$.

The number $S$ gives $S⟨abs(B)^4⟩\/2$. In the term with $P(k-k_2)$ the sum over all waves with $k-k_2=m$ is the product of the components $-m$ and $m$ of $abs(B)^2$, and this is $⟨abs(B)^2 cal(P)abs(B)^2⟩\/2$. The term with $P(k-k_3)$ equals it. In the terms with a derivative group the offsets as $(q+q_2)+(q_1+q_3)$. The sum of $(q+q_2)overline(b_k)b_(k_2)$ over $k-k_2=m$ is twice the component $-m$ of $J$. So $S'$ gives
$ 1/2 S' 1/4 ⟨4J abs(B)^2⟩=1/2 S' ⟨abs(B)^2 J⟩, $
and each of the two terms with $P'$ gives $⟨J cal(P)'abs(B)^2⟩\/2$. This is @group-energy.

For the motion $i B_t=δ cal(H)\/δ overline(B)$ we need two variations. A real field $f$ that is held fixed gives
$ (δ⟨abs(B)^2 f⟩)/(δ overline(B))=f B, quad (δ⟨J f⟩)/(δ overline(B))=-i f B_x-i/2 f_x B. $
The multipliers are real and even, so they may move from one factor to the other in a mean. From $S' ⟨abs(B)^2 J⟩\/2$ we find $S'\/2$ times $J B-i abs(B)^2 B_x-i(abs(B)^2)_x B\/2$. Since
$ J-i/2 (abs(B)^2)_x=(overline(B)B_x-B overline(B_x))/(2i)+(overline(B)B_x+B overline(B_x))/(2i)=-i overline(B)B_x, $
the sum is $-i S' abs(B)^2 B_x$. In the same way $⟨J cal(P)'abs(B)^2⟩$ gives
$ B cal(P)'J-i B_x cal(P)'abs(B)^2-i/2 B cal(P)'(abs(B)^2)_x=-i B_x cal(P)'abs(B)^2-i B cal(P)'(overline(B)B_x). $
Put $N=abs(B)^2$. Since $cal(P)$ is real and self-adjoint, varying $⟨N cal(P)N⟩$ in $overline(B)$ gives $2B cal(P)N$. The quadratic and local quartic energies give $ω(κ-i ∂_x)B$ and $S N B$. Restriction of the variations to the band projects the sum onto it. A constant phase and a translation leave the energy unchanged. The phase gives conservation of $⟨N⟩$. Translation of the envelope gives $⟨J⟩=sum_k (k-κ)abs(b_k)^2$. Adding $κ⟨N⟩$ recovers the momentum of @one-way-equation.]

*Deep water.* Here $cal(P)$ is $-κ^2 abs(∂_x)\/2$, the terms with $cal(P)'$ are of the second order, and we leave them out. The equation is
$ B_t+i ω(κ-i ∂_x)B+i κ^3 abs(B)^2 B+3κ^2 abs(B)^2 B_x-i κ^2 B abs(∂_x)abs(B)^2=0. $ <deep-dysthe>
The terms of this order are due to #cite(<Dysthe1979>), and #cite(<Gramstad2011>,supplement:[p. 417, Eqs. (4.11) and (4.12)]) gave them an energy at any depth. For waves along one line their equation agrees with @group-motion through the retained order when the mean level and current are the same and only the induced flow is present. Their equation (4.11) also allows free long waves, which they exclude in (4.12). For the expansion of the deep-water Zakharov equation about a carrier see #cite(<Stiassnie1984a>,supplement:[p. 432, Eqs. (3)–(9)]). The exact frequency $ω(κ-i ∂_x)$ in place of a polynomial comes from #cite(<Trulsen2000>,supplement:[p. 2433, Eqs. (12) and (13)]).

*One order less.* The option `order=3` of `Dysthe` expands the frequency to second order by default. For a group much longer than the depth, replace $P(m;κ)$ by $P_0=P(0^+;κ)$ at every nonzero difference and retain $P(0;κ)=0$. With $N=abs(B)^2$ the flow is then $cal(P)N=P_0(N-⟨N⟩)$. The nonlinear term on the right of @group-motion becomes
$ (S_0 N-2P_0 ⟨N⟩)B, quad S_0=S+2P_0. $
The mean term rotates every mode by the same phase. A uniform train therefore keeps the strength $S$, whereas an isolated group on the line has the strength $S_0$. The number $R$ of @any-depth is $S_0\/(κ^3 sqrt(σ))$.

== What does each term do? <what-terms-do>

*The front grows steep.* On deep water a wave of the amplitude $a$ has $abs(B)^2=ω a^2\/(2κ)$. The term $3κ^2 abs(B)^2 B_x$ carries each value of the envelope forward with the additional speed
$ 3κ^2 abs(B)^2=3(κ a)^2 c, quad c=ω/(2κ). $ <ahead>
The top of a group runs ahead of its ends by the fraction $3(κ a)^2$ of the way. The group of @fig-front has the steepness 0.1 and travels 2500 m in a hundred periods, which makes 75 m. The water calculation gives 85 m. The estimate holds the amplitude fixed, while the packet grows taller on the way.

*The water flows back.* The waves of a group carry water forward, and it returns beneath them. The argument of @under-group holds for each component of $abs(B)^2$ when the flow fills the depth $D$ in place of $d$. For $m≠0$ the level and the current at the surface are
$ ζ_m=ζ_1 (abs(B)^2)_m, quad ζ_1=-(c κ+D ω_d)/(g D-c^2), quad
  U_m=U_1 (abs(B)^2)_m, quad U_1=-(g κ+c ω_d)/(g D-c^2), $ <level-current>
and $κ U_1+ω_d ζ_1=2P(m;κ)$. The zero mode of each response vanishes in the periodic box. So $2B cal(P)abs(B)^2$ is the change of the frequency by this flow. To leading order on deep water the current is $-κ abs(∂_x)abs(B)^2$. @fig-beneath shows the level beneath a group in the full equations. It sinks by little more than one per cent of the amplitude of the waves. And yet, over a depth of a third of a wavelength, the level and the current take away more than half of the strength $S$.

#drawing("beneath",caption:[Beneath a group of waves of 50 m on a depth of 16 m, after forty periods in the full equations. Top, the surface. Left, its mean level sinks by nine millimetres. The dashed curve is @level-current. Right, the phase of the first harmonic of the surface against the free waves. The dashed curve is @turning.]) <fig-beneath>

== How fast do the neighbours grow? <neighbours-grow>

In a Hamiltonian equation give a uniform wave $κ$ two weak neighbours $κ+q$ and $κ-q$ with $0<q<κ$. The linear equations of the pair are those of @matrix with
$ B_q=Λ(κ+q,κ-q;κ,κ)abs(b)^2, quad
  D_q=(ω_(κ+q)+ω_(κ-q))/2-ω_κ+(T_+ +T_- -T_0)abs(b)^2, $ <pair-of-train>
where $T_±=Λ(κ±q,κ;κ±q,κ)$ and $T_0=Λ(κ,κ;κ,κ)$. Indeed the sum of @one-way-equation holds the uniform wave and one neighbour twice, so that the neighbour has the frequency $ω_(κ±q)+2T_± abs(b)^2$. The two neighbours feed each other through $B_q$. We measure their frequencies against that of the uniform wave, $ω_κ+T_0 abs(b)^2$, and take the mean. For the Hamiltonian form of Dysthe's equation with exact dispersion, @narrow-theorem gives at the retained order $T_+ +T_- -T_0=S+2P(q)$ and the same number for $B_q\/abs(b)^2$. Let $E=ω_κ-(ω_(κ+q)+ω_(κ-q))\/2$, which is positive because the frequency is concave. Then $D_q=B_q-E$, and by @criterion the pair has a growing direction with rate
$ g_s=sqrt(E(2B_q-E)), quad B_q=(S+2P(q;κ))abs(b)^2, $ <growth-in-water>
if $E<2B_q$. The other eigendirection decays. Otherwise no direction grows exponentially. At $E=2B_q>0$ we have $D_q=-B_q$. The matrix $C$ of @matrix satisfies $C^2=0$ and $C≠0$, so after removing the common phase the evolution $I-i t C$ allows linear growth. The flow enters through $P$. On deep water $B_q$ is $ω κ^2 a^2 (1-q\/κ)\/2$. The factor $1-q\/κ$ is the improvement of #cite(<Dysthe1979>), and it cuts the rates of the cubic equation at large separations.

#drawing("sidebands",caption:[The growth rate of two neighbours $κ±q$ of a uniform wave, over its frequency. The marks were measured in the full equations of water with two runs of thirty periods each. For steepness 0.1 and $0<q\/κ⩽0.4$ the plot places rates below $2 times 10^(-5)$ at zero. Ten of the sixteen measured rates fall below this threshold, all of magnitude below $5 times 10^(-8)$. Left, deep water. Right, $κ d=2$. The equations of Zakharov and of Dysthe are close to the marks. Schrödinger's equation is right for near neighbours only.]) <fig-sidebands>

@fig-sidebands compares the rates with the water. We take the numbers of @pair-of-train from each equation and the marks from the evolution matrix of the pair, as in @measured. On deep water and at the steepness 0.1 the neighbours at $q=0.2κ$ grow at the rate #number("rateWater") of the frequency in the water, #number("rateZakharov") by Zakharov's equation, #number("rateDysthe") by Dysthe's and #number("rateSchroedinger") by Schrödinger's.

== What does a gauge measure? <gauge>

A gauge measures the elevation, and its record gives the amplitude $A$ of the first harmonic, $η_1="Re"(A e^(i κ x))$. By @amplitude the wave $b_k$ has the elevation $sqrt(2ω_k\/g)b_k$. The factor depends on $k$, and this changes the equation at our order.

#proposition[On deep water the amplitude $A$ of the first harmonic obeys, through fourth order,
$ A_t+i ω(κ-i ∂_x)A&+i/2 ω κ^2 abs(A)^2 A+3/2 ω κ abs(A)^2 A_x \
  &+1/4 ω κ A^2 overline(A_x)-i/2 ω κ A abs(∂_x)abs(A)^2=0. $ <elevation-dysthe>] <for-elevation>
#proof[With $b_k=sqrt(g\/(2ω_k))A_k$ the cubic term keeps its form, and the strength is multiplied by
$ g/2 sqrt(ω_k/(ω_(k_1)ω_(k_2)ω_(k_3)))=g/(2ω) (1+c/(2ω) (q-q_1-q_2-q_3))+O(δ^2)=g/(2ω) (1-c/ω q_1)+O(δ^2). $
The last step uses $q=q_2+q_3-q_1$. The product $q_1 overline(A_(k_1))$ belongs to $i overline(A_x)$. On deep water $c\/ω=1\/(2κ)$ and $g\/(2ω)=ω\/(2κ)$. The terms of @deep-dysthe get the factor $ω\/(2κ)$. The strength $κ^3$ also gives the new term $-(i\/4)ω κ A^2 overline(A_x)$ on the right of the equation for $i A_t$. The bound waves correct the first harmonic by cubic terms with one more amplitude than conjugate. They acquire the same constant phase as the amplitude and translate with it, so their evolution under carrier rotation and transport cancels in the change of variables. The next linear term has two slow derivatives and first affects a cubic correction at fifth order. Inserting the cubic correction into the cubic force also gives fifth order.]

What changes in @growth-in-water? The conjugate neighbour has $q_1=∓q$ in the two couplings. The factor $1-c q_1\/ω$ in the proof acts on the leading strength $κ^3$ and gives $B_±=B_q±ω κ q a^2\/4$. In the diagonal terms the conjugate wave is the carrier, so $D_q$ stays the same. For `form=:elevation` the call `sideband_growth` therefore returns $sqrt(max(0,B_+ B_- -D_q^2))$. The product differs from $B_q^2$ by $-(ω κ q a^2\/4)^2$, a correction of second order in the relative width of the band.

For @elevation-dysthe see #cite(<Trulsen2000>,supplement:[p. 2434, Eqs. (19) to (22)]). By @amplitude the free potential has positive Fourier coefficient $-i sqrt(g\/(2ω_k))b_k$. Its complex amplitude in a real-part representation is twice that coefficient. The sum in the proof changes its sign, and so does the term with $overline(A_x)$. This sign difference between the elevation and potential forms was established in #cite(<Hogan1985>,supplement:[pp. 364 and 371–372, Eqs. (A.1)–(A.10)]). See also #cite(<Shemer2008a>,supplement:[p. 932]). These forms still conserve the mean of $abs(A)^2$, but in general they lose the momentum, see #cite(<Gramstad2011>,supplement:[pp. 405–406, Eqs. (1.1)–(1.3) and the discussion following (1.3)]). They refer to the balance of the spectral moment for spatial evolution in #cite(<Trulsen1997>,supplement:[p. 372, Eqs. (A 9)–(A 10)]).

*Finite depth has a surprise.* The flow beneath the group also shifts the crests, and it does so little by little along the group.

#lemma[At finite depth let a group be much longer than the depth, let no free long wave run beside it, and let the band have the relative width $δ$ and the steepness the same order. In carrier units assume a single slow scale $N=abs(B)^2=δ^2 n_0 (δ x)$, with a smooth periodic profile whose centred part has a uniformly bounded primitive in the slow variable. Fix the phase to have zero mean. The free waves give the first harmonic the amplitude $A_"free"=sum_k sqrt(2ω_k\/g)b_k e^(i(k-κ)x)$. To first relative order in $δ$ the flow beneath the group multiplies this amplitude by $e^(i θ)$, with
$ θ_x=P_c (abs(B)^2-⟨abs(B)^2⟩), quad P_c=-ζ_1 U_1=-((c κ+d ω_d)(g κ+c ω_d))/(g d-c^2)^2. $ <turning>
The number $P_c$ is the derivative of $P(0^+;κ)$ with respect to $c$ when $κ$ and $ω_d$ are held fixed.] <turning-lemma>
#proof[Let $ζ$ and $φ$ be the long parts of $η$ and $Ψ$, with the current $U=φ_x$, and let $N=abs(B)^2$. In the local wave energy $[ω(κ,d+ζ)+κ U]N$ the first variation in depth and current gives the cubic coupling $⟨(κ U+ω_d ζ)N⟩$, as in @long-waves. The change of variables of @spring removes this energy. Its generating functional is, for the way from the free waves to the water in one unit of the parameter $s$,
$ cal(F)=⟨(ζ_1 φ+U_1 Z)N⟩, quad Z_x=ζ. $
To see this take the linear motion $N_t=-c N_x$, $ζ_t=-d U_x$, $φ_t=-g ζ$ and hence $Z_t=-d U$. Along it
$ dot(cal(F))=⟨((c ζ_1-d U_1)U+(c U_1-g ζ_1)ζ)N⟩=⟨(κ U+ω_d ζ)N⟩, $
since $c ζ_1=d U_1+κ$ and $c U_1=g ζ_1+ω_d$ by @long-waves. This is the property that the generating functional must have.

Now follow this flow before any band projection. Choose $φ$, $Z$ and the primitive $n$ of $N-⟨N⟩$ with zero mean. Then
$ i B_s=(ζ_1 φ+U_1 Z)B, quad ζ_s=ζ_1 (N-⟨N⟩), quad φ_s=U_1 n. $
The real multiplier in the equation for $i B_s$ preserves $N$ pointwise. Projecting its product with $B$ onto the band would in general preserve only the integral of $N$. From rest at $s=0$ the long fields grow in proportion to $s$, $φ=s U_1 n$ and $Z=s ζ_1 n$. Then $i B_s=2s ζ_1 U_1 n B$, and at $s=1$ the envelope has the phase $θ=-ζ_1 U_1 n$. For the last statement differentiate @answer-of-flow with $D=d$,
$ -(κ ω_d (g d-c^2)+c(g κ^2+2c κ ω_d+d ω_d^2))/(g d-c^2)^2
  =-(g d κ ω_d+c^2 κ ω_d+c g κ^2+c d ω_d^2)/(g d-c^2)^2, $
and the last numerator is $(c κ+d ω_d)(g κ+c ω_d)$.]

Changing variable to $δ x$ in the primitive gives $n=O(δ)$ and hence $θ=O(δ)$ at fixed depth. A bound on the width of the band alone would allow much slower beats and a larger phase. The phase reaches about a hundredth of a radian in @fig-beneath and enters the equation at our order.

#proposition[Let a group of the same slow scale stand alone with no free long wave. Take a smooth decaying profile with integrable intensity and vanishing current at infinity, and let the group be much longer than the depth. Put $S_0 (κ)=S+2P(0^+;κ)$ and $c'=dif^2 ω\/dif κ^2$. The amplitude $A$ of the first harmonic obeys, through fourth order,
$ i A_t &=ω(κ-i ∂_x)A+g/(2ω) S_0 abs(A)^2 A \
        &quad - (i g)/(2ω)((S'_0-c' P_c)abs(A)^2 A_x+(c/ω S_0-c' P_c)A^2 overline(A_x)). $ <depth-elevation>] <depth-elevation-statement>
#proof[For such a group $cal(P)$ is the number $P(0^+)$ and $cal(P)'$ its derivative. Then @group-motion reads $i B_t=ω(κ-i ∂_x)B+S_0 N B-i S'_0 N B_x$. Put $C=B e^(i θ)$. The linear part acts as $ω(κ-i ∂_x-θ_x)$ on $C$, which is
$ ω(κ-i ∂_x)C-c θ_x C+c'/2 (2i θ_x C_x+i θ_(x x)C) $
up to terms of fifth order. Require $θ→0$ as $x→-∞$, so $θ_x=P_c N$. Write $J_B$ and $J_C$ for the currents of $B$ and $C$ in @envelope-of-amplitudes. To the order needed the linear terms give $N_t=-c N_x-c' (J_B)_x$. The derivative nonlinearity adds $-S'_0 (N^2)_x\/2$, whose primitive times $C$ is of fifth order. The higher dispersion terms also have at least three slow derivatives in $N_t$. Since $J_C=J_B+θ_x N$, using $J_C$ in place of $J_B$ changes the phase term times $C$ only at fifth order. Thus with $J=J_C$ we may use $θ_t=-P_c (c N+c' J)$ to obtain in $i C_t$ the terms
$ -θ_t C-c P_c N C+c' P_c (i N C_x+i/2 N_x C)=c' P_c (J C+i N C_x+i/2 N_x C)=i c' P_c (N C_x+C^2 overline(C_x)). $
The last step inserts $J C=-i(N C_x-C^2 overline(C_x))\/2$ and $N_x C=N C_x+C^2 overline(C_x)$. The change from $C$ to $A$ is that of @for-elevation.]

*The numbers in print.* The three coefficients occupy half a page in #cite(<Gandzha2014>,supplement:[p. 1205, Eqs. (4.2e) to (4.2g)]). They are rational functions of $σ$ and $κ d$, after #cite(<Sedletsky2003>,supplement:[p. 190, Eqs. (67) and (68)]). In our terms they are
$ q_3=-S_0/(2σ κ^3), quad Q_41=(S'_0-c' P_c)/(2σ κ^2), quad Q_42=(c S_0\/ω-c' P_c)/(2σ κ^2). $ <short-coefficients>
Putting these rational functions over common denominators gives the printed polynomials with one change. A small correction $Δ$, which the authors quote on p. 1212, Eq. (A1), from Slunyaev and leave out, belongs to $Q_41$ with the factor $1\/2$ and to $Q_42$ with $-1\/2$. The derivation by #cite(<Slunyaev2005>,supplement:[p. 930, Sect. 5]) retains the slow time derivative of the mean potential in Eqs. (42)–(44). In #cite(<Sedletsky2003>) the corresponding term drops out between Eq. (61) on p. 188 and Eq. (62) on p. 189. At $κ d=1$ the right pair is $-0.070$ and $-1.383$ in place of $-0.139$ and $-1.313$. The magnitude of each change is $0.00258$ at $κ d=2$ and $0.000012$ at $κ d=4$. The same three numbers follow from the earlier work of #cite(<Brinch-Nielsen1986>,supplement:[p. 459, Eqs. (3.3) and (3.4)]). They keep the flow as a second unknown and write the equation for the potential at the mean level. Eliminate the flow and pass to the elevation by their relation (A.5) on p. 471.

== Which groups keep their shape? <steady-groups>

Let all waves of a group turn with $b_k=φ_k e^(-i(Ω+V k)t)$. The envelope then moves at the speed $V$ and keeps its shape. By @one-way-equation the numbers $φ_k$ solve
$ (Ω+V k-ω_k)φ_k=sum Λ(k,k_1;k_2,k_3)overline(φ_(k_1))φ_(k_2)φ_(k_3). $ <steady>
The iteration below requires a finite positive bracket on every retained mode. A zero signals resonance with a free wave and prevents division by that entry. We take $V=c$, the group speed of the carrier, and put the frequency $Ω+V κ=ω_κ (1+ε^2\/4)$ slightly above that of the free wave. On deep water the cubic approximation on the line gives a soliton with peak steepness $ε$ in the leading envelope approximation, see #cite(<Zakharov1972>,supplement:[p. 62]) and #cite(<Peregrine1983>,supplement:[p. 24, Eq. (5.2)]). In the computation $ε$ sets the frequency. We measure the peak steepness separately as the largest modulus of the derivative of the complex free wave in metres. For the periodic band the call `breather` starts from a spectrum proportional to $exp(-abs(k-κ)\/(ε κ))$ and uses the stabilising factor introduced for a quadratic nonlinearity by #cite(<Petviashvili1976>,supplement:[p. 258, Eqs. (10)–(12)]). The iteration for more general powers is analysed in #cite(<Pelinovsky2004>,supplement:[pp. 1111–1112 and 1116, Eqs. (1.8)–(1.9) and Theorem 2.8]) and #cite(<Lakoba2007>,supplement:[pp. 1668–1669]). It divides the right side of @steady by the bracket and multiplies the result by $s^(3\/2)$, where $s$ is the ratio of the two sides after a product with $overline(φ_k)$ and a sum over $k$. The ratio must remain finite and positive. Rescaling the input by a positive factor $λ$ multiplies the cubic term by $λ^3$ and the ratio $s$ by $λ^(-2)$. The optimal cubic exponent $3\/2$ cancels this change exactly. Convergence in the other directions still needs to be checked.

A single Fourier mode also solves @steady. How can we tell that we found a packet? Let $r$ be the Euclidean norm of all coefficients except the largest in modulus, and $u$ the spacing of the working numbers at one. The call `breather` requires $r>sqrt(u) norm(φ)$ and the norm of the last change to be less than $sqrt(u) r$. Otherwise the modulation is unresolved. With 40 carrier waves in 2000 m, 35 modes and $ε=0.1$, the iteration for Dysthe's equation approaches a uniform train at $κ d=1.35$. At $κ d=1.40$ it gives a packet. These outcomes depend on the period and the band.

#drawing("steady",placement:none,caption:[Two groups computed with $ε=0.15$ that keep their shape in their own equations, before and after a hundred periods in the full equations of water. Left, the soliton of the cubic equation of Schrödinger loses its shape. Right, the Dysthe packet changes less. The frame travels at the linear group speed.]) <fig-steady>

*Does the water keep them too?* We give each group its bound waves and hand it to the full equations. The comparison in @steady-table shows how much of the shape is lost in a hundred periods. Even for the gentlest soliton of the cubic equation, the relative change exceeds a tenth. We form each packet from modes 1 to 79 and recover modes 1 to 160 after its passage through the water. With input $ε=0.1$ the Dysthe and super compact packets change by less than one per cent. With $ε=0.2$ the changes are 6.28 and 6.41 per cent.

The simulations of #cite(<Dyachenko2008>,supplement:[Section 5]) also show long-lived groups in the full equations. In the tank experiments of #cite(<Slunyaev2013b>,supplement:[pp. 067105-12 to 067105-13, Fig. 7]) the scaled crest height $A_"cr" ω_m^2\/g$ reached about 0.30. This measure uses the observed crest height and mean angular frequency. It differs from both $ε$ and the free-wave steepness in @steady-table.

#figure(kind:table,placement:none,numbers-table("steady",compact:true),caption:[The input parameter $ε$, measured initial peak steepness and changes after a hundred periods in the full equations of water. We minimise the relative Euclidean distance of the final and initial moduli over 501 trial speeds from 0.99 to 1.04 times the carrier group speed. The last column gives the excess of the best speed in per cent.]) <steady-table>

== What do the papers print? <printed-dysthe>

Two misprints on p. 109 of #cite(<Dysthe1979>) affect the equation for the potential. In the line below Eq. (2.17) the coefficient $3i k^3$ must be $8i k^3$, as in Eq. (2.15) on p. 108. The third term on the right of Eq. (2.19) must be $-i abs(A)^2 A_x\/2$, as #cite(<Janssen1983>,supplement:[p. 2, below Eq. (1)]) pointed out. Inserting the perturbation (3.1) with this minus sign gives the factors $1\/4$ and $7\/4$ on the amplitude and phase derivatives in Eqs. (3.2) and (3.3). The stability calculation on p. 110 already uses the corrected sign.
