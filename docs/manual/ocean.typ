// Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
#import "/WaterWaveDocs/manual.typ": *
= Crossing swell, shear and currents <ocean-env>

Two systems of swell can give a high crest at a crossing without either system growing. A single train can also grow higher as it meets a current, even if the flux of wave action stays constant. How can we separate these effects from an instability?

Start with a prediction that can be made from directions alone. On deep water the dispersion along the bisector changes sign when the two trains make an angle of about $70.53°$. The change of frequency that one uniform train imposes on the other changes sign at about $92.03°$. The first angle concerns a disturbance. The second can be measured without one. The two zeros in @fig-crossing_current separate the questions.

#drawing("crossing_current",placement:none,caption:[Two ways of changing the height of swell. At left the angle of each train to the bisector increases from zero to a right angle. The scaled dispersion $2-3cos^2(θ\/2)$ vanishes before the coupling $2ζ\/ξ$ does. The endpoints show directional limits. At right a uniform train enters an opposing current on deep water. Read the amplitude relative to its incident value against the fraction of the blocking speed. The curve ends before the group stops, where a forward description loses validity.]) <fig-crossing_current>

The choice of independent variable matters just as much as the choice of angle. A map of the sea at one instant calls for evolution in time. A record at a fixed gauge can be carried to another gauge in space. The measured amplitude then needs a different normalisation at each station.

#notation(key:"ocean")

== How does one train shift the other? <crossing-seas>

A narrow band about each direction lets us retain two independent phases. Take the full angle $0<θ lt.eq.slant π$, put $h=cos(θ\/2)$ and choose unit vectors $u=(h,sin(θ\/2))$ and $v=(h,-sin(θ\/2))$. The carriers are $a=k u$ and $b=k v$. The parameter `angle` of `CrossingSeas` is $θ$ in radians. The first period sets the scale through `waves` wavelengths of length $2π\/k$. Only the envelopes need be periodic. Choose separated bands so a wave belongs to just one of them.

The first harmonics of the elevation are the real parts of $Z=A e^(i a dot x)$ and $Y=B e^(i b dot x)$. The fields in metres include the fast rotation in time. Pass `z = coefficients(p, A0, B0)` and recover `A, B = envelope(p, z)`. Use scalar `length` and `modes` for a line and pairs for a plane. Use $D=-i nabla$, write $ρ_A=abs(A)^2$ and $ρ_B=abs(B)^2$, and project every product back to its retained band with $cal(P)$. The notation $M_(A B) ρ_B$ means that each Fourier coefficient of the intensity is multiplied by the number $M_(A B) (q)$ at its own spatial wavenumber $q$ in rad/m. Set all $M_(i j) (0)=0$.

The two crests can arrive together. For this reason the steepness estimate is $k max_x (abs(A)+abs(B))$. In strict mode a value above 0.35 at the start of a time advance stops the calculation. The constructor also refuses $k d<0.5$ and warns for $0.5 lt.eq.slant k d<1$.

The cubic model of #cite(<Onorato2006>) in the geometry of #cite(<Onorato2010>, supplement:[pp. 48, 50, Eqs.~(8)–(17), (20)–(22)]) has a useful extension. Write one equation for both orders,
$ i A_t=W_A (D) A+cal(P) [A (ξ ρ_A+2ζ ρ_B+M_(A A) ρ_A+M_(A B) ρ_B)+R_A]. $ <ocean-motion>
Exchange $A,B$ and $u,v$ for the other equation. With $ω^2=g k tanh(k d)$, set $c=ω'$, $α=ω''\/2$ and $J=g\/(2ω)$. The canonical intensity of the first band at the carrier is $J ρ_A$, by @amplitude. A displacement $q$ of the carrier changes its magnitude by $u dot q+(abs(q)^2-(u dot q)^2)\/(2k)$ through second order. Taylor expansion therefore gives the cubic model
$ W_A (q)=ω+c u dot q+α(u dot q)^2+c/(2k) (abs(q)^2-(u dot q)^2), quad R_A=0. $ <ocean-symbol>
Along the bisector on deep water the quadratic coefficient is $ω(2-3h^2)\/(8k^2)$. Its zero occurs at $θ\/2=arccos sqrt(2\/3)≈35.264°$. A scalar period retains that line except at exact opposition, when it retains the line of propagation and uses $u=(1,0)$ and $v=(-1,0)$. A pair of periods retains the plane throughout.

Each term of the four-wave sum that brings a wave from the other band can place it on either of the two incoming legs. The two terms agree by symmetry. The strength of a wave with itself enters only once. In the normalisation of @depth-strength this gives
$ ξ=J Λ(a,a;a,a), quad ζ=J Λ(a,b;a,b). $ <ocean-strengths>
On deep water $M=0$ at cubic order. Put $z=2h$ and write $ξ=J k^3=ω k^2\/2$. The equal-frequency kernel of #cite(<Gramstad2011a>, supplement:[p. 062102-8, Eq.~(A2a)]) has $ω_(a+b)^2=z ω^2$. Dividing its coefficient $E$ by $k^3$ gives
$ (2ζ)/ξ=e(z)=-1/8 (z^4-20z^2+48+8 (z^2-4)^2/(z-4)). $ <ocean-coupling>
Bisection between $z=1$ and $z=2$ gives $z≈1.38889619$, or $θ\/2≈46.017°$. A uniform train has frequency $ω+ξ ρ_A+2ζ ρ_B$, so changing only $ρ_B$ measures the sign of this shift.

=== What happens at opposition?

The fourth-order deep-water theory resolves a displacement within each band. The separate coefficients of two directions can become large as those directions become dependent. The velocity they represent stays finite.

#proposition[Let $n$ be the unit bisector held fixed as the angle opens. The coefficient multiplying the cross derivatives has the smooth one-sided extension
$ H_A=J k^2 (3/4 e u + e'/2 (n-h u)) -> J k^2 (-3/2 u+1/2 n) $ <ocean-vector>
as $θ$ tends to $π$. The vector $H_B$ uses $v$ in place of $u$.]
#proof[The combination in #cite(<Gramstad2011a>, supplement:[pp. 062102-3, 062102-8, Eqs.~(11), (A2b,c)]) is $J(F a+G b)$ after conversion to metres. Put $f=F\/k$ and $l=G\/k$. Substitution of $ω^2=g k$ and $ω_(a+b)^2=z ω^2$ gives
$ f&=((z^2-4)(z^5-8z^4-48z^2+128z-64))/(32z(z-4)^2), \
  l&=-1/4 ((18(z-8))/(z-4)^2-2/z+z^2+6(z+1)). $
To combine them write $e=-z^4\/8-z^3-3z^2\/2-8z-38-144\/(z-4)$. Its derivative is $-z^3\/2-3z^2-3z-8+144\/(z-4)^2$. Multiplication of $l$ by $2z$ gives this derivative, since $z(z-8)=(z-4)^2-16$. Subtract the two fractions over $32z(z-4)^2$. The numerator of $f-l$ is
$ z(z^6-8z^5+4z^4-32z^3-80z^2+640z-768) $
and the difference is $3e\/4-z e'\/4$. Thus each fraction has the same pole $1\/(2z)$, and
$ f u+l v=(f-l)u+l(u+v)=(3e\/4-z e'\/4)u+e' n\/2. $
Here $u+v=z n$. The only remaining denominator involves $z-4$, which stays away from zero on $0 lt.eq.slant z lt.eq.slant 2$. The values $e(0)=-2$ and $e'(0)=1$ give @ocean-vector. The direction $n$ specifies the approach to opposition. In the scalar problem the projection along the common line removes the term in $n$.]

At fourth order use $W_A (q)=sqrt(g abs(a+q))$ and $u_A=u$, $u_B=v$. The return velocity from band $j$ is obtained by extending a surface Fourier mode into the water as $e^(abs(q) z')$ at vertical coordinate $z'<0$. Its normal derivative at zero multiplies by $abs(q)$. The surface source in #cite(<Gramstad2011a>, supplement:[p. 062102-3, Eqs.~(13)–(15)]) is $J k u_j dot nabla ρ_j$. Taking the horizontal gradient of the resulting potential and projecting on $k u_i$ gives
$ M_(i j) (q)=-J k^2 (u_i dot q)(u_j dot q)/abs(q) quad (q≠0). $
Write $p_A="Re"(overline(A)D A)$ and define $p_B$ with $B$. The derivative terms in that work become
$ R_A=3J k^2 ρ_A u dot D A + H_A dot (A D ρ_B+2ρ_B D A)+2A H_B dot p_B. $ <ocean-fourth>
The first harmonic now represents a canonical variable scaled at the centre. The factor $sqrt(ω(abs(a+q))\/ω(k))$ in the elevation has first correction $u dot q\/(4k)$. Thus add $(u dot D A)\/(4k)$ to $A$ in the free part and the corresponding correction to $B$.

For either order the second harmonics add
$ "Re"[k(3-s^2)/(4s^3) (Z^2+Y^2)+C_+ Z Y+C_- Z overline(Y)], quad s=tanh(k d). $
Use @push and @response with vector dot products for the pairs $(a,ω),(±b,±ω)$. Their positive and negative Fourier amplitudes are half the real-wave amplitudes. Doubling the complex product to take its real part leaves $C_±=g(G_q Y_"pair"-ν X)\/(2(g G_q-ν^2))$ for $q=a±b≠0$. The zero mode is absent. An identical pair occurs just once, which halves this coefficient and gives the displayed self harmonic.

== Which flow returns beneath two groups? <crossing-depth>

At finite depth a very long modulation still moves water through the whole column. Each train sees the current along its own heading. The two peaks have the geometry of #cite(<Toffoli2007>, supplement:[p. 784, Fig.~1]). The kinetic energy in Eq.~(4.7) of #cite(<Krasitskii1994>) supplies the cubic and quartic terms. Eliminating the nonresonant cubic interactions and symmetrising the four legs gives the reduced kernel in his Eq.~(3.25). We use its form @depth-strength to derive a cubic finite-depth extension. The split into a regular interaction and a flow follows #cite(<Gramstad2011>, supplement:[pp. 415–417]). The fourth-order crossing equation above is restricted to deep water.

#proposition[Let $q=ε m$ with $abs(m)=1$, $ε>0$, and take the limit at fixed finite depth. Suppose both pair centres lie within $O(ε)$ of their respective carriers $k u_i$ and $k u_j$. The centre of a pair is the midpoint of the two wavevectors before conjugation. Put $r_i=m dot u_i$, $l=∂ω\/∂d=g k^2 (1-s^2)\/(2ω)$ and
$ F(w)=(g k^2 r_i r_j+d l^2+w k l(r_i+r_j))/(g d-w^2). $
The limiting flow acting on the intensity of train $j$ in the equation of train $i$ is
$ M_(i j) (q)=-J/2 (F(c r_i)+F(c r_j)). $ <ocean-flow>
The response at exactly zero wavenumber is set to zero.]

#proof[Pair a wave and a conjugate from band $i$ with difference $q$, and two from band $j$ with difference $-q$. Denote their drives in @push by subscripts $i,j$. Write the first pair as $k u_i+p_i ± q\/2$ and the second as $k u_j+p_j ∓ q\/2$. The bounds $p_i,p_j=O(ε)$ ensure that the frequency gradients at the two midpoints differ from $c u_i,c u_j$ by $O(ε)$. Taylor expansion then gives $ν_i=ε c r_i+O(ε^2)$ and $ν_j=-ε c r_j+O(ε^2)$. The sums of signed wavevectors divided by their signed frequencies tend to $2k u_i\/ω$ and $2k u_j\/ω$. Since $G_q=d ε^2+O(ε^4)$,
$ X_i=2 ε k r_i\/ω+O(ε^2), quad X_j=-2 ε k r_j\/ω+O(ε^2). $
Both values of $Y$ tend to $ω^2\/g-g k^2\/ω^2=-2l\/ω$. Thus the three terms of the numerator of @work, divided by $-4ε^2\/ω^2$, tend in order to
$ g k^2 r_i r_j, quad d l^2, quad (c r_i) k l (r_i+r_j). $
Its denominator divided by $2ε^2$ tends to $g d-(c r_i)^2>0$ by @no-three. Hence $W_(i j) -> -2 F(c r_i)\/ω^2$. Reversing the pairs reverses the signs of the differences and exchanges $r_i,r_j$, giving $-2 F(c r_j)\/ω^2$ for the other ordering.

The factor $ω^2\/8$ in @depth-strength changes their sum to $-(F(c r_i)+F(c r_j))\/4$. For two distinct bands there is one small difference and two placements of the incoming waves. Within one band the two difference splits may have different directions for a single quartet. Relabelling the two incoming waves makes their contributions equal after summation. Each case doubles the result. Multiplication by $J$ converts intensity to surface units and gives @ocean-flow. When $q=0$ the kernel itself omits both responses.]

For $r_i=r_j=1$ this gives exactly the drop in @close-waves multiplied by $J$. The two transport frequencies in the cross term are generally different. Averaging the two orderings makes $M_(i j)=M_(j i)$ and reversing $m$ leaves the multiplier unchanged. These properties are essential for the energy.

=== What is conserved?

The two trains shift one another in phase, but neither can receive net action from the other in this model. Let $A_A=A$, $A_B=B$ and write $a_(i q)$ for their Fourier coefficients. The Hamiltonian consists of
$ cal(H)_2&=sum_(i,q) W_i (q) abs(a_(i q))^2, \
  cal(H)_4&=⟨ξ/2 (ρ_A^2+ρ_B^2)+2ζ ρ_A ρ_B+1/2 sum_(i,j) ρ_i M_(i j) ρ_j⟩ $
and, at fourth order on deep water, the additional quartic energy
$ cal(H)_D=⟨sum_i (3/2 J k^2 ρ_i u_i+2ρ_j H_i) dot p_i⟩, quad j≠i. $
Here $j$ in the last sum denotes the other train. Differentiate with respect to $overline(A)$. The symmetry and evenness just proved make the two variations of the flow energy equal. The variation of $⟨f dot p_A⟩$ with fixed real $f$ is $f dot D A+A D dot f\/2$, by integration by parts. The variation of $ρ_A$ supplies $A$, and the identity $A p_A+A D ρ_A\/2=ρ_A D A$ gives @ocean-fourth. Restriction to the Fourier bands projects the gradient, giving @ocean-motion.

Write this gradient as $N_i=i ∂_t A_i$. Then $dif cal(H)\/dif t=2"Re" sum_i ⟨overline(N_i)(-i N_i)⟩=0$. An independent constant phase on each train leaves every energy term unchanged. The variation along $i A_i$ is therefore zero, which gives $dif ⟨ρ_i⟩\/dif t=0$. A common displacement gives the same identity along $i D A_i$ summed over the trains, so $sum_i ⟨p_i⟩$ is constant. Adding $sum_i k u_i ⟨ρ_i⟩$ gives the normalised momentum in the retained directions. Multiplication by $J$ gives physical momentum per unit density at this order. These identities assume no forcing or loss.

== Which disturbance grows? <crossing-stability>

A sideband can grow at the expense of its own carrier even when both actions are constant. Work in the rotating phase of each uniform train with real amplitudes $a_i$. Denote the upper perturbation by $x_i$ and the conjugate lower one by $y_i$, each evolving as $e^(-i Ω t)$. The coefficient at $K$ of the first intensity change is $a_i (x_i+y_i)$. Put
$ S_i=(ξ+M_(i i) (K))a_i^2, quad C=(2ζ+M_(A B) (K))a_A a_B. $
At cubic order let $V_i=c u_i dot K$ and let $D_i$ be the even quadratic part of @ocean-symbol at $K$. Subtraction of the uniform frequencies removes the terms proportional to the unperturbed intensities. The upper row is
$ (Ω-V_i)x_i=D_i x_i+S_i (x_i+y_i)+C(x_j+y_j). $
Conjugation of the lower row changes the sign on the right and replaces the first $x_i$ there by $y_i$. With $s_i=x_i+y_i$ and $t_i=x_i-y_i$, addition and subtraction give
$ (Ω-V_i)s_i=D_i t_i, quad (Ω-V_i)t_i=(D_i+2S_i)s_i+2C s_j. $
Multiplying the first equation by $Ω-V_i$ eliminates $t_i$ without division. The determinant of the two remaining equations is zero precisely when
$ product_(i=A,B) [(Ω-V_i)^2-D_i (D_i+2S_i)]=4D_A D_B C^2. $ <ocean-quartic>
This is the four-mode relation obtained from the coupled equations of #cite(<Shukla2006>, supplement:[p. 094501-2, Eqs.~(1a,b)]). Keeping the two projections in @ocean-symbol retains the opposite signs of the mixed derivatives for oblique disturbances. Along the bisector $V_A=V_B$ and $D_A=D_B$. Equal amplitudes then give the two scalar branches $S_A±C$ by setting $s_B=±s_A$.

For fourth order form the rows directly. With $σ=+1$ for $x_i$ and $-1$ for $y_i$, the linear diagonal is $σ(W_i (σ K)-ω)$. Keep the intensity terms $σ(S_i s_i+C s_j)$. Put $f_i=H_i dot K$. The two terms in @ocean-fourth differentiating $A_i$ add $3J k^2 (u_i dot K)a_i^2+2f_i a_j^2$ to the diagonal. Differentiating the other intensity gives $f_i a_i a_j s_j$, and the perturbation of $p_j$ gives $σ f_j a_i a_j t_j$. The largest imaginary part of the four eigenfrequencies is the amplitude growth rate returned by `sideband_growth`. The scalar limit with a single band has squared growth $-D_A (D_A+2S_A)$ when this is positive.

== What changes under vertical shear? <vorticity-shear>

A constant surface velocity translates a wave group. A velocity gradient also changes its intrinsic frequency, the curvature of its dispersion and its interaction with the induced current. In `VorticityEnvelope` the upward coordinate is $z$ and $U(z)=U_0+Ω z$. The value of `vorticity` is $Ω$ in reciprocal seconds. Write $m=k d$, $s=tanh m$ and $δ=1-s^2$. With $w$ measured relative to the surface, the relation of #cite(<Thomas2012>, supplement:[p. 127102-5, Eq.~(37)]) gives
$ w^2+Ω s w-g k s=0, quad w=sqrt(g k s+(Ω s\/2)^2)-Ω s\/2, quad ω=w+k U_0. $ <shear-root>
The plus sign of the mixed term fixes the minus sign outside the root.

=== Which terms share the curvature factor?

The group speed and curvature can both be obtained without a choice of amplitude. Hold $Ω,d$ fixed. Set $X=Ω s\/w$ and $r=k w'\/w$. Differentiating @shear-root once gives
$ (2w+Ω s)w'=g s+(g k-Ω w)s'. $
Use $g k-Ω w=w^2\/s$, $s'=d δ$ and $g k s=w^2(1+X)$ to get
$ r=(1+X+m δ\/s)/(2+X), quad c=U_0+r w\/k. $
A second differentiation gives
$ (2w+Ω s)w''=2g s'+(g k-Ω w)s''-2(w')^2-2Ω s' w'. $
Since $s''=-2d^2 s δ$, multiplication of the right side by $k^2 s\/(2w^2)$ gives $m δ(1+X)-m^2 s δ-s r^2-m δ X r$. Division by $2w+Ω s=w(2+X)$ yields
$ α=w''/2=w/(k^2 s(2+X)) [m δ(1-m s+(1-r)X)-s r^2]. $ <shear-curvature>
The common prefactor in #cite(<Thomas2012>, supplement:[p. 127102-6, Eq.~(48)]) thus applies to both terms of the bracket. In deep water $m δ$ and $m^2 δ$ vanish. With zero shear this gives $α=-w\/(8k^2)$ as required by the square root.

=== Can shear reverse the instability?

The shear also acts through the mean motion. In surface metres the equation is $i A_t=(ω+c D+α D^2)A+β cal(P)(abs(A)^2 A)$. The second harmonic adds $"Re"(b Z^2)$ with $Z=A e^(i k x)$. For the coefficients of #cite(<Thomas2012>, supplement:[pp. 127102-5–8, Eqs.~(44), (49)–(60), (71)]) put $l=m Ω\/w$ and form
$ P&=9-12s^2+13s^4-2s^6+(27-18s^2+15s^4)X \
   &quad +(33-3s^2+4s^4)X^2+(21+5s^2)X^3+(7+2s^2)X^4+X^5, \
  Q&=(1+X)^2 (1+r+l)+1+X-r s^2-m s X, \
  Y&=(2s^3 [(1+X)(2+X)+r δ])/(s r(r+l)-m(1+X)). $
The resulting coefficients are
$ β=(w k^2 (P+Q Y))/(8(1+X)(2+X)s^4), quad b=(k[3-s^2+(3+s^2)X+X^2])/(4s^3). $ <shear-cubic>
Take the limit $m -> infinity$ at fixed $k,Ω$. The ratios $r$ and $l\/m$ tend to $(1+X)\/(2+X)$ and $X$, with $X$ now evaluated on the deep branch. The coefficient of $m$ in $Q$ is $X[(1+X)^2-1]=X^2(2+X)$. Dividing the denominator of $Y$ by $m$ gives the limit $r X-(1+X)=-2(1+X)\/(2+X)$. Thus $m Y -> -(2+X)^2$ and the product $Q Y$ contributes $-X^2(2+X)^3$. Adding this to $P$ at $s=1$ gives $(2+X)(4+10X+8X^2+3X^3)$. The deep coefficient is therefore
$ β=(w k^2 (4+10X+8X^2+3X^3))/(8(1+X)). $
The deep numerator factors as $(3X+2)(X^2+2X+2)$. On the branch $X>-1$ the coefficient $β$ therefore changes sign at $X=-2\/3$. The one-band calculation in @crossing-stability gives the growing range $α K^2 (α K^2+2β a^2)<0$. A uniform $U_0$ cancels from this condition. With $Ω=0$ the finite-depth threshold returns to $k d≈1.362783$ of @any-depth. The dependence on shear is also discussed in #cite(<Touboul2016a>, supplement:[Eqs.~(11)–(14)]).

== How far can we follow an opposing current? <current-fetch>

A gauge fixes a frequency, whereas a slowly varying steady current changes the wavelength. This distinction is central to the opposing currents studied by #cite(<Onorato2011>) and the collinear theory of #cite(<Hjelmervik2009>, supplement:[pp. 269–271, Eq.~(2.5)]). Give `CurrentEnvelope` a record length `period` in seconds and a velocity `current` as a function of fetch $x$ in metres. The carrier frequency is $ω=2π "waves"\/"period"$. At each station solve
$ ω=U(x)k+w(k), quad w(k)=sqrt(g k tanh(k d)), quad V=U+w'(k)>0. $ <ocean-fetch-root>
The branch is selected by its positive group velocity in the laboratory. The concavity established in @no-three makes the leftmost positive root unique on that branch. For $U<0$ at finite depth the initial slope must be positive, so $U+sqrt(g d)>0$. The slope decreases to $U$. At its zero the frequency reaches its maximum. A prescribed frequency at or above this maximum admits no forward solution.

On deep water solve the quadratic in $sqrt(k)$ and rationalise the smaller root to obtain
$ k=(2ω/(sqrt(g)+sqrt(g+4ω U)))^2, quad U> -g/(4ω). $
At equality the two roots coalesce and $V=0$. Even with `regime_check=:off` a forward solution stops here. A reflected wave needs another description.

=== Which amplitude passes from gauge to gauge?

Supply the complex elevation envelope $A$ in metres after removing $e^(-i ω t)$ from the positive carrier in the real-part convention. A pure 1 cm carrier enters as `coefficients(p, 0.01)`. Even a real function is read as an envelope. A raw gauge trace would put the carrier outside the narrow band. The collinear current model does not accept `signal=:real`.

The intrinsic action density is proportional to $⟨abs(A)^2⟩\/w$, since the wave energy at leading order is proportional to mean squared elevation. Transport at speed $V$ therefore suggests the scaling of #cite(<Ruban2011a>, supplement:[Eqs.~(1)–(6)]). We continue it to finite depth using @ocean-fetch-root. Define
$ F=V\/w, quad F_0=F(0), quad B=sqrt(F\/F_0) A. $
Here $q$ is a temporal offset in rad/s. The spatial offsets of @ocean-symbol are in rad/m. A Fourier mode $e^(i q t)$ of the envelope has observed frequency $ω-q$ after multiplication by $e^(-i ω t)$. The inverse of @ocean-fetch-root has derivatives $1\/V$ and $-w''\/V^3$. Indeed differentiating $V ∂_ω k=1$ gives $w''(∂_ω k)^2+V ∂_ω^2 k=0$. Thus the local wavenumber at $ω-q$ is $k-q\/V-α q^2\/V^3$ to second order. An additional shift $β abs(A)^2$ of the frequency reduces the wavenumber by $β abs(A)^2\/V$ at fixed frequency. Use the zero-shear coefficients of @shear-curvature and @shear-cubic evaluated at the local $k$.

The phase $e^(i integral k dif x)$ contributes $-k$ to $i ∂_x$. With $D_t=-i ∂_t$ the equation becomes
$ i B_x=(-k+D_t/V+(α D_t^2)/V^3) B+(β F_0)/(V F) cal(P)(abs(B)^2 B). $ <ocean-fetch-motion>
The inner product of $B$ with the right side is real at every $x$. The linear part has real Fourier eigenvalues, and the nonlinear part contributes a real multiple of $⟨abs(B)^4⟩$ because $cal(P)B=B$. Taking twice the real part after multiplication by $-i$ gives $∂_x ⟨abs(B)^2⟩=0$. Consequently
$ F ⟨abs(A)^2⟩=F_0 ⟨abs(B)^2⟩=F_0 ⟨abs(A(0))^2⟩. $ <ocean-fetch-flux>
This is an exact invariant of the undamped forward equation. The derivation assumes slow variation and a narrow band. Close to blocking both the inverse dispersion and the amplitude factor become large. A small incident steepness alone cannot justify that limit.

The state stores $B$. Use `current_carrier(p,x)` for $k,w,V,F$. Give `fetch=x` to `coefficients` and `envelope` when converting between $A$ and the stored field at that station. The same keyword selects the local normalisation for `surface_elevation`, `steepness`, `conserved_quantities` and `sideband_growth`. Its default is zero. Preserve the absolute fetch when passing from one reach to the next with `evolve!(a,p,(x₀,x₁))`. The default undamped advance uses the norm relaxation of #cite(<Ketcheson2019>, supplement:[p. 2853, Eqs.~(2.1)–(2.4)]). For a trial increment $b$ the nonzero real multiplier $λ$ preserving the squared norm solves $2"Re"⟨overline(B)b⟩+λ⟨abs(b)^2⟩=0$. Conservation of this norm controls one scalar quantity. Phase accuracy still requires resolution in fetch.

== What does a lateral jet conserve? <lateral-jet>

A jet $U(y)$ refracts a train even where the speed is independent of fetch. Give `CurrentEnvelope` two lengths in metres to follow it in time. Here $ω,c,α,β$ are the still-water coefficients. The default `shear=:doppler` retains
$ i A_t=(ω+c D_x+α D_x^2+c/(2k) D_y^2)A
  +cal(P)[U(y)(k+D_x)A+β abs(A)^2 A]. $ <jet-motion>
The current contributes both $-U A_x$ and $-i k U A$ to $A_t$. Since the real multiplier $U$ commutes with $D_x$, its contribution to $⟨overline(A)i A_t⟩$ is real by periodic integration in $x$. The other terms have real means by the argument for @ocean-fetch-flux. Thus the unweighted action stays constant, even though translation across the jet is no longer a symmetry.

The deep-water option `shear=:full` adds $-cal(P)(U_y A_y)\/(2k)$ on the right of @jet-motion, from #cite(<Hjelmervik2009a>, supplement:[pp. 29–30, Eq.~(148)]). Its contribution to $dif ⟨abs(A)^2⟩\/dif t$ is $-"Im"⟨overline(A) U_y A_y⟩\/k$. A transverse phase gradient correlated with the shear can therefore change this action. Use the full equation when this gradient term matters and compare the two evolutions on the same initial field.
