// Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
#import "/WaterWaveDocs/manual.typ": *
= Can a wave grow sideways? <planar-packets>

A train that looks stable in a narrow flume may grow in a basin. Keep the spacing of the neighbours along the flume and turn their crests a little. The same return current must now serve a group that can send water out through its sides. At the depth considered here the dispersive curvature and the total nonlinear frequency response change sign at different angles.

Take gravity $g=1$ m/s², carrier wavenumber $κ=1$ rad/m, depth $d=1.2$ m and amplitude $a=0.1$ m. The neighbours at offsets $±(0.1,0)$ rad/m have zero exponential growth. At $±(0.1,0.06)$ rad/m the rate is $0.001681574$ per second. The growing directions form the dark tongue in @fig-oblique. Only a box wide enough to admit a point in this tongue will reveal the instability.

#drawing("oblique",placement:none,width:100%,caption:[Growth of sidebands in `DaveyStewartson`. The left panel varies their offset for the gravity wave in the text. Reflection in either axis gives the other quadrants. The right panel keeps $K=(0.08,0.08)$ rad/m, $κ=g=1$ in SI units and $a=0.05$ m. The dashed line separates elliptic flow on its left from hyperbolic flow on its right. Grey masks the harmonic, long--short and directional resonances described in @ds-capillary. The colour scales differ.]) <fig-oblique>

The rate comes from the small disturbance calculation of #cite(<Davey1974>,supplement:[pp. 107–108, Eqs. (3.1)–(3.9)]). We first find the water motion that produces the angular dependence. We then determine which directions grow and how much room they require.

#notation(key:"planar")

== Where does the water go? <ds-derivation>

A packet transports water in the direction of its carrier. Beneath the packet the surface level changes and the water flows back. The long wave in #cite(<Benney1969a>,supplement:[pp. 379–380, Eqs. (1.19)–(1.21)]) has its own dynamics. Here we take the response stationary in the group frame, as in #cite(<Davey1974>,supplement:[pp. 105–106, Eqs. (2.13c)–(2.15)]). This excludes an independently incident long wave.

Let $σ$ denote surface tension and $ρ$ water density. Write $s=tanh(κ d)$, $r=1-s^2$, $B=σ κ^2\/(ρ g)$ and $G=g(1+B)$. The positive frequency at wavenumber magnitude $k$ is
$ ω(k)=sqrt((g k+σ k^3\/ρ)tanh(k d)), quad ω=ω(κ), quad c=ω'(κ). $ <ds-frequency>
We use $c$ for the group speed and $p=ω\/κ$ for the phase speed. A change of depth at fixed $κ$ differentiates only the hyperbolic tangent. Thus
$ J=G/(2ω), quad ℓ=∂_d ω=(G κ^2 r)/(2ω)=J κ^2 r, quad E=κ+c ℓ/g. $

The real surface to first order is $"Re" Z$ with $Z=A(x,y,t)e^(i κ x)$. The complex envelope $A$ in metres includes the time factor $e^(-i ω t)$. In the linear dynamic condition $φ_t+G η=0$ a time derivative multiplies by $-i ω$. Hence the first potential at the undisturbed surface is $"Re"(-2i J Z)$. The coefficient of the positive exponential alone is $U=-i J A$ when the common time phase is retained. Put $I=abs(A)^2$.

*Mass transport.* The horizontal velocity at the surface has complex amplitude $2κ J A$. Multiplying by the elevation and averaging over a carrier period leaves half the real part of the product of one amplitude with the conjugate of the other. The transported volume per unit width is therefore $κ J I$. Write $Q$ for the physical mean potential and $ζ$ for the change in level. To the order in question the depth-integrated long velocity is $d nabla Q$. In the group frame the time derivative of the mean is $-c ∂_x$, so conservation of volume reads
$ -c ζ_x +d(Q_(x x)+Q_(y y)) +κ J I_x=0. $ <ds-volume>

*Pressure.* At the mean surface the horizontal and vertical wave velocities have amplitudes $2κ J A$ and $-i ω A$. The mean kinetic term in Bernoulli's equation is $(4κ^2 J^2+ω^2) I\/4$. Evaluating $φ_t$ at the displaced surface adds the mean of $η φ_(t z)$, namely $-ω^2 I\/2$. The sum is $[κ^2 J^2-ω^2\/4]I=κ^2 J^2 r I$, since $2κ J s=ω$. The curvature has no quadratic term. Fix the volume and put the mean current equal to zero. Subtracting the spatial average gives
$ g ζ=c Q_x-ℓ J (I-⟨I⟩). $ <ds-level>

*Current.* Differentiate @ds-level in $x$ and substitute for $ζ_x$ in @ds-volume. The coefficient of $Q_(x x)$ becomes $d-c^2\/g$, and that of $I_x$ becomes $J E$. Division by $d$ gives
$ α Q_(x x)+Q_(y y)=-(J E)/d I_x, quad α=1-c^2/(g d). $ <ds-current>
A nonconstant Fourier component has the factor $e^(i(q_x x+q_y y))$. Its two second derivatives supply the negatives of the squared wavenumbers. Hence
$ hat(Q)(q)= (i J E q_x)/(d(α q_x^2+q_y^2)) hat(I)(q), quad hat(Q)(0)=hat(ζ)(0)=0. $ <ds-division>
The whole mean response thus costs one division for each nonzero difference of two retained modes. We require $α q_x^2+q_y^2≠0$ for every such difference throughout this chapter. The restriction matters on the hyperbolic side of @ds-capillary.

*Phase.* A uniform current adds $κ Q_x$ to the frequency. A small change in depth adds $ℓ ζ$. Write $S$ for the frequency shift per square metre of a uniform wave at fixed mean level. The resulting laboratory equation is
$ i A_t=Ω(-i nabla) A+V A, quad V=S I+κ Q_x+ℓ ζ. $ <ds-motion>
The linear symbol is either the exact $ω(sqrt((κ+q_x)^2+q_y^2))$ or its expansion
$ Ω(q)=ω+c q_x+λ q_x^2+μ q_y^2, quad λ=1/2 ω''(κ), quad μ=c/(2κ). $ <ds-symbol>
Indeed, squaring $κ+q_x+q_y^2\/(2κ)$ recovers the squared magnitude through degree two. Substitution in the one-variable Taylor polynomial gives @ds-symbol. The exact option alters only the linear part.

For gravity alone the fixed-level coefficient is
$ S=J κ^3 (9s^4-10s^2+9)/(8s^3). $ <ds-gravity>
The general coefficient is derived in @ds-djordjevic-erratum. Combining @ds-division and @ds-level now writes $hat(V)=C hat(I)$ with
$ C(0)=S, quad C(q)=S-J ℓ^2/g-(J E^2 q_x^2)/(d(α q_x^2+q_y^2)) quad (q≠0). $ <ds-response>
The two appearances of $E$ have distinct origins. One measures the forcing of the long wave, the other its effect on the phase. A constant train has no return flow. Taking a long but nonconstant modulation along $x$ instead subtracts both terms in @ds-response.

=== Energy of the closed packet <ds-energy>

The induced flow returns energy to the carrier as well as taking it away. Keeping only the local cubic energy would miss this exchange. Use area averages and write $a_q$ for the Fourier coefficients of $A$.

#proposition[With no noise and zero net growth, the projected motion preserves
$ N=sum_q abs(a_q)^2, quad P=sum_q q abs(a_q)^2, quad
  cal(H)=sum_q Ω(q)abs(a_q)^2+1/2 ⟨I V⟩. $ <ds-invariants>
The two components of $P$ measure momentum relative to the carrier.]
#proof[The real even multiplier in @ds-response makes the map $I↦V$ self-adjoint. In the variation of $⟨I V⟩$ the part $⟨I δ V⟩$ therefore equals $⟨V δ I⟩$. Holding $A$ fixed while varying $overline(A)$ gives $δ I=A δ overline(A)$. The derivative of the quartic term with respect to $overline(a_q)$ is the Fourier coefficient of $V A$ at $q$. The quadratic term contributes $Ω(q)a_q$. Thus $i dot(a)_q=∂cal(H)\/∂overline(a_q)$. Substitution in the time derivative of the real energy gives twice the real part of $i sum_q abs(dot(a)_q)^2$, which vanishes.

For any real weights $b_q$, the variations $δ a_q=i b_q a_q$ give $δ cal(H)=2 "Re" sum_q i dot(a)_q (-i b_q overline(a_q))$, the time derivative of $sum_q b_q abs(a_q)^2$. A common phase leaves the intensity fixed. Translation moves both $I$ and $V$ by the same amount and preserves their averaged product. Choosing $b_q=1,q_x,q_y$ proves the three remaining identities.]

For indices $-M,…,M$ the intensity needs $-2M,…,2M$. A cubic product reaches $3M$, so an alias of order $4M+1$ or higher misses every retained index. Padding each axis to at least this size preserves the finite Fourier sums in the proof.

== Which angles grow? <ds-oblique>

A sideband alone cannot tell us the growth rate. The carrier couples it to the conjugate of its opposite neighbour. Remove the uniform phase $e^(-i(ω+S a^2)t)$ and write the remaining envelope as $a+u$ with real $a>0$. Its intensity to first order is $a^2+a(u+overline(u))$. At a nonzero offset $K$ put
$ D=(Ω(K)+Ω(-K))/2-ω, quad O=(Ω(K)-Ω(-K))/2, quad R=C(K)a^2. $
The first sideband obeys $i dot(u)_K=(O+D+R)u_K+R overline(u_(-K))$. Conjugating the equation at $-K$ reverses the sign on its right. Subtracting the common phase rate $O$ leaves the matrix
$ mat(D+R,R; -R,-D-R). $
Its trace is zero and its square is $[(D+R)^2-R^2]$ times the identity. The two eigenvalues are nonzero and purely imaginary precisely when $D(D+2R)<0$. Thus the positive exponential growth per second is
$ g_s=sqrt(max(0,-D(D+2C(K)a^2))). $ <ds-growth>

For the quadratic symbol write $t=(K_y\/K_x)^2$ for the squared slope of a direction with $K_x≠0$. Then $D=K_x^2 (λ+μ t)$. The two factors $C$ and $λ+μ t$ must have opposite signs, and $0<abs(D)<2abs(C)a^2$. The first condition selects the direction, the second the length of the modulation. In the long-wave limit these are the two angular factors of #cite(<Davey1974>,supplement:[p. 108, Eqs. (3.7)–(3.9)]), with the normalization checked in @ds-djordjevic-erratum.

#theorem[For gravity and quadratic dispersion there is exactly one change of collinear stability on $0.5 lt.eq.slant κ d lt.eq.slant 1.4$. It lies between $1.362782$ and $1.362783$. From the lower endpoint up to this change, sufficiently long oblique disturbances grow at some angles even though collinear ones have no exponential growth.] <ds-sector>

#proof[Use $1\/κ$ and $1\/sqrt(g κ)$ as units of length and time. The dimensionless carrier and gravity are both one. Write $z=κ d$, retain $s=tanh z$, $r=1-s^2$, and define
$ b=(s+z r)/2, quad f=b^2/s, quad E=1+(b r)/(2s), quad
  H=(9-12s^2+13s^4-2s^6)/(8s^3). $
Differentiating $ω^2=k tanh(k z)$ at $k=1$ gives $c=b\/sqrt(s)$ and $2λ=(z r-z^2 s r-f)\/sqrt(s)$. Thus the dispersive zero is
$ t_D=-λ/μ=((s-z r)^2\/4+z^2 s^2 r)/(s b)>0. $
Here $z r<s$ since $s-z r$ vanishes at zero and has derivative $2z s r>0$. Hence $b<s<z$ and $f<z$. Subtracting $ℓ^2=r^2\/(4s)$ from $S\/J$ gives $H$. Multiplication of @ds-response by the positive quantity $(z(1+t)-f)\/J$ leaves
$ F(z)+z H t, quad F(z)=H dot (z-f)-E^2. $
The polynomial $8s^3 H$ exceeds $9-12s^2+11s^4$, a positive quadratic in $s^2$ since its discriminant is negative. Therefore $C$ changes sign before the dispersive zero whenever $F<0$ and $F+z H t_D>0$. The interval
$ -F/(z H)<t<t_D $ <ds-angle>
then has $C>0$ and $D<0$. Shrinking both components of $K$ at this fixed slope meets the size condition in @ds-growth.

It remains to bound three scalar expressions. Here are the rational bounds and the full subdivision rule for reproducing them. Differentiation with respect to $z$ gives
$ b'&=r(1-z s), quad f'=2b b'/s-b^2 r/s^2, \
  H'&=r/8 (13-27/s^4+12/s^2-6s^2), \
  E'&=1/2 (b' r/s-2b r-b r^2/s^2), quad
  F'=H'(z-f)+H(1-f')-2E E'. $
Divide $[1\/2,7\/5]$ at $z_j=1\/2+9j\/40960$ for $j=0,…,4096$. At each endpoint set $v=2z_j$ and form
$ L=sum_(m=0)^24 v^m/(m!), quad U=L+v^25/(25!) 1/(1-v\/26). $
The exponential tail starts at degree 25 and its successive ratios are at most $v\/26$. The function $h(w)=(w-1)\/(w+1)$ increases, so $h(L) lt.eq.slant tanh z_j lt.eq.slant h(U)$. Round the lower value down and the upper value up to multiples of $10^(-14)$.

On each cell use its two endpoints for $z$ and the outer two endpoint bounds for $s$. Add lower and upper endpoints separately. For subtraction reverse the second pair. For multiplication take the least and greatest of the four products. Take positive reciprocals in reverse order and form powers by repeated multiplication. In the order $r,b,f,E,H,t_D,b',f',H',E'$ above, the least lower endpoints over the cells satisfy
$ F'>1/2, quad H dot (z(1+t_D)-f)-E^2>1/100. $
Using the same rule on singleton intervals gives $F(1.362782)<0<F(1.362783)$. Continuity and the first bound give one zero. The second bound proves that @ds-angle is nonempty throughout the asserted range. At the zero itself any sufficiently small positive $t<t_D$ works.]

The proof concerns a continuum of offsets. In a periodic rectangle `waves` fixes $κ=2π "waves"\/L_x$ and the admissible offsets are $(2π j\/L_x,2π l\/L_y)$. Evaluate @ds-growth at these points before choosing the box. For the opening example $L_x=20π$ m and $L_y=100π\/3$ m admit the pair with $j=l=1$.

== What changes under surface tension? <ds-capillary>

Surface tension can make two quite different waves keep pace with the packet. A second harmonic may travel at the phase speed of the carrier, or a long wave at the speed of the group. The first coincidence prevents us from prescribing the bound wave from the carrier. The second prevents us from prescribing the current.

For the bound wave let $Δ=s^2-B(3-s^2)$. The identity $tanh(2κ d)=2s\/(1+s^2)$ gives
$ ω(2κ)^2-4ω^2=-(4g κ s)/(1+s^2) Δ. $
In the notation of #cite(<Djordjevic1977>,supplement:[p. 705, Eqs. (2.9)–(2.10)]) the coefficient of the second exponential in the elevation is $-κ^2(3-s^2)U^2\/(2g Δ)$. Substituting $U=-i J A$ and adding the conjugate gives
$ η=ζ+"Re"(Z+H_2 Z^2), quad H_2=(κ^2 J^2(3-s^2))/(g Δ). $ <ds-surface>
The second harmonic of the kinematic condition at the mean plane reads $2κ tanh(2κ d) P=2ω H_2-2κ^2 J$. Indeed, the quadratic terms $η φ_(z z)-η_x φ_x$ each supply $κ^2 J$ to the sine amplitude. Evaluating the potential on the displaced surface adds the second harmonic of $η φ_z$, with amplitude $ω\/2$. Hence `surface_potential` gives $Q+"Im"(2J Z+(P+ω\/2)Z^2)$.

For the current the sign of $α$ in @ds-current determines the type. The two principal coefficients are positive if $c^2<g d$. They have opposite signs if $c^2>g d$. At equality the longitudinal derivative disappears. On the hyperbolic side the Fourier denominator also vanishes along $q_y^2=-α q_x^2$. On a characteristic a nonzero forcing precludes a stationary periodic solution. If the forcing vanishes, the corresponding Fourier coefficient of $Q$ is undetermined. We exclude every nonzero characteristic difference of retained modes in both cases. This makes @ds-response a well-defined real even multiplier in @ds-energy. Change the box or the retained band if a difference lies on a characteristic. The strict limits exclude $abs(ω(2κ)\/ω-2)<0.05$ and $abs(α)<0.05$ for capillary waves. The right panel of @fig-oblique additionally masks $abs(α+1)<0.05$ because its direction has $q_y=q_x$. The large rates near the grey bands signal sensitivity to detuning. A resonant wave requires its own evolution equation.

=== Two factors in the capillary coefficients <ds-djordjevic-erratum>

The printed equations can be compared without choosing a disturbance angle. One calculation uses conservation of water. A second eliminates the mean potential from the first harmonic. Both retain the normalization of the potential in #cite(<Djordjevic1977>,supplement:[pp. 706–707, Eqs. (2.12)–(2.17)]). Write $W=abs(U)^2=J^2 I$, $D_0=g d-c^2$, $M=2p\/(1+B)+c r$ and $R=(1+B)r$.

#proposition[In the forcing bracket of the printed Eq. (2.12) the transport term is $2\/(1+B)$ in place of $2B\/(1+B)$. In the square bracket for $ν$ in Eq. (2.17) the final term is $g d R^2\/(4c^2)$ in place of $g d R^2\/c^2$.] <ds-two-factors>

#proof[*Transport.* Multiply @ds-current by $g d$ and substitute $I=W\/J^2$. The coefficient of $-W_x$ is
$ g E/J=g κ/J+c ℓ/J=2κ ω/(1+B)+c κ^2 r=κ^2 M. $
Dividing by $κ^2 p$ gives $c r\/p+2\/(1+B)$. The printed extra factor $B$ would suppress the transport by the first harmonic in pure gravity.

For a second check write $L=D_0 ∂_(x x)+g d ∂_(y y)$ and introduce the shifted current $Y$ called $Q$ in the paper,
$ Y=c/κ^2 Q_x+(c M)/D_0 W. $ <ds-shift>
The equation $L Q=-κ^2 M W_x$ gives
$ L Y=-c M W_(x x)+(c M)/D_0 (D_0 W_(x x)+g d W_(y y))
       =(g d c M)/D_0 W_(y y). $
This is precisely the transverse forcing in the printed Eqs. (2.16)–(2.17). Replacing $M$ in the first term by the printed forcing leaves an uncancelled longitudinal derivative unless $B=1$.

*Local nonlinearity.* Collect the terms in the first harmonic of the printed Eq. (2.13) by setting
$ T=(r(9-s^2)+B(3-s^2)(7-s^2))/Δ+8s^2-(3s^2 B)/(1+B). $
After division by $2ω$ the two nonlinear contributions to the frequency in the moving frame are
$ (κ^4)/(4ω) [T-2 r R] W + (κ^2)/(2ω) (2p+c R)Q_x. $ <ds-local>
The current coefficient is $E$, since $κ^2 p\/ω=κ$ and $ℓ\/g=κ^2 R\/(2ω)$. The term subtracted from the local coefficient is $κ^4 r R\/(2ω)=ℓ^2\/(g J)$. Returning to $I$ identifies this subtraction with the local pressure part of $ℓ ζ$ in @ds-level. Its spatial mean is restored when the volume is fixed. This leaves
$ S=(κ^4 J^2)/(4ω) T. $ <ds-uniform>

*Elimination.* Solve @ds-shift for $Q_x=κ^2 Y\/c-κ^2 M W\/D_0$. Substituting in @ds-local gives the coefficient $κ^4(2p+c R)\/(2ω c)$ of $Y$. In units of $κ^4\/(4ω)$ the coefficient of $W$ is
$ T-2r R-2 (2p+c R)M/D_0
  &=T-2/(D_0 (1+B)) [D_0 R^2+(2p+c R)^2] \
  &=T-2/(D_0 (1+B)) [4p^2+4p c R+g d R^2]. $
The first equality uses $M=(2p+c R)\/(1+B)$. The second uses $D_0+c^2=g d$. Extracting $8c^2\/(D_0 (1+B))$ from the subtraction leaves
$ (p/c)^2+p/c R+(g d)/(4c^2) R^2. $
This gives the missing quarter. The level convention can add a spatially constant phase rate to the group equation. It cannot change the coefficient of a nonconstant $W$.]

*Gravity check.* Set $B=0$. Expansion gives $r(9-s^2)+8s^4=9-10s^2+9s^4$. Substitution in @ds-uniform and use of $ω^2=g κ s$ give @ds-gravity. The longitudinal coefficient in potential units becomes
$ ν=(κ^4)/(4ω s^2) [9-10s^2+9s^4-(2s^2)/D_0 (4p^2+4p c r+g d r^2)]. $
This is the coefficient $ν$ in #cite(<Davey1974>,supplement:[p. 107, Eq. (2.25)]). In #cite(<Hasimoto1972>,supplement:[p. 807, Eqs. (4.5)–(4.7)]) the time derivative is multiplied by $1\/i=-i$. Multiplying the entire equation by $-1$ reverses their cubic sign. With their $V=c$, $c_0=p$, $σ=s$ and $h_0=d$, the coefficient after this change is
$ (κ^4)/(2ω) [(4p^2+4p c r+g d r^2)/(c^2-g d)+(9-10s^2+9s^4)/(2s^2)]. $
The denominator $c^2-g d$ is $-D_0$. Putting the two terms over $4ω s^2$ gives exactly the displayed $ν$.

There is a separate normalization to observe in the transverse term. The drift in #cite(<Davey1974>,supplement:[p. 108, Eq. (3.3)]) fixes the multiplier of their shifted current in $Q_x$ as $κ^2\/c$. Their Eq. (2.15) on p. 106 has $κ^2(2p+c r)$ multiplying $Q_x$ and $2i ω$ multiplying the time derivative. Substitution and division by $2ω$ therefore give $κ^4(2p+c r)\/(2ω c)$ for the shifted current in their Eq. (2.24a). The printed $ν_1$ in Eq. (2.25) lacks this division by $2ω$. The longitudinal result is unaffected.

For a disturbance at $K$ the equation for $Y$ gives $hat(Y)=κ_1 K_y^2 hat(W)\/(D_0 K_x^2+g d K_y^2)$ with $κ_1=g d c M\/D_0$. The frequency response in potential units is therefore
$ C(K)/J^2=ν+(ν_1 κ_1 K_y^2)/(D_0 K_x^2+g d K_y^2). $
This is the angular factor in their Eq. (3.8) with the corrected $ν_1$. The positive product in their Eq. (3.9) selects long-wave #emph[stability]. A negative product allows growth subject to the finite offset bound in @ds-oblique.

*Deep water.* At zero tension and infinite depth $s=1$, $ℓ=0$ and $J E\/d=0$. The current and level vanish. Differentiating $sqrt(g κ)$ gives $λ=-ω\/(8κ^2)$ and $μ=ω\/(4κ^2)$, while @ds-gravity gives $S=ω κ^2\/2$. Removing the carrier and group phases leaves the hyperbolic Schrödinger equation studied by #cite(<Vuillon2018>,supplement:[pp. 203–204, Eqs. (2.1)–(2.3)]). Its two dispersive curvatures have opposite signs even after the return current has disappeared.
