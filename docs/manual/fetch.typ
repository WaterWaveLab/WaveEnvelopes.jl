// Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
#import "/WaterWaveDocs/manual.typ": *
= From a wavemaker to a shoal <fetch-shoaling>

A wavemaker prescribes a time record at one end of a flume. The next instrument supplies another record a known distance away. To predict what it sees we must advance in metres, keeping the frequencies fixed. A phase error of a small fraction of a cycle matters even if the total action is right.

Consider a 4 m deep flume. For 40 s the wavemaker repeats the signal
$ η_"in" (t)=0.25(1+0.4 cos(π t\/20)) cos(π t\/2) $ <flume-input>
in metres. The ten carrier cycles have neighbours at nine and eleven cycles. Keep harmonics 7 to 13 so that the waves they generate have room to grow. At 30 m the relative difference of the complex free waves from spatial Zakharov is 0.369% for the cubic equation and 0.174% for fourth-order Dysthe. The three conserved fluxes change by less than one part in $10^14$ in every calculation.

#drawing("shoaling",placement:none,width:100%,caption:[Two flume calculations. On the left the gap is the norm of the free-wave difference divided by the spatial Zakharov norm. Each record includes the carrier phase. On the right the depth decreases linearly over the shaded interval. The amplitude is the group-speed prediction for a single wave. The other two curves show skewness and kurtosis divided by their values at the foot of the slope. The bed is mild but the random waves often exceed the steepness limit. Skewness dips near the top. Kurtosis keeps falling on the flat bed.]) <fig-shoaling>

The left panel of @fig-shoaling measures disagreement between approximations. Only measurements could give their errors in the tank. The right panel asks a different question. How much of the change over a slope can we predict from the local depth alone?

#notation(key:"fetch")

== Which wavenumber reaches the next gauge? <inverse-dispersion>

Each positive frequency carries a different phase to the gauge. A period $P$ supplies frequencies $ω_j=2π j\/P$ in rad/s. The sign convention is $exp(i k_j x-i ω_j t)$. Thus the sign of the linear generator changes when space takes the place of time. The nodes of `surface_nodes` are the times $n P\/N_t$ in seconds for $0 lt.eq.slant n<N_t$. The endpoint belongs to the next record.

For gravity waves `solve_wavenumber` solves
$ ω^2=g k tanh(k d). $ <fetch-root>
At infinite depth $k=ω^2\/g$. For positive finite depth put $u=k d$ and $z=ω^2 d\/g$. The derivative of $u tanh u$ is $tanh u+u(1-tanh^2 u)>0$ for $u>0$. The range extends from zero to infinity, so the root exists and is unique. At $ω=0$ return zero.

#lemma[For $z>0$ set $b=max(z,sqrt(z))$. The positive root lies between $b$ and $2b$.]
#proof[The inequalities $tanh u lt.eq.slant 1$ and $tanh u lt.eq.slant u$ give, at the root, $z lt.eq.slant u$ and $z lt.eq.slant u^2$. Thus $b lt.eq.slant u$. For $b gt.eq.slant 1$ one has $tanh(2b)>1\/2$ and $2b tanh(2b)>b=z$. For $b lt.eq.slant 1$ the second derivative of $tanh u$ is $-2 tanh u(1-tanh^2 u)$, which is nonpositive for $u gt.eq.slant 0$. Concavity on $[0,2]$ gives $tanh(2b) gt.eq.slant b tanh 2>b\/2$, so $2b tanh(2b)>b^2=z$.]

A Newton step subtracts $(u tanh u-z)\/(tanh u+u(1-tanh^2 u))$. Use a negative residual to raise the lower bound to the current point and a positive one to lower the upper bound. Take the midpoint if the next iterate would leave the new bracket. The exact option uses the root at every frequency. The word exact here describes the dispersion law. Evaluation still incurs rounding error.

*Reversing a series.* Write the direct relation as $Ω=ω(κ+q)-ω_0=sum_(j gt.eq.slant 1) f_j q^j$, where $ω_0=ω(κ)$ and $f_1=c>0$. Seek $q=sum_(n gt.eq.slant 1)b_n Ω^n$. In the coefficient of $Ω$ only $c b_1$ occurs, giving $b_1=1\/c$. At degree two $c b_2+f_2 b_1^2=0$, where $f_2=ω''(κ)\/2$. Hence
$ k'(ω_0)=1/c, quad k''(ω_0)=2b_2=-ω''(κ)\/c^3. $ <fetch-curvature>
In general let $U_(j n)$ denote the coefficient of $Ω^n$ in $q^j$. Multiplication of $q^(j-1)$ by $q$ uses only lower degrees when $j gt.eq.slant 2$, giving
$ U_(1 n)=b_n, quad U_(j n)=sum_(l=1)^(n-j+1) U_(j-1,n-l)b_l, quad
 b_n=-1/c sum_(j=2)^n f_j U_(j n) quad (n gt.eq.slant 2). $
This determines every requested order through twenty. In deep water the inverse is already quadratic, as noted in #cite(<Kit2002>,supplement:[p. 203, Eq. (2.8)]).

== Following a narrow band <spatial-dysthe-sec>

At the inlet `coefficients(p, signal; signal=:real)` takes twice the positive-frequency coefficients of a real record. Use `signal=:envelope` for the complex modulation of a carrier. These projections presume free waves. A bound wave in the retained interval cannot be separated by a frequency cut alone. The left panel of @fig-shoaling starts from a prescribed free signal for this reason.

Write $A_j$ for the free amplitudes in metres. The returned Dysthe envelope is $sum_j A_j exp(-i(ω_j -ω_0)t)$ and retains the accumulated spatial phase. The broadband equation returns $sum_j A_j exp(-i ω_j t)$, so multiply the first record by $exp(-i ω_0 t)$ before comparing them. The state for `SpatialDysthe` is $a_j=b A_j$ with $b=sqrt(c)$ in the Hamiltonian form and $b=1$ in the elevation form.

All three uniform flume equations have the form
$ a'_j=(i k_j-δ_j)a_j-i F_j, quad
 F_j=sum_(ω_j+ω_1=ω_2+ω_3) Λ_(j 1 2 3) overline(a_1)a_2 a_3. $ <fetch-system>
A prime on $a_j$ denotes differentiation with respect to fetch. The damping $δ_j$ is in inverse metres. The selection rule comes from multiplying two waves and a conjugate and projecting on $exp(-i ω_j t)$. A single component rotates at $k_j-Λ_(j j j j) abs(a_j)^2$. This explains why `wavenumber` and `frequency` on a spatial problem both return a phase rate in rad/m.

=== The cubic coefficient and its two limits <fetch-kernel>

The frequency increase of a uniform wave must be offset by a decrease of its wavenumber if the wavemaker is to keep the frequency fixed. The linear change is $c δ k$. With $s=tanh(κ d)$ put
$ S=κ^3 (9s^4-10s^2+9)/(8s^3), quad J=g/(2ω_0), quad
 ℓ=J κ^2 (1-s^2), quad E=κ+c ℓ/g. $
Here $S$ is the canonical strength. The elevation frequency shift in @ds-gravity is $J S abs(A)^2$. Solving $c δ k+J S abs(A)^2=0$ yields the positive coupling $f S$ in @fetch-system with $f=J\/(c b^2)$.

Two waves also force a long wave at their difference frequency. For either pairing $l=2,3$ put $m_l=abs(ω_j -ω_l)\/c$ using @fetch-curvature. The vertical dependence of a potential at wavenumber $m$ is proportional to $cosh(m(z+d))$. Its depth integral divided by its surface value is $tanh(m d)\/m$. Replacing the depth in the volume balance by this length gives the finite-depth response of #cite(<Gramstad2011>,supplement:[pp. 415–417, Eqs. (4.1)–(4.12)]) in the induced-flow approximation. We use its local frequency expansion. Define for $m>0$
$ L(m)=cases(g d-c^2 & "at order three", g tanh(m d)\/m-c^2 & "at order four"), quad
 P(m)=-1/2 ((g E^2)/(L(m))+ℓ^2/g). $ <fetch-flow>
Indeed the current in @ds-response for a longitudinal modulation contributes $-J g E^2\/L$ and the pressure contributes $-J ℓ^2\/g$. Each pairing takes half their sum. At zero difference the mean is prescribed, so $P(0)=0$. On deep water the cubic response vanishes. For fourth order the first term of $1\/(g\/m-c^2)=m\/g+O(m^2)$ gives $P(m)=-κ^2 m\/2$. A finite band with $L lt.eq.slant 0$ reaches the spurious pole of the group-speed approximation and must be narrowed.

With `order=3` the strength is $f[S+P(m_2)+P(m_3)]$. At nonzero differences the long-group limit of the expression in brackets is $R=S-g E^2\/(g d-c^2)-ℓ^2\/g$. At two zero differences the strength is $f S$. Replacing both by $f R$ would give an incorrect phase even for a uniform train.

=== What the fourth order changes <fetch-gauge>

An increase of frequency changes both the wave strength and the conversion between surface amplitude and action. The elevation equation of #cite(<Kit2002>,supplement:[pp. 203–204, Eqs. (2.9)–(2.12)]) uses the time direction of #cite(<Lo1985>,supplement:[pp. 397–398, Eqs. (2.1)–(2.6)]). In deep water their scaled time increases with $2x-t$ at unit carrier and gravity. The derivative terms in that coordinate are $8 abs(u)^2 u_τ+2u^2 overline(u_τ)$, apart from the common steepness factor. A positive frequency offset thus differentiates to $+i Ω$ and its conjugate to $-i Ω$.

The gauge of #cite(<Fedele2012d>,supplement:[p. 841, Eqs. (6)–(10)]) changes the phase while preserving the modulus. In the notation of their Eq. (7), a phase with derivative $k abs(u)^2$ adds $2a k$ to each derivative coefficient, where $a$ multiplies the dispersive term. Choosing $2a k=-2$ removes the derivative on the conjugate and leaves $8-2=6$ on the other derivative. The quintic term of their Eq. (8) has two powers of steepness beyond the cubic. We retain only the first correction. The Hamiltonian input and output are in this gauge, with no extra phase inversion. The two choices of `form` therefore require care when comparing phases.

For clarity we give the finite-depth continuation used here. Write $Ω_j=ω_j -ω_0$, $u=(Ω_j+Ω_1)\/2=(Ω_2+Ω_3)\/2$ and take $X_l=S$ when $m_l=0$, $X_l=R$ otherwise. In this paragraph primes on $X$ and $c$ denote derivatives with respect to $κ$ at fixed depth. The derivative of $g X\/(2ω_0 c)$ with respect to $ω_0$, divided by the fixed amplitude scale $b^2$, is
$ D_h (X)=f [X'/c-X(1/ω_0+c'/c^2)]. $ <fetch-slope>
The first term uses $dif κ\/dif ω_0=1\/c$. Differentiating $1\/(ω_0 c)$ supplies the other two terms.

For the elevation correction we use the logarithmic derivative of $ω_0\/c$, twice that of the elevation per unit flux amplitude. Indeed $A_j$ per unit flux amplitude scales as $sqrt(ω_j\/c_j)$, as derived in @spatial-zakharov-sec. The ratio of the four amplitude factors in the equation for $A_j$ adds a relative term
$ 1/2 (1/ω_0-c'/c^2)(Ω_j-Ω_1-Ω_2-Ω_3) = -(1/ω_0-c'/c^2)Ω_1. $
The diagonal derivative must stay $D_h$ when all offsets are equal. We therefore add the compensating term proportional to $u$. In full, use
$ V_l &= cases(0 & "Hamiltonian", f X_l (1\/ω_0-c'\/c^2) & "elevation"), quad D_l=D_h (X_l)+V_l, \
 Λ_(j 1 2 3)&=f [S+P(m_2)+P(m_3)]+1/2 (D_2+D_3)u-1/2 (V_2+V_3)Ω_1. $ <fetch-dysthe>
This choice expands the two pairings symmetrically and retains their distinct periodic means. It is a finite-depth model. The deep-water papers do not specify this continuation. In units $κ=g=1$ one has $ω_0=1$, $c=1\/2$, $c'=-1\/4$, $S=R=1$ and $S'=3$. Thus $b^2 D_h=6$ and the elevation correction is $2$. This recovers the coefficients just derived. At order three both $D_l$ and $V_l$ are set to zero.

== Following a broad band <spatial-zakharov-sec>

A single group speed can be a poor approximation across a broad band. In `SpatialZakharov` each positive frequency has its own root $k_j$ of @fetch-root and speed $c_j=ω'(k_j)$. Start with the transport equation of #cite(<Kit2002>,supplement:[p. 202, Eqs. (2.2)–(2.3)]). Absorb the frequency cell and Fourier normalization into a discrete complex wave amplitude $b_j$. The real elevation of that component is $sqrt(ω_j\/(2g)) b_j exp(-i ω_j t)$ plus its conjugate, with the spatial phase in $b_j$. Consequently $A_j=sqrt(2ω_j\/g)b_j$.

The transport term for the slow amplitude is $i c_j ∂_x (e^(-i k_j x)b_j)$. Differentiating this product brings down $-i k_j$. In the full phase convention the equation is $i c_j (∂_x-i k_j)b_j=sum T overline(b_1)b_2 b_3$. Put
$ a_j=sqrt(c_j)b_j=sqrt((g c_j)/(2ω_j)) A_j. $
The left side now has the factor $sqrt(c_j)$, and each $b$ on the right introduces an inverse square root of its speed. Dividing by the remaining factor on the left gives @fetch-system with
$ Λ_(j 1 2 3)=T_"sym"/sqrt(c_j c_1 c_2 c_3). $ <fetch-zakharov>

*Which strength?* The frequency relation $ω_j+ω_1=ω_2+ω_3$ generally leaves a mismatch $k_j+k_1-k_2-k_3$. The temporal strength of #cite(<Krasitskii1994>,supplement:[pp. 7–8 and 11, Eqs. (2.18), (2.23) and (3.25)]) is derived under wavenumber matching. Continuing it away from that constraint is a modelling decision. We keep the four linear roots and average the four choices of distinguished argument,
$ T_"sym"=1/4 [T(j,1,2,3)+T(1,j,2,3)+T(2,3,j,1)+T(3,2,j,1)]. $ <fetch-symmetry>
Each $T$ sums the three ways to divide the signed waves into two pairs. Swapping its last two waves only permutes two of these divisions. Exchanging the first pair in @fetch-symmetry thus permutes the first two terms and leaves the last two unchanged. Exchanging the last pair does the reverse. Interchanging the pairs swaps the two halves of the sum. On a matched quartet the four expressions agree. This prescription preserves the symmetries away from matching, without claiming uniqueness or exact forced dynamics at large mismatch.

=== Three fluxes from one sum <fetch-invariants>

Flux conservation supplies a demanding numerical comparison because the three weights are different. It cannot by itself establish the physical accuracy of a propagation law.

#theorem[In the absence of damping, the Hamiltonian form in @fetch-dysthe and the spatial strength in @fetch-zakharov preserve
$ N=sum_j abs(a_j)^2, quad M=sum_j ω_j abs(a_j)^2, quad
 cal(H)=sum_j k_j abs(a_j)^2-1/2 "Re" sum_j overline(a_j)F_j. $ <fetch-balances>
The returned period averages are `action_flux`, `momentum_flux` and `energy_flux`. The last denotes the spatial Hamiltonian with positive linear part.]

#proof[For @fetch-zakharov the denominator is symmetric in all four waves and the numerator has the pair symmetries proved above. For @fetch-dysthe with $V_l=0$, exchanging the incoming pair exchanges the two absolute differences. Exchanging the outgoing pair does the same because $ω_1-ω_2=ω_3-ω_j$ and $ω_1-ω_3=ω_2-ω_j$. Interchanging pairs preserves the unordered differences by these same identities. The mean offset $u$ is common to both pairs. Hence both real kernels have the required symmetries, even when one difference vanishes.

Write $Z=sum Λ_(j 1 2 3) overline(a_j a_1)a_2 a_3$ over the matched quartets. Interchanging the pairs sends $Z$ to its conjugate and preserves the sum, so $Z$ is real. Differentiation with respect to $overline(a_j)$ gives two equal contributions, one from each conjugate position. Thus $∂Z\/∂overline(a_j)=2 F_j$, and @fetch-system gives $a'_j=i ∂cal(H)\/∂overline(a_j)$. The derivative of the Hamiltonian is twice the real part of $-i sum_j abs(a'_j)^2$, hence zero.

For a real weight $w_j$ the derivative of $sum_j w_j abs(a_j)^2$ is twice the imaginary part of $sum_j w_j overline(a_j) F_j$. Exchanging the two conjugate indices replaces $w_j$ by $(w_j+w_1)\/2$ in this sum. Conjugation and exchange of the two pairs replace that average by $(w_2+w_3)\/2$. For $w_j=1$ both averages are one. For $w_j=ω_j$ they agree by frequency matching. Each sum equals its conjugate and the two derivatives vanish.]

An extra $-V_l Ω_1$ contribution distinguishes the conjugate leg in the elevation form. The argument for the Hamiltonian no longer applies. To see why the action survives, separate the constant $V(R)$ contribution and the zero-difference correction. The former contributes $A^2 overline(i ∂_t A)$ to the cubic up to a real factor. Its pairing with $overline(A)$ has imaginary part proportional to $abs(A)^2 ∂_t abs(A)^2$, a periodic derivative. Each zero difference forces the remaining pair to coincide. Its product with $overline(a_j)$ is then a real multiple of $abs(a_j)^2 abs(a_1)^2$. Neither part changes $N$.

The period averages use the units of the state in each model. In spatial Zakharov, $N$ includes the full factor $g c_j\/(2ω_j)$. Hamiltonian `SpatialDysthe` stores $a_j=sqrt(c) A_j$ and weights every $abs(A_j)^2$ by the same carrier group speed $c$. The elevation form stores $a_j=A_j$, so its `action_flux` is the mean squared elevation envelope in m². Compare changes relative to each model's own inlet.

For either form of `SpatialDysthe`, `order=3` defaults to the quadratic inverse dispersion given by @fetch-curvature. The fourth-order default solves @fetch-root at each frequency. For @flume-input, increasing the symmetric band from seven to eleven harmonics changes each final free-wave gap by less than $0.000001$ percentage points. Neither that agreement nor the small flux drifts measure uncertainty in the physical model.

=== Which frequencies grow down the flume? <fetch-sidebands>

The spatial rate concerns metres of travel. Apply the two-neighbour calculation of #cite(<Trulsen1997>,supplement:[p. 363, Eqs. (2.21)–(2.24)]) to @fetch-system with no damping. Use the indices $0,+,-$ for the frequencies $ω,ω+Ω,ω-Ω$ with $0<Ω<ω$. Let $W=abs(a_0)^2$ and remove the common phase rate $q=k_0-Λ_(0 0 0 0) W$. Choose the remaining carrier real. In the equation for neighbour $j$ the perturbed wave can occupy either unconjugated position, giving $2Λ_(j 0 j 0)W$. It can also occur in the conjugate position at the opposite frequency, giving $Λ_(j,-j,0,0) W$. Put
$ d_j=k_j-q-2Λ_(j 0 j 0) W, quad h_j=Λ_(j,-j,0,0) W, quad D=(d_+ + d_-)/2. $
The derivative of the upper perturbation and the conjugate lower one is given by $i$ times the matrix with rows $(d_+,-h_+)$ and $(h_-,-d_-)$. Removing half its trace changes only a phase. The remaining real matrix squares to $(D^2-h_+ h_-)$ times the identity. Multiplication by $i$ reverses this sign on squaring, so `sideband_growth` returns
$ g_x=sqrt(max(0,h_+ h_- - D^2)) $ <fetch-rate>
in inverse metres. Keeping both factors matters in the elevation form because its conjugate position has a different weight.

== Why the amplitude changes over a slope <shoaling-sec>

A shoaling packet carries the same action through sections at which the water transports the action at different speeds. The surface can therefore grow or shrink over a rising bed. In the slow-depth approximation of #cite(<Djordjevic1978>,supplement:[pp. 953–954, Eqs. (2.14)–(2.20)]) the carrier frequency is fixed and the local wavenumber solves @fetch-root with $d=d(x)$. At a fixed frequency the mean action flux of a single wave is proportional to $c(x) abs(A)^2$. Conservation implies $∂_x abs(A)^2=-(c_x\/c) abs(A)^2$. The real amplitude term in the equation for $A$ is thus $-c_x A\/(2c)$.

#proposition[For every smooth admissible bed the undamped equation for $B(x,t)=sqrt(c(x)) A(x,t)$ conserves both the action flux and the momentum flux,
$ N=sum_j abs(B_j)^2, quad M=sum_j ω_j abs(B_j)^2. $ <fetch-shoal-fluxes>
For one wave,
$ abs(A(x_1))/abs(A(x_0))=sqrt(c(x_0)/c(x_1)). $ <fetch-green>]

#proof[The product rule gives $B_x=sqrt(c)(A_x+c_x A\/(2c))$, so the geometric amplitude term cancels. The remaining equation is @fetch-system for $B_j$ with real $k_j (x)$, local $b=sqrt(c(x))$ and $δ_j=0$. At fixed $x$ the kernel still has pair symmetry. Hence
$ N'=2 "Re" sum_j overline(B_j) [i k_j (x) B_j-i F_j (B,x)]=0 $
because the first sum within the real part is imaginary and the second is $-i$ times the real quartic sum. The frequencies stay fixed along the flume. For $M'$ each summand gains the weight $ω_j$. The linear part is still purely imaginary before taking the real part. In the quartic sum the two conjugate positions give the average $(ω_j+ω_1)\/2$ as in @fetch-invariants. Exchanging the two pairs gives $(ω_2+ω_3)\/2$, the same number by frequency matching. The weighted sum is therefore real and $M'=0$.

Neither derivative involves a derivative of the kernel. The spatial Hamiltonian can vary through its explicit dependence on depth. With a single occupied frequency the matching rule generates no others. Constancy of $abs(B)$ then gives @fetch-green.]

The small-depth expansion $tanh(k d) tilde.op k d$ gives $c tilde.op sqrt(g d)$. The formal limiting amplitude ratio is $(d(x_0)\/d(x_1))^(1\/4)$, Green's law. Extrapolating a narrow-band equation into very shallow water would be unsafe. At intermediate depth $c$ can first increase as the bed rises. On the ramp in @fig-shoaling this reduces the single-wave amplitude to 0.913 of its inlet value.

The call `bathymetry(p,x)` returns positive depth, `local_wavenumber(p,x)` returns $κ(x)$ and `shoaling_factor(p,x₀,x₁)` evaluates @fetch-green. Use `coefficients(p, A; x=x0, signal=:envelope)` at the inlet and `envelope(p, a; x=x1)` after advancing from `x0` to `x1`. Omitting the station applies the group speed at the origin. At each stage the strict choice rejects $κ d<0.5$ or $abs(d')\/(κ d)>0.1$. The slope is estimated by a centred difference. Limit `max_step` so the stages sample the shortest bed feature. The cubic choice uses the local quadratic dispersion of #cite(<Zeng2012>,supplement:[p. 633, Eqs. (7)–(14)]). Fourth order evaluates the local inverse exactly and uses @fetch-dysthe. This extension ignores reflection and independent free long waves. In either case the linear generator can be split as $i k_j (0)+i[k_j (x)-k_j (0)]$. Integrating the first part exactly and evaluating the second with the nonlinear terms at the same stage preserves the local phase gradient.

*Preserving the norm in a finite step.* The chord construction of #cite(<Ketcheson2019>,supplement:[pp. 2853–2854, Eqs. (2.1)–(2.4)]) has a particularly simple interpretation here. Let $v$ be the trial increment of the vector of flux amplitudes $B$. A corrected step $B+θ v$ changes its squared norm by
$ 2θ "Re" sum_j overline(B_j)v_j + θ^2 sum_j abs(v_j)^2. $
For $v≠0$ division by $θ$ gives the nontrivial root $θ=-2 "Re"(sum_j overline(B_j)v_j)\/(sum_j abs(v_j)^2)$ when the numerator is nonzero. An accurate step selects the root near one and advances the fetch by $θ$ times the trial distance. A zero increment leaves the norm unchanged. A nonzero increment exactly orthogonal to $B$ in the real inner product admits only the zero step. It cannot serve as a finite norm-preserving chord. The default variable-bed choice `Relaxation(LawsonVerner(8))` solves the scalar norm equation to rounding accuracy and adjusts the last step to reach the gauge. This scalar correction enforces $N$ alone. Enforcing $M$ would weight each term in both sums by $ω_j$ and generally give a different $θ$. The call `conserved_quantities(p, a; x=x1)` returns only `action_flux`. The stored $B_j$ already include the local scale. Damping changes the physical flux and disables the correction.

== A surface statistic remembers the slope <shoaling-limits>

A large crest depends on how the free wave, the bound second harmonic and the slower displacement of the water surface meet. A gauge records their sum. In the narrow-band calculation put $Z=A exp(-i ω_0 t)$ and reconstruct
$ η=ζ+"Re"(Z+(κ(3-s^2))/(4s^3) Z^2), quad hat(ζ)(0)=0. $ <fetch-surface>
For each nonzero difference frequency $Ω$, let $m=abs(Ω)\/c$. The two level conventions are
$ hat(ζ)(Ω)=-J (χ ℓ/g+(c E)/(L(m))) hat(abs(A)^2)(Ω). $ <fetch-level>
For the deep fourth-order limit take $L=g\/m$. The induced current is $-J g E\/L$ times the intensity component. Multiplication by $c\/g$ in @ds-level gives the second term. The local quadratic pressure in that same balance supplies the first. The choice `level=:zeng` sets $χ=0$ as in #cite(<Zeng2012>,supplement:[p. 633, Eqs. (15)–(16)]). The choice `level=:bernoulli` sets $χ=1$. These are the defaults at orders three and four respectively. They differ by a multiple of $abs(A)^2-⟨abs(A)^2⟩$, so a single wave cannot distinguish them.

*Which harmonics reach the gauge?* The spatial equations of #cite(<Shemer2008a>,supplement:[p. 933, Eqs. (11)–(16)]) use a narrow band. Their last two equations add a bound second harmonic proportional to the square of the envelope. For `SpatialZakharov` we use the broadband pair response of @bound-pair.

At a fixed station take two free waves with $i gt.eq.slant j$. For a sum choose $ε=1$ and $U_j=A_j$. For a difference choose $ε=-1$ and $U_j=overline(A_j)$. The signed waves in @push are $(k_i,ω_i)$ and $(ε k_j,ε ω_j)$, giving $q=k_i+ε k_j$ and $ν=ω_i+ε ω_j$. Their positive or conjugate exponential coefficients are $A_i\/2$ and $U_j\/2$. Substitution into @response and addition of the conjugate give, for distinct indices, the elevation
$ "Re"[(g(G_q Y-ν X))/(2(g G_q-ν^2)) A_i U_j exp(-i ν t)]. $ <fetch-bound-pair>
The spatial phases are already in the amplitudes. For a wave paired with itself the sum has only one product in place of two, so its coefficient is half as large. The difference then has $q=0$ and contributes no elevation because the mean level is fixed.

*From depth ten to one.* In each time record centre $η$ and divide by its root mean square after centring. Let $γ$ and $K$ denote the means of the third and fourth powers of this standardized elevation. Ordinary kurtosis has Gaussian value three. Average each statistic over the records, giving every realization equal weight.

For the ramp of #cite(<Zeng2012>,supplement:[pp. 634–635, Eq. (18) and Figs. 2, 6 and 7)]) use $g=ω_0=1$, depth 10 before $x=0$, depth $10-9x\/200$ up to $x=200$, then depth 1. Start at $x=-300$ with 159 carrier periods and 301 harmonics. The moduli are proportional to $exp(-Ω_j^2\/(4×0.05^2))$ with independent uniform phases and envelope root mean square 0.1. The right panel of @fig-shoaling uses 64 records, the cubic evolution and $χ=0$. Its amplitude curve is for a single wave, independent of the random groups. The published calculation used 3000 records and a duration of 1000 in the scaled time.

A mild bed need not carry gentle waves. For the comparison at root mean square 0.1 we suspend the steepness limit. Measure the maximum modulus of the sum of the free waves weighted by their local wavenumbers at the inlet and at every plotted station. By the foot of the ramp 42 of the 64 records have exceeded 0.35. Over the whole interval 63 exceed it and the largest sampled value is 0.716. Repeat with the same phases, root mean square 0.04 and the strict limits in force. The sampled maximum is now 0.218. The table gives both series.

#align(center,table(columns:6,align:right,
  table.header([Scaled fetch],[0],[150],[200],[250],[600]),
  [Skewness at 0.10],[0.342],[0.237],[0.189],[0.205],[0.211],
  [Kurtosis at 0.10],[5.471],[4.439],[3.498],[2.815],[2.533],
  [Skewness at 0.04],[0.109],[0.089],[0.084],[0.085],[0.088],
  [Kurtosis at 0.04],[4.158],[3.987],[3.770],[3.467],[2.739],
))

In both series the skewness dips near the end of the slope and then recovers. The kurtosis decreases farther into the shallow region, as for the published curve with $κ d≈1.2$ downstream. In the larger-amplitude series at 61 stations, halving the step from 1 to 0.5 changes the moments by less than $1.1×10^(-6)$. Widening the band from 257 to 301 harmonics with common phases changes skewness by up to 0.020 and kurtosis by up to 0.167. The step error alone would seriously understate the uncertainty.

*Across a steep bar.* The slowly varying approximation can fail on the scale of a single group. A useful comparison is run 3 of #cite(<Trulsen2019>,supplement:[pp. R2-3–R2-8, Eq. (2.1), Table 1 and Figs. 2–5)]). The bed rises from 0.53 m to 0.11 m in 1.6 m, remains level for 1.6 m and descends symmetrically. Use the published spectrum with peak period 1.1 s and peak enhancement 3.3. The significant height of 2.5 cm on the deep side is an average over the gauges in front of the shoal, excluding the slope edges. We adopt this average as the inlet height at $x=-10.78$ m. It is not a measurement at that station. Retain harmonics 44 to 84 over 64 peak periods with independent uniform phases and fixed moduli. Both ensembles use fixed steps without relaxation so that each interval ends at its gauge. For the bar the maximum step is 0.05 m. The two orders and the two surface reconstructions use the same 2048 phase sets.

#figure(table(columns:5,align:(left,right,right,right,right),inset:(x:6pt,y:4pt),
  table.header([Order and level],[$γ$ at 0 m],[$γ$ at 2.2 m],[$K$ at 0 m],[$K$ at 2.2 m]),
  [Cubic, potential],[0.0529],[0.0607],[2.965],[3.094],
  [Cubic, full pressure],[0.0497],[−0.0087],[2.965],[3.090],
  [Fourth, potential],[0.0496],[0.0489],[2.962],[3.089],
  [Fourth, full pressure],[0.0464],[−0.0203],[2.961],[3.087],
),caption:[Surface moments at the foot of the slope and 0.6 m onto the bar. Each pair of rows uses identical evolved waves. Only the reconstruction changes. The steep bed lies outside the mild-slope regime.]) <tab-fetch-bar>

The small cubic increase with $χ=0$ in @tab-fetch-bar is $0.00787±0.00275$ for skewness and $0.12869±0.00451$ for kurtosis. Each uncertainty is one standard error of the paired differences. Keeping 49 harmonics gives $0.00614±0.00265$ and $0.13281±0.00469$. With the full pressure term the sign of the skewness change reverses. The term shifts the surface down precisely where the intensity is largest.

The laboratory peaks read from Figs. 4 and 5 of #cite(<Trulsen2019>) are about 0.8 and 4.2. The surface curves for a significant height of 2.5 cm in #cite(<Lawrence2021b>,supplement:[p. 046601-8, Fig. 8]) reach roughly 0.7 and 3.8 in higher-order simulations. The latter curves concern surface elevation, distinct from the horizontal velocities shown alongside them. These are approximate graphical maxima. The table samples fixed stations.

The ratio $abs(d')\/(κ d)$ exceeds 0.1 on this bar. The strict limits were deliberately suspended for this comparison. The local second harmonic in @fetch-surface is constrained to twice the carrier phase, and @fetch-level ties every long component to the instantaneous intensity. Neither field can propagate independently after the sudden change of depth. The retained narrow spectrum also omits the high-frequency tail. These restrictions remove ways in which crests and slow displacements can come into phase over the bar. The comparison does not isolate the contribution of each omitted motion. It shows why a precise action balance is insufficient evidence for extreme-wave statistics.
