// Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
#import "/WaterWaveDocs/manual.typ": *
= Will the disturbance grow? <first>

Make a wave of amplitude one. Add a cosine a hundred times smaller, so the initial envelope is $ψ(x,0)=1+0.01 cos x$. Where the modulation peaks, the amplitude will more than double. Yet the mean squared modulus, called the action, stays constant in the exact equation and changes only by numerical error. How can this happen?

== A wave on a circle <circle>

Use the focusing cubic Schrödinger equation in a moving frame, derived for deep-water wave trains in #cite(<Zakharov1968>,supplement:[pp. 192–193, Eqs. (2.9) and (2.11)]),
$ i ψ_t = -1/2 ψ_(x x) - abs(ψ)^2 ψ, quad 0 ⩽ x < 2π. $ <cubic>
The uniform initial field $ψ(x,0)=1$ would give $ψ=e^(i t)$. The cosine places a coefficient of $0.005$ on each of the waves $+1$ and $-1$. The cubic product mixes them with the uniform wave. These neighbours, called sidebands, can then draw action from it by the modulational instability of #cite(<Benjamin1967a>,supplement:[pp. 417–430]).

Install the library once with the commands on the #link("https://waterwavelab.org/docs/WaveEnvelopes/")[opening page], start Julia with #box[`julia --project=@envelopes`], and run the program below. Each program here starts afresh. Arrays in Julia start at one, so entry `j` of the saved grid `0:0.05:8` lies at time `(j - 1) * 0.05`, written `(j-1)/20`.

#example("first")

The printed rates are linear growth rates for modulation wavenumbers $K=1$ and $K=3$. Only $K=1$ is present initially. A rate $g_s>0$ means a factor $exp(g_s t)$ in a growing component of an infinitesimal perturbation. The maximum of the whole field need not follow that exponential. The unperturbed part alone starts with amplitude one. A real cosine also excites a decaying component. Later, the sidebands are large enough to change the wave from which they draw action.

*Can three waves make this peak?* The initial action is $Q=1+2(0.005)^2=1.00005$. For $n$ nonzero Fourier coefficients the Cauchy–Schwarz inequality gives $abs(ψ)^2 ⩽ n Q$. Three waves could reach at most $sqrt(3Q)≈1.732$. The observed peak of #number("height") needs at least eight modes. The cubic interaction has populated new waves.

The call #name("coefficients") samples the function on the periodic grid and returns its Fourier coefficients. The time integrator #name("evolve!") overwrites this vector. The requested snapshots in `run.samples` are independent of the final vector. The call #name("envelope") reconstructs each complex field before the maximum is taken.

*Try a shorter disturbance.* Change `cos(x)` to `cos(3x)`. The new neighbours lie outside the growing band. Even their harmonics miss it. In exact arithmetic, products of waves whose indices are divisible by three keep indices divisible by three after grid truncation. Rounding error can seed other waves on a long run.

== One equation for two models <model>

Write $ℓ>0$ for the period and $k=2π j/ℓ$ for the angular wavenumber of an integer wave $j$. The Fourier multiplier $S$ acts on this wave by the real number
$ s(k) = cases(abs(k)^(-β\/4) quad & k≠0, 1 & k=0 " and " β=0, 0 & k=0 " and " β≠0). $
We write $ω(k)=c abs(k)^α$, with $α>0$ and $β,c,λ$ real. In the absence of sources the equation is
$ i ψ_t=ω(-i ∂_x)ψ+λ S(abs(φ)^2 φ), quad φ=S ψ. $ <model-eq>
Thus $ω(-i ∂_x)$ multiplies each Fourier coefficient by $ω(k)$. All four factors of $s$ matter, three on the way into the product and one on the way out. For $β≠0$ the mean contributes nothing to the product and receives nothing from it. This convention also gives a finite problem when the power is singular at zero.

#table(columns:(2.3fr,1fr,1fr,1fr,1fr),align:(left,center,center,center,center),
 table.header([*Constructor*],[$α$],[$β$],[$c$],[$λ$]),
 [#name("CubicSchroedinger")],[$2$],[$0$],[$1\/2$],[$-1$],
 [#name("MajdaMcLaughlinTabak")],[$1\/2$],[$1$],[$1$],[$1$])

These are the default coefficients. You give an odd number of points, at least three. The period is $2π$ unless `length` says otherwise, and its number type sets the precision. Use `dispersion` for $c$ in the first constructor. The second, abbreviated MMT below, recovers @cubic at $α=2$, $β=0$, $c=1\/2$ and $λ=-1$. The exponent convention follows #cite(<Majda1997>,supplement:[p. 11, Eqs. (2.1)–(2.3)]). In #cite(<Zakharov2001>,supplement:[pp. 575–576, Eqs. (2.1)–(2.5)]) and #cite(<Zakharov2004>,supplement:[pp. 5–6, Eqs. (2.1)–(2.7)]) the exponent called $β$ is the negative of ours. In those papers $c=1$.

*Units.* In model length, time and amplitude units $L,T,U$, the dimensions of $c$ are $L^α/T$. Each $s$ carries $L^(β/4)$. Equating the dimensions of the cubic term and the time derivative gives $[λ]=L^(-β)/(T U^2)$. Changing the length unit while retaining both coefficients will generally change the problem. Most examples use dimensionless coordinates. The physical conversion is in @water.

== The carrier <carrier>

Take $ψ=A e^(i(q x-Ω t))$ with $q$ an allowed wavenumber. A constant phase rotation lets us take $A$ real and nonnegative because every term acquires the same phase. The filtered amplitude is $s_0 A$, where $s_0=s(q)$. The product keeps the carrier phase and the last application of $S$ supplies the fourth multiplier. Dividing by the nonzero amplitude gives
$ Ω=ω(q)+λ s_0^4 A^2. $ <frequency>
The call #name("frequency") returns the linear limit at $A=0$ or $λ=0$. Otherwise it forms $(s_0 (s_0 A))^2$, so a large $s_0$ does not overflow before meeting a small $A$.

== Why two neighbours have to be tested together <pair>

Write $ψ=e^(i(q x-Ω t))(A+u)$ with
$ u=u_+ e^(i K x)+u_- e^(-i K x), quad K>0. $
For the moment consider one pair of sidebands $q±K$ inside the retained band. Put $s_±=s(q±K)$ and $w=s_+ u_+ e^(i K x)+s_- u_- e^(-i K x)$. Filtering the whole wave gives $φ=e^(i(q x-Ω t))(b+w)$ with $b=s_0 A$. Since $b$ is real,
$ (b+w)^2 (b+overline(w))=b^3+2b^2 w+b^2 overline(w)
  + b w^2 + 2b abs(w)^2 + abs(w)^2 w. $
The last three terms contain at least two small factors. In the linear terms the conjugation sends the lower neighbour to the upper one and conversely. No other pair of waves couples to $q±K$ at first order. The outer filter multiplies the two coefficients by $s_+$ and $s_-$ respectively.

Write a dot for the time derivative. The time derivative on the left gives $Ω(A+u)+i u_t$ after removal of the common phase. Cancel the constant term by @frequency and move $Ω u$ to the right. Thus
$ i dot(u)_±=D_± u_± + B overline(u_∓), \
  D_±=ω(q±K)-Ω+2λ s_0^2 s_±^2 A^2, quad B=λ s_0^2 s_+ s_- A^2. $ <neighbours>
Conjugating the lower equation changes the sign of $i$. With $v=(u_+, overline(u_-))^⊤$ this gives
$ i dot(v)=mat(D_+,B;-B,-D_-)v=(d I+C)v, quad
  C=mat(D,B;-B,-D), $ <matrix>
where $d=(D_+-D_-)/2$ and $D=(D_++D_-)/2$.

#proposition[An exponentially growing direction exists exactly when $abs(B)>abs(D)$. Its growth rate is
$ g_s=sqrt(B^2-D^2). $ <growth>
Otherwise the exponential growth rate is zero.] <criterion>
#proof[Set $v=e^(-i d t)y$. This phase has unit modulus and leaves $i dot(y)=C y$. Multiplication gives $C^2=(D-B)(D+B)I$. If $B^2>D^2$, the two eigenvalues of $-i C$ are $±g_s$, since its trace vanishes. The corresponding components grow and decay exponentially. When $B^2<D^2$ the two distinct eigenvalues are imaginary and both components stay bounded. At equality $C^2=0$, so $y(t)=(I-i t C)y(0)$. This can grow linearly unless $C y(0)=0$.]

In particular an initial vector entirely in the decaying direction will not grow in the linear experiment. The boundary case $abs(B)=abs(D)$, where linear growth remains possible, explains why a zero return from #name("sideband_growth") means only that no positive exponential rate was found.

== Which pairs can grow? <band>

On the grid of $N=2J+1$ points require $q,K$ to be integer multiples of $2π/ℓ$ and $abs(q)+K ⩽ 2π J/ℓ$. Every perturbation decomposes into the carrier itself, complete pairs and possibly unpaired waves near the ends. At first order, if either $q+K$ or $q-K$ falls outside the retained band, that missing neighbour is dropped by the grid truncation. The remaining equation then has only a real diagonal frequency and gives no exponential growth. A carrier perturbation varies $A$ or the initial phase in @frequency and grows at most linearly in the rotating frame. Thus a uniform wave has an exponential instability on this grid exactly when some complete pair passes @criterion.

For $λ=0$ or $A=0$ the coupling vanishes. The same holds for $β≠0$ when the carrier or either neighbour is the mean. In particular a spatially constant background cannot grow sidebands with the default MMT filter. The moving carrier $q=4$, $A=0.4$ has $Ω=2.04$ and an unstable pair at $K=1$. For weak waves the curvature criterion $λ ω''(q)<0$ of #cite(<Lighthill1965>,supplement:[pp. 275–276]) explains why the sign $λ=+1$ permits growth on this concave dispersion curve.

At finite amplitude the filter matters too. For $q≠0$ put $r=K\/q$ and $b=λ A^2 abs(q)^(-β)$. Expanding the two powers $abs(1±r)^α$ and the weights $abs(1±r)^(-β\/4)$ in @neighbours gives
$ D-B=(c abs(q)^α α(α-1)/2 + b β(β+1)/4) r^2 + O(r^4). $
The odd powers cancel between neighbours. With the default MMT coefficients and $q=4$ the coefficient of $r^2$ is $-1\/4+A^2\/8$. It is $-0.23$ for $A=0.4$ and $+0.25$ for $A=2$. Since $D+B$ tends to $2b>0$ in both cases, only the weaker train is unstable for all sufficiently small nonzero separations. The period still decides which separations occur.

*Quadratic dispersion.* For $α=2$ and $β=0$ the weights are one, $d=2c q K$, $B=λ A^2$ and $D=c K^2+λ A^2$. Thus
$ B^2-D^2=-c K^2 (c K^2+2λ A^2). $ <quadratic>
For $A>0$ this is positive exactly when $c λ<0$ and $0<K^2< (-2λ A^2)/c$. If $c=0$ there is no exponential growth. For the defaults of @cubic,
$ g_s=K sqrt(A^2-K^2/4), quad 0<K<2A. $ <nls>
Completing the square gives $g_s^2=A^4-(K^2/2-A^2)^2$. The continuous maximum $A^2$ occurs at $K=sqrt(2)A$. Only $K=1$ is strictly inside the band for $A=1$ on the $2π$-periodic interval of @circle. The limit for a deep-water train is derived in @physical-rate.

*Choosing the box.* At $q=0$ and $A=1$ no growing wave fits a period $ℓ ⩽ π$. Increasing the point count alone cannot help. To sample the curve densely, increase the period and the point count together. The call for the rate accepts continuous arguments even when the given pair does not fit. At a near cancellation it evaluates the two factors $D-B$ and $D+B$ with more digits. See @small-rate for the calculation. An unresolved cancellation at its precision limit returns zero. Use an analytic threshold when a decision depends on exact equality.

== How can we measure the rate? <measured>

Estimate the linear evolution matrix of the pair over one unit of time from two runs, perturbing first the upper wave and then the lower by a real $δ$. Divide out the carrier phase using its measured coefficient, remove the same phase from _both_ neighbours before conjugating the lower, and divide by $δ$ to get the columns of $exp(-i(d I+C))$. Because Julia arrays start at one with the mean at `a[1]`, the entry `a[j+1]` holds the coefficient of wave $j ⩾ 0$ on a period $2π$.

#example("pair")

#drawing("growth",placement:none,width:83%,caption:[The curves give the prediction of @criterion. Squares come from two runs at each separation. The left carrier is constant with amplitude one. The right travels at $q=4$ with amplitude $0.4$. Both equations have their default coefficients.]) <fig-growth>

The logarithm of the spectral radius gives the rate, because the map covers one unit of time and each eigenvector gains the modulus of its exponential factor. A repeated eigenvalue at the edge still gives spectral radius one. The runs of @fig-growth use $ℓ=16π$, $N=127$, $K=m\/8$ for $m=1,…,24$, $δ=10^(-6)$ and 256 steps. The shorter program uses $ℓ=2π$, so carrier wave four sits at entry five. @rate-errors gives the errors of the plotted points and those of a coarser run.

#figure(kind:table,placement:none,numbers-table("accuracy",compact:true),caption:[Largest absolute errors. The first run uses $δ=10^(-5)$ and 128 steps. The second gives the plotted points. For a uniform comparison, the last column leaves out $K=2$ in both scans, though only the cubic band has its edge there.]) <rate-errors>

At the edge a double eigenvalue can split by order $sqrt(δ_ast)$ under a matrix error $δ_ast$, since the roots involve the square root of a vanishing discriminant. Use @nls there.

== How many waves resolve the focus? <resolution>

A coarse projection can conserve its own integrals while missing the quantity of interest. Take the central modulus $abs(ψ(0,t))$ at the sampled focus of the opening experiment (@fig-focus). The sidebands have by then generated many shorter waves. A solver which discards them can still integrate the remaining equations very accurately (@refinement).

#figure(kind:table,placement:none,numbers-table("refine",compact:true),caption:[The centre at time #number("time"). The drift is the absolute change in action. The error is the absolute difference in central modulus from a calculation with 511 points and relative tolerance $10^(-12)$. The last column measures short waves.]) <refinement>

The reference uses the same initial function and period. On 255 points the tightest run agrees with it to better than $10^(-12)$. This is a comparison at one time, with no bound on the continuum error. A finer time search could also change the sampled maximum.

*Space.* Read the first five rows with a fixed tolerance. Define the tail by
$ R_J^2=(sum_(abs(j)>0.8J) abs(a_j)^2)/(sum_(abs(j)⩽J) abs(a_j)^2), $
where $a_j$ is the coefficient of index $j$ and both sums use retained waves. Take $R_J=0$ when $ψ$ is identically zero. For a nonzero wave orthogonality in @action makes this the relative root mean square change on removing the outer fifth of the band. It cannot detect waves already lost above the cutoff. At 15 points the drift is tiny but the peak is visibly low. At 63 points the absolute error in this peak is $1.1 × 10^(-7)$. Retain extra waves when derivatives or a later time matter. A small tail alone cannot detect a missing initial wave.

*Time.* Compare the four runs on 127 points. The advance in @advance treats the linear part exactly. The option `rtol` controls local error. It gives no prescribed error in a peak. For an absolute target of a millionth here, 127 points and `rtol=1e-8` leave a margin. Tighten both again when changing the wave. For a weak sideband inspect the absolute tolerance as well. The #link("https://waterwavelab.org/docs/WaveTimeSteppers/run.html")[time-stepping guide] explains the error test and how to resume from a saved state.

*Sampling.* Choose saved times to resolve the shortest event of interest. Check the maximum again after halving their spacing. The cover shows samples at intervals of $0.05$ over $0 ⩽ t ⩽ 12$, with 255 points in space and `rtol=1e-11`. The code in @circle stops earlier, yet includes the focus.

== Is the grid or the time step limiting accuracy? <focus-error>

Suppose we want the complex field at the focus to within $10^(-6)$ at each node. Try a second wave for which the exact answer is known. The spatially periodic breather of @single-test belongs to the family of #cite(<Akhmediev1985>,supplement:[p. 895, Eq. (9)]) and #cite(<Akhmediev1986>,supplement:[p. 1090, Eq. (11)]) with the carrier phase restored. In the latter paper the substitution $ψ=u e^(i t)$ leaves the second spatial derivative $u_(x x)$, printed as a time derivative in Eq. (2) on p. 1089. Related waves include the time-periodic breather of #cite(<Ma1979>,supplement:[pp. 54–55, Eqs. (41a)–(41e) and the period following (41e)]) and the rational limit of #cite(<Peregrine1983>,supplement:[p. 27, Eq. (6.7)]). See the surveys #cite(<Kharif2009a>,supplement:[pp. 58 and 111]) and #cite(<Onorato2013>,supplement:[pp. 57–58]).

Our wave reaches a modulus of $1+sqrt(2)$ at the origin at time zero. Its period is $sqrt(2)π$. Use an odd number of points. On the default interval of length $2π$ the ends of this wave would fail to meet.

#example("focusing")

The columns give the grid size, the relative tolerance and the largest absolute error in the complex field at a node. Comparing complex values catches a phase error even if the peak height is right.

#drawing("breather",placement:none,caption:[The exact breather before and at the focus, and the maximum error at the focus on a logarithmic scale. The curves hold the tolerance fixed at $10^(-6)$, $10^(-8)$ and $10^(-10)$ while adding Fourier modes.]) <fig-breather>

Read @fig-breather from the left of the error plot. On 31 points even a ten thousandfold tightening of the time tolerance leaves the error above our target. More Fourier modes resolve the sharp crest. On 63 points both tolerances in the program and all three curves in the figure meet the target. Try 95 points. Each curve has nearly levelled off, so a more accurate time integration now buys more than another refinement of the grid.

== Which part of the motion takes a time step? <advance>

A short wave can oscillate rapidly in phase while the envelope changes little. Keep its free oscillation and any linear growth $r_j$ or damping $γ_j$ in an exponential. With the cubic coefficient $F_j$ of @product the remaining force is
$ dot(a)_j=L_j a_j+N_j (a), quad L_j=r_j-γ_j-i ω_j, quad N_j (a)=-i λ s_j F_j (a). $
With $τ$ denoting the time elapsed from the start of a step, the integrating-factor change of variable $v_j=e^(-τ L_j)a_j$ of #cite(<Lawson1967>,supplement:[p. 372, Eqs. (2.1)–(2.3)]) removes $L_j a_j$ by differentiation. The transformed force can still oscillate rapidly. Exact linear evolution by itself sets no safe step for the interacting wave.

Without noise #name("evolve!") uses `GeneralizedLawson(LawsonDP54(), 2)` (combining the embedded fifth-order pair of #cite(<Dormand1980>,supplement:[p. 23, Table 2]) with the generalized integrating-factor polynomial extrapolation of #cite(<Krogstad2005>,supplement:[pp. 80–82, Eqs. (57)–(59)])) and a relative tolerance of $10^(-6)$ unless told otherwise. A slowly varying force can save work. The method integrates a polynomial part of it with the exponential and uses the pair of orders five and four on the remainder. It starts with the present force, then uses up to two earlier accepted values. On each wave independently, the solver lowers the polynomial degree from quadratic to linear, constant or zero if the motion is too fast or the extrapolation unreliable.

White noise roughens the force. Use a fixed positive `step`. The default then is `LawsonDP54()` without the polynomial, with independent increments before and after the step (@drift). The variance includes the effect of the linear rate. The chapter “The methods, written out” in the #link("https://waterwavelab.org/docs/WaveTimeSteppers/manual.pdf")[manual of WaveTimeSteppers] gives the formulas and the tests on each wave, with proofs.

#figure(kind:table,placement:none,numbers-table("calls",compact:true),caption:[Calls to the cubic force and largest absolute error of the complex envelope on the grid at the final time. The first two columns of calls refer to the same focus, with relative tolerances $10^(-6)$ and $10^(-9)$. The sea uses $10^(-6)$.]) <method-cost>

The first two rows of @method-cost are the defaults without and with noise, both run here without noise. The other two are `ETDRK43()` (built on the fourth-order exponential Runge–Kutta scheme of #cite(<Cox2002>,supplement:[p. 436, Eqs. (26)–(29)]), surveyed in #cite(<Hochbruck2010>,supplement:[pp. 209–212])) and `LawsonVerner(8)` (combining #cite(<Lawson1967>) with the eighth-order embedded pair of #cite(<Verner1978>,supplement:[pp. 786–789, Tables 5–8])). The latter steps backwards between stages and is refused with damping, marked “No”. The first row costs least in calls, but the second has smaller errors. Compare again at the accuracy needed.

For the focus take @circle on 127 points up to $t=#number("time")$. For the sea use MMT on 63 points up to time ten with $β=0$, the other coefficients at their defaults and $γ=0.05+10^(-4)k^4$ except at the undamped mean. Take the Gaussian start of @draw with mean action $0.01$ on $1⩽abs(k)⩽12$ and zero elsewhere, using the pseudorandom generator `Xoshiro(7)`. Both periods are $2π$. Errors in @method-cost compare against runs on the same grid at tolerance $10^(-12)$, using `LawsonVerner(8)` for the focus and plain `LawsonDP54()` for the sea.

== How can we find a very small growth rate? <small-rate>

Direct use of @growth can lose nearly the entire answer when the two neighbours almost coincide with the carrier. For the default MMT equation @close-rates compares that calculation with #name("sideband_growth"). Here the wavenumbers need not fit the circle. The rates in the last column agree to the digits shown with substitution in @neighbours at 256 bits.

#figure(kind:table,placement:none,numbers-table("close",compact:true),caption:[Growth in double precision. For the direct calculation form $Ω$, then the two diagonals, their average and finally the difference of squares. The last column uses the factors $D±B$.]) <close-rates>

Zero separation gives rate zero. If $q=0$ or $abs(q)=abs(K)$, a zero wave occurs. For $β≠0$ the coupling then vanishes. For $β=0$ all weights are one and the dispersion difference alone gives $D-B$.

Otherwise put $r=K\/q$, $m=-β\/4$, $b=λ A^2 abs(q)^(4m)$. To avoid subtracting two close powers, take half the sum and half the difference of the logarithms of $abs(1±r)$. These are
$ U=1/2 ln abs(1-r^2), quad W=cases("artanh"(r) & quad abs(r)<1, "artanh"(1/r) & quad abs(r)>1). $
The second identity follows by taking the logarithm of the ratio. Write $w=exp(2m U)$. Since $s_±\/s_0=exp(m(U±W))$, their product relative to $s_0^2$ is $w$. Their squared ratios add to $2w cosh(2m W)$. Subtracting $1+w$ and using $cosh(2z)-1=2 sinh^2 z$ gives
$ D-B=c abs(q)^α T+b(4w sinh^2(m W)+(w-1)), quad D+B=(D-B)+2b w. $
The mean relative change of the two linear frequencies is the change in the two powers,
$ T &= (exp(α(U+W))-1)/2+(exp(α(U-W))-1)/2 \
    &= (exp(α U)-1)cosh(α W)+2sinh^2(α W\/2). $
The first line works near $abs(r)=1$. For $abs(r)<1\/2$ use the second. Its two terms begin at order $r^2$ instead of order $r$. Evaluate $ln(1-r^2)$ by `log1p` (accurate $ln(1+z)$ near zero) below unit modulus and each exponential minus one by `expm1` (accurate $e^z-1$ near zero). Compute $w$ separately, since adding one back can lose a small product.

*How many bits suffice?* Let $p$ be the largest significand precision in bits among the solver's floating-point type and the converted $q,K,A$. At $n=64+2^j p$ bits, for $j=1,…,6$, compare $abs(D-B)$ and $abs(D+B)$ with the sums of the moduli of their terms. For $D-B$ count its four summands (the two parts of $c abs(q)^α T$, $4b w sinh^2(m W)$ and $b(w-1)$), and include $2b w$ for $D+B$; when $β=0$ with a wave at zero, the terms are the three of the dispersion ($c abs(q+K)^α\/2$, $c abs(q-K)^α\/2$ and $-c abs(q)^α$), with $2λ A^2$ joining for $D+B$. Require each factor's modulus to reach $2^(p+32-n)$ times its term sum. A perturbation of every term by at most $2^(-n)$ times its modulus would then change a nonzero sum by at most the fraction $2^(-p-32)$ by the triangle inequality. This explains the margin. It does not bound the errors in forming those terms. If either comparison still fails after the last attempt, the answer is zero. Check a marginal case analytically.
