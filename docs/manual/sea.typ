// Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
#import "/WaterWaveDocs/manual.typ": *
= What does the grid conserve? <grid>

A uniform train consists of one wave and a sea of many. The same interaction redistributes action in both. To measure the redistribution we need to know what the coefficients count and which transfers the grid can represent.

== How much action goes into a wave? <count>

Use $N=2J+1$ samples $x_l=l ℓ/N$, $l=0,…,N-1$. Define $k_j=j Δ k$ with $Δ k=2π/ℓ$. For $-J ⩽ j ⩽ J$ use
$ a_j=1/N sum_(l=0)^(N-1) ψ(x_l)e^(-i k_j x_l), quad
  ψ(x)=sum_(j=-J)^J a_j e^(i k_j x). $ <series>
The second expression gives the trigonometric interpolant. Indeed the mean of $e^(2π i m l/N)$ on these nodes is one for $m$ divisible by $N$ and zero otherwise by summing the geometric series. The difference of two retained indices has modulus at most $2J<N$. Orthogonality therefore recovers the coefficients and gives the action per unit length
$ cal(A)=sum_j abs(a_j)^2=1/N sum_l abs(ψ(x_l))^2
  =⟨abs(ψ)^2⟩_x, quad ⟨f⟩_x=1/ℓ integral_0^ℓ f(x) dif x. $ <action>
Continuous orthogonality gives the last equality. The vector order is $0,1,…,J,-J,…,-1$. A retained index $j$, with $abs(j) ⩽ J$, has the position `mod(j,N)+1` in Julia. The vector `p.k` gives the signed angular wavenumbers in this order. Read physical positions with #name("surface_nodes"). Negative wavenumbers are independent degrees of freedom for this complex field.

The input to #name("random_sea") is $n(k_j)=bb(E) abs(a_j)^2$, the expected action of one signed wave, following the periodic-box spectral normalization of #cite(<Nazarenko2011>,supplement:[pp. 55–56, Eqs. (5.2)–(5.3)]) and the variance density spectrum of #cite(<Holthuijsen2007>,supplement:[pp. 35–36, Eq. (3.5.8)]). If the envelope is in metres, $n$ is in square metres. A two-sided density $F(k)$ gives action per unit angular wavenumber, in cubic metres per radian. Use the integral over the bin or $n(k_j)≈F(k_j)Δ k$. Then $bb(E)cal(A)=sum_j n(k_j)$ approximates $integral F(k) dif k$ over the represented range.

A one-sided bin at $k>0$ combines $n(k)+n(-k)$. Split it equally only for a symmetric sea. A mean _per sign_ divides this sum by two. Keep $n(0)$ once in the total. On doubling the period with the same cutoff, roughly twice as many bins share the same action. Reusing unchanged per-wave powers would instead double the expected action of a smooth broad spectrum.

== How random is the start? <draw>

For fixed moduli draw $a_j=sqrt(n(k_j))e^(i θ_j)$ with independent uniform phases on $[0,2π)$, forming a random-phase ensemble. The expectation of each coefficient vanishes by integration over a circle, and the initial total action is deterministic. The default Gaussian option instead draws
$ a_j=sqrt(n(k_j)/2)(X_j+i Y_j), $
where the real normals are independent with zero mean and variance one. Its phase is uniform by circular symmetry for positive power and its modulus follows the Rayleigh distribution, matching the Gaussian moving sea-surface representation of #cite(<Longuet-Higgins1957>,supplement:[pp. 321–326]), the random-phase/amplitude model of #cite(<Holthuijsen2007>,supplement:[pp. 34–35]), and the Gaussian random-phase-and-amplitude field of #cite(<Nazarenko2011>,supplement:[pp. 58–59, Definition 5.3 and Eq. (5.14)]). Its mean power is again $n(k_j)$. The fourth moment of a standard normal is three by integration by parts against the Gaussian density. Thus $bb(E) (X_j^2+Y_j^2)^2=3+2+3=8$, giving $bb(E) abs(a_j)^4=2n(k_j)^2$, so the variance of the power is $n(k_j)^2$. Independence makes the variance of the total $sum_j n(k_j)^2$. A prescribed spectrum does not prescribe the action of a single Gaussian start.

#example("random")

Here $Δ k=1\/2$ and the occupied positive wavenumbers are $2,2.5,3,3.5$. Their negatives give another four, each with power $0.01$. In Julia the expression `a ? b : c` returns `b` when the condition `a` holds and `c` otherwise. The generator consumes a draw even for zero power. Use the same generator type, seed, Julia version and grid order to repeat the draw. Store the initial vector to compare across versions. The underlying draws use double precision even when the subsequent evolution uses more digits.

*Why reverse?* The operator $S$ and the linear dispersion commute with conjugation of the field because their symbols are even and real. Conjugation also changes $i$ to $-i$. If $ψ(x,t)$ solves @model-eq then $overline(ψ(x,t_ast-t))$ solves it too. The call #name("reverse_flow!") maps $a_j$ to $overline(a_(-j))$. It requires zero net growth on every wave and no noise. A return detects some errors in the advance but would also succeed for a solver that never moved. Compare against @frequency or the growth experiment as well. On 63 points take the opening wave to time #number("time") with relative tolerance $10^(-10)$, reverse, advance the same duration and reverse again. The largest difference at any grid point is #number("returnError").

== Where would a false wave enter? <padding>

The solution has indices up to $J$. The filtered field has coefficients $b_j=s(k_j)a_j$ in the same band. The coefficient of the product needed for the evolution is
$ F_j=sum_(l-m+n=j) b_l overline(b_m)b_n, quad abs(l),abs(m),abs(n)⩽J. $ <product>
The largest possible index is $3J$. A transform of length $M$ on equally spaced nodes counts every index congruent to $j$ modulo $M$, by the same geometric sum as in @series. A false contribution to a retained index would require a nonzero multiple of $M$ of modulus at most $3J+J$. Thus $M>4J$ suffices. Equality fails in general. The choice $(l,m,n)=(J,-J,J)$ puts $3J$ on top of $-J$ when $M=4J$.

The code uses the first power of two at least $2N-1=4J+1$. It inserts zeros between the positive and negative coefficients, evaluates the sum on the padded grid without dividing by $M$, forms the product and divides its forward transform by $M$. Only the retained indices return to the equation. The intervening high waves of the product need not all be recoverable. For a quadratic product the corresponding threshold for retained coefficients is $M>3J$, the classical $3\/2$-padding dealiasing rule presented in #cite(<Canuto2006>,supplement:[pp. 133–135, Section 3.4.2, Eqs. (3.4.9)–(3.4.16)]).

*The energy needs the same care.* The largest index of $abs(φ)^4$ is $4J$. Its mean is exact on the padded grid because only multiples of $M$ can contribute to the zero bin. In contrast, on three stored nodes with $J=1$ the real field $φ=1+2 cos x$ takes values $3,0,0$, giving a mean fourth power of 27. Its square has coefficients $1,2,3,2,1$ from $-2$ to $2$. Their squared moduli add up to 19, the exact fourth moment by orthogonality. The same three nodes integrate the second moment exactly.

== The equations actually advanced

For $ω_j=ω(k_j)$ and $s_j=s(k_j)$ define
$ E=sum_j ω_j abs(a_j)^2, quad cal(H)=E+λ/2 ⟨abs(φ)^4⟩_x, quad
  cal(P)=sum_j k_j abs(a_j)^2. $ <energy>
The projected system is $i dot(a)_j=G_j$, with $G_j=ω_j a_j+λ s_j F_j$. The call #name("conserved_quantities") returns $cal(A),cal(P),cal(H)$ as `action`, `momentum` and `energy`. The name `energy` denotes the full Hamiltonian even for $λ<0$, where it can be negative. Multiply the means by $ℓ$ to obtain integrals over a period.

== Why does projection preserve energy? <proof-grid>

#proposition[The unforced projected system preserves action, momentum and the full Hamiltonian in exact continuous time. The padded sum gives the same Hamiltonian as the spatial integral in @energy.]
#proof[The largest possible Fourier index of $abs(φ)^4$ in modulus is $4J$. Since $M>4J$, only the constant term survives the average in @padding, and all sums are finite. For arbitrary complex variations within the retained band,
$ δ abs(φ)^4=4 "Re"(abs(φ)^2 overline(φ)δ φ), quad
  δ φ=sum_j s_j δ a_j e^(i k_j x). $
Taking the mean pairs the coefficient of the variation at $j$ only with the coefficient $F_j$ of @product. Frequencies outside the band are orthogonal to every allowed variation. Adding the derivative of the quadratic part gives
$ δ cal(H)=2 "Re" sum_j overline(G_j) δ a_j. $ <gradient>
In the direction $dot(a)_j=-i G_j$ every term has zero real part. This proves energy conservation.

For any real weights $w_j$, substitution gives
$ (dif)/(dif t) sum_j w_j abs(a_j)^2
   = 2 "Im" sum_j w_j overline(a_j)G_j. $
Now vary $a_j$ to $a_j exp(i w_j θ)$ and differentiate the Hamiltonian at $θ=0$. By @gradient the derivative is $2 "Re" sum_j overline(G_j)i w_j a_j$. Since $"Re"(i z)=-"Im"(z)$ and conjugation flips the imaginary part, $"Re"(overline(G_j) i w_j a_j)="Im"(w_j overline(a_j) G_j)$, giving the same expression. For $w_j=1$ the change is a common phase and leaves both terms of @energy invariant. For $w_j=k_j$ it translates the periodic field by $θ$, leaving its integral unchanged. Hence both time derivatives vanish.]

The last argument uses continuous translations even on the grid. It works because the padded sum equals the integral _for every translated polynomial_. A fourth moment aliased on the original nodes need not share this invariance. A time integrator introduces a separate error. Test its drift by changing the tolerance while keeping the waves fixed.

== Which way does the action go? <direction>

The linear term alone changes only the phase. The function #name("transfer") returns
$ R_j=2 "Im"(overline(a_j)λ s_j F_j), quad sum_j R_j=0. $ <transfer>
Indeed $2 "Re"(overline(a_j) dot(a)_j)$ gives the stated imaginary part. The sum vanishes because $λ ⟨abs(φ)^4⟩_x$ is real.

For the default MMT equation of #cite(<Majda1997>,supplement:[p. 11]) and #cite(<Zakharov2001>,supplement:[p. 576]) on 31 points take $ψ=e^(3i x)+e^(i(4x+1))\/2+e^(5i x)\/3$. Only $3+5=4+4$ exchanges action. In @product the two orderings of $3,5$ give $R_4=4λ "Im"(b_3 b_5 overline(b_4)^2)$ and the other two rates equal $-R_4\/2$. The largest modulus is #number("exchange") and the modulus of the sum is #number("remainder").

For a cutoff $b>0$ the outward action flux is $-sum_(abs(k_j)<b) R_j$. Replace $R_j$ by $ω_j R_j$ to measure the interaction loss of quadratic energy in that band. Even for a cutoff beyond all waves this second sum need not vanish. The change in $E$ is exactly opposite to the change of the quartic term in the unforced equation.
