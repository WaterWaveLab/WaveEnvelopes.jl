// Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
#import "/WaterWaveDocs/manual.typ": *
= What does a slope tell us? <powers>

Two seas can have similar high-frequency slopes and lose action at opposite ends of the spectrum. To interpret a slope, ask first which quantity should have a constant flux and whether the waves can exchange it by resonances.

== Which interactions last?

In a frame rotating at each linear frequency, the interaction in @product carries the phase of three waves relative to a fourth. Write $k_1+k_2=k_3+k$ and $Δ ω=ω_1+ω_2-ω_3-ω(k)$. The time average of $exp(-i Δ ω t)$ over a duration $T$ is one at resonance and otherwise bounded in modulus by $2/(T abs(Δ ω))$, by direct integration. This motivates a resonant approximation when amplitudes change slowly. It does not bound the cumulative exchange when they change appreciably.

For $α>1$ and $c≠0$ only permutations solve both resonance conditions in one dimension. Indeed with the sum $P$ fixed, $abs(k)^α+abs(P-k)^α$ is strictly convex and symmetric about $P/2$. It takes each value at most twice, at a pair related by interchange. For $α=1$ waves of one sign have a degenerate linear relation. For $α=1\/2$ there are genuine quartets. The pair $(-1,9)$ and the pair $(4,4)$ both have sum eight and sum of square roots of moduli four. Compare #cite(<Zakharov2001>,supplement:[p. 576, Eqs. (2.8)–(2.10)]).

*The kinetic assumption.* Consider a statistically homogeneous, nearly Gaussian sea with weak interaction, random phases and amplitudes as formalised in #cite(<Nazarenko2011>,supplement:[pp. 58–59, Definition 5.3]), and enough waves to treat the neighbours of a resonance as a continuum. Suppose the spectrum is even and the source and sinks are well separated. The leading four-wave kinetic equation of #cite(<Zakharov2001>,supplement:[p. 577, Eq. (3.5)]) contains, up to a constant, the integral
$ integral abs(V)^2 [n_1 n_2 (n_3+n_k)-n_3 n_k (n_1+n_2)]
   δ(Δ ω) δ(k_1+k_2-k_3-k) dif k_1 dif k_2 dif k_3, $
where $V=λ s_1 s_2 s_3 s(k)$ and here $n_j$ denotes the continuous density at $k_j$. At fixed spacing the per-wave power differs only by a constant factor. Squaring the kernel removes the sign of $λ$. The field equation retains that sign.

*Detailed balance.* For $n(k)=1\/ω(k)$ the bracket divided by the four densities vanishes by frequency resonance. This gives a way to read the reduced integrals after Eq. (3.11) of #cite(<Zakharov2001>,supplement:[pp. 578–579]). Use their sign of $β$ here. For $0<u<1$ put $H=1+u$, $D=1+u+u^2$ and $q=(D,u,H,u H)$. In the fourth integral the second positive term must end in $n(ω\/H)$. At $ω=1$, $β=-1$ the printed integrand instead gives $-H\/D$. Indeed the other frequencies are $a=D\/(u H)$, $b=1\/H$ and $c=1\/u$, so replacing $1\/(a b)$ by $1\/(a c)$ leaves $(1\/c-1\/b)\/(a u)$.

In sector $i$ the four frequencies are $q_j\/q_i$ when the fixed frequency is unity. Eliminating the two delta functions in Eq. (3.6) gives the measures $dif u\/q_i$. For example the first is $abs((u\/D)')\/abs((H-u H)\/D)=1\/D$ times $dif u$. Multiplication by the frequency product to power $β+1$ gives the weights $(product_j q_j)^(β+1)\/q_i^(4β+5)$, correcting sectors one, two and four. The scaling below uses the original integral.

This approximation concerns ensembles. The closure of higher moments and the concentration onto exact resonance are separate assumptions. The smallness of the quartic energy alone does not imply either one. On a periodic interval of fixed length, very weak waves may have too few nearly resonant partners.

*Choose the amplitude.* One measure of interaction strength is $r=abs(cal(H)-E)/E$ for $E>0$. This ratio itself is called the average nonlinearity and written $ε=abs(H_"NL"/H_"L")$ in #cite(<Zakharov2001>,supplement:[p. 601, Fig. 17]), where its mean is about 0.4 for $λ=+1$ and 0.2 for $λ=-1$. We write $r$ here so that $ε$ stays reserved for carrier steepness in @water. To give a draw with $r>0$ the ratio $r_1$, multiply all its coefficients by $sqrt(r_1/r)$. Indeed @energy makes the numerator quartic and the denominator quadratic, so the ratio scales with the square of the multiplier. This fixes the ratio of each draw, but its waves are no longer independent of each other. To keep them independent, use one multiplier for all draws and find it beforehand from a separate pilot ensemble. Measure the ratio again after forcing.

== Two candidate powers <slopes-theory>

Assume $0<α<1$, $c>0$, nonzero interaction and scale-local transfer, meaning that comparable wavenumbers dominate the flux across a cut. Let the density be proportional to $abs(k)^(-x_s)$ on an interval far from input and loss. We ask which exponents are compatible with constant flux.

Under dilation of all four wavenumbers by $b>0$, the three integration measures give $b^3$. The momentum and frequency delta functions give $b^(-1)$ and $b^(-α)$ by rescaling their arguments. The squared kernel contributes $b^(-2β)$ and each cubic product of densities contributes $b^(-3x_s)$. Thus the interaction rate scales as $b^(2-α-2β-3x_s)$. The action transferred through a comparable band carries one more power of $b$ from its width. The quadratic energy transfer carries a further $b^α$.

Setting the respective powers to zero gives the candidate slopes
$ -x_s = cases(-1+(2β+α)/3 & "for action", -1+(2β)/3 & "for quadratic energy"). $ <slopes>
This scaling argument presupposes a finite nonzero flux. It does not compute its sign or establish convergence at widely separated scales. These one-dimensional exponents specialise the general four-wave slopes of #cite(<Zakharov1992>,supplement:[pp. 86 and 95, Eqs. (3.1.10) and (3.1.21)]) and were derived for MMT by #cite(<Majda1997>,supplement:[p. 22, Eqs. (3.18)–(3.19)]). The stationary kinetic powers and flux signs appear in #cite(<Zakharov2001>,supplement:[pp. 579–580, Eqs. (4.7)–(4.10) and (5.1)–(5.4)]) with the opposite sign for $β$. Their frequency argument $n(ω)=n(k(ω))$ does not include the Jacobian. A density _per frequency_ also needs $abs((dif k)/(dif ω))$ for each branch.

At $α=1\/2$, $β=0$ the expected inverse action and direct energy slopes are $-5\/6$ and $-1$. The convergence conditions of #cite(<Zakharov2001>,supplement:[p. 578, Eqs. (3.10)–(3.11)]) give #box[$-1<2 x_s<7\/2$] here since $k$ scales as $ω^2$. Both powers pass this test.

At the same dispersion exponent the default $β=1$ would give $-1\/6$ and $-1\/3$. The corresponding fluxes in #cite(<Zakharov2001>,supplement:[p. 581, Table 1, column $-1$]) are positive for action and negative for energy, the reverse of the proposed transfers. An exponent without a direction is a poor test. In reading the signs, beware of Eq. (3.23) of #cite(<Majda1997>,supplement:[p. 23]). Its printed energy interval $3\/2<β<3\/2-α\/2$ is empty for $α>0$ and contradicts the range given after Eq. (3.25).

*What has been measured?* At the default exponents #cite(<Majda1997>,supplement:[pp. 11 and 34, Fig. 12a]) find a direct spectrum $abs(k)^(-3\/4)$ and question whether transfer concentrates on exact resonances. The distinction appears in #cite(<Cai2001>,supplement:[pp. 554–555, Eqs. (10)–(12) and (19)–(21)]). Their first two cascade powers come from the kinetic equation. Their Eq. (21) records the observed exponent $2σ-5\/4=-3\/4$ for $σ=β\/4=1\/4$. Working at $α=1\/2$, $β=0$ and $λ=+1$, #cite(<Chibbaro2017>,supplement:[p. 052603-7, Fig. 6 and Section IV]) find agreement for weak waves and increasingly intermittent increments at stronger interaction. For the same $β=0$ model, #cite(<Hrabski2024>,supplement:[pp. 023184-1, 023184-2, 023184-5, Fig. 4]) distinguish approaching the kinetic limit from widening the inertial range needed to recover the Kolmogorov constant $C$. In their weakly nonlinear example, interactions involving a mode in the forcing band account for about forty per cent of the energy dissipated at small scales. A plausible slope alone settles none of these tests.

== A short sea with two sinks <small>

Set $α=1\/2$, $β=0$, $c=1$ and $ℓ=2π$. Give equal amplitude growth to both signs between six and nine. Damping at small $abs(k)$ removes long waves and damping proportional to $abs(k)^16$ absorbs short ones. Here the short-wave sink is moved inwards from the experiment in @published. This makes a short experiment affordable but changes the physics at the high end.

#example("flux")

#drawing("spectrum",placement:none,width:96%,caption:[Power per sign, averaged over two starts at each sign of the interaction. The dotted line has arbitrary height. Multiplication by $k$ makes the direct energy prediction horizontal. Only a subset of integer waves is drawn, without smoothing.]) <fig-spectrum>

#figure(kind:table,placement:none,numbers-table("slopes",compact:true),caption:[Slopes from two intervals and outward action fluxes at two cuts. The first two rows use #box[$2.1 × 10^(-47)$] in place of #box[$5.39 × 10^(-48)$] in the short-wave sink.]) <fits>

Each fit of @fits applies ordinary least squares of log power per sign on $log k$ at every integer in the stated interval, after averaging the 800 equally spaced times and folding $±k$ (`spectrum[2:J+1]` with `spectrum[end:-1:J+2]`). A dot before an operator or function in Julia applies it entry by entry. The interaction feeds the band inside the low cut and drains the band inside the high cut by @transfer. For $λ=-1$ the high flux has greater magnitude. For $λ=+1$ the low flux dominates.

*How far can a short run be trusted?* Only as a check of the diagnostic and of the direction of flux, not as a measurement of a limiting exponent. Pulling the sixteenth-power sink inwards to 255 waves brings dissipation into the upper end of the fit, so the compensated curve in @fig-spectrum bends downwards and the slope shifts between intervals and between seeds. One or two starts over 200 time units cannot replace a wide range and a long stationary average.

== The long experiment <published>

The published sea uses the same dispersion, cubic term and growth as @small. The sources in #cite(<Zakharov2001>,supplement:[pp. 591–592, Eqs. (12.1)–(12.5) and Section 13]) give, for nonzero $k$,
$ r_k=0.2 bb(1)_(6 ⩽ abs(k) ⩽ 9), quad γ_k=196.61 abs(k)^(-8)+ν abs(k)^16, $
where the indicator $bb(1)_(6 ⩽ abs(k) ⩽ 9)$ equals one on $6 ⩽ abs(k) ⩽ 9$ and zero elsewhere. The coefficient $ν$ is $2.1 × 10^(-47)$ for $λ=-1$ and $5.39 × 10^(-48)$ for $λ=+1$. Here only the initial field is random. The original calculation uses up to 2048 waves and a separate source multiplier after each conservative step of length $0.005$.

The library comparison retains $-1023$ through $1023$, drives both signs and sets $γ_0=1000$ at the singular mean. The paper gives a positive band and leaves the zero wave unspecified. These are choices in the repetition. Each Gaussian wave starts with expected power $0.0025\/2047$. The relative tolerance is $10^(-5)$. The program averages from 5000 to 10000, weighting the value at the end of each accepted time step by the duration of that step inside the window. @long sets the results beside those of the paper.

#figure(kind:table,placement:none,numbers-table("long",compact:true),caption:[The paper’s Table 2 on p. 601 and two library starts. The column signs denote $λ$; $E$ is the quadratic energy, $Q^-$ and $Q^+$ are the action losses to long and short waves, and $P^-$ and $P^+$ are the corresponding losses of $E$.]) <long>

For each wave count action loss $2γ_k abs(a_k)^2$ and quadratic energy loss $2ω_k γ_k abs(a_k)^2$. For $Q^-,P^-$ use only the inverse power below $abs(k)=7.5$, excluding zero. For $Q^+,P^+$ use only the positive power above it. The paper writes $k<k_f$ and $k>k_f$ on p. 608, leaving the characteristic forcing wavenumber $k_f$ unspecified. We choose the midpoint of the band and apply the cut to both signs of $k$. The full balance also includes the omitted tails, the mean and the quartic contribution.

*Why can losses differ?* If damping alone multiplies a coefficient by $exp(-γ h)$, a post-step power $n_1$ corresponds to an actual loss per time $n_1 (exp(2γ h)-1)/h$. The instantaneous rate $2γ n_1$ is smaller for $γ h>0$ and $n_1>0$ by the exponential series. The published algorithm permits this sampling effect. Its exact averaging convention is uncertain. The library evolves damping continuously. For $λ=-1$ the short-wave action loss is about six per cent above the paper’s value and its quadratic energy loss about seven per cent. Compare the slopes and levels separately in Figs. 25–28 on pp. 608–611.
