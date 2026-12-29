// Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
#import "/WaterWaveDocs/manual.typ": *
= Which wave is this in metres? <water>

The fractional model with $α=1\/2$ has the shape of the gravity dispersion curve. A different connection to water waves leads to the focusing _cubic Schrödinger_ equation. Its quadratic dispersion is the curvature seen in a narrow band near one carrier. The wavenumbers of the envelope are offsets from that carrier.

== Fix the phase before scaling <phase>

Take an inviscid, irrotational, one-directional train on deep water under gravity, with no current or surface tension. Use $κ>0$, $ω_c=sqrt(g κ)$ and $c_g=ω_c/(2κ)$. Write $Z=X-c_g T$. Define the complex surface amplitude $U$ in metres by its first harmonic
$ η_1 (X,T)="Re"[U(Z,T) exp(i(κ X-ω_c T))]. $ <elevation>
This equals half the complex expression plus its conjugate. The modulus of $U$ is the amplitude of the sinusoid, half its height from trough to crest.

#notation(key:"water")

The small parameter $ε=κ a$ here measures carrier steepness. It is neither the energy ratio $r$ of @powers (written $ε$ in #cite(<Zakharov2001>,supplement:[p. 601, Fig. 17])) nor the initial fractional modulation $0.01$ on the cover. Each neighbour starts at half that fraction of the carrier amplitude. The modulation can be chosen independently of the carrier steepness.

For a narrow band with relative offsets of order $ε$, the linear group speed removes the first derivative of the frequency. Taylor expansion of $sqrt(g(κ+Δ κ))$ gives the remaining shift $-ω_c (Δ κ)^2/(8κ^2)$ to second order. It is negative. The nonlinear frequency correction of a uniform gravity train is positive, $ω_c ε^2/2$ to leading order. Multiplying the speed of #cite(<Stokes1847>,supplement:[Article 12, after Eq. (26)]) by $κ$ gives this shift, reviewed in #cite(<Craik2005>,supplement:[p. 32, Eq. (4a)]). The same correction appears in #cite(<Zakharov1968>,supplement:[pp. 192–193, Eqs. (2.8)–(2.11)]), where the envelope equation in the moving frame was derived.

For scale, #cite(<Dysthe1979>,supplement:[p. 106]) describes good small-amplitude agreement below steepness about 0.1 and an overestimate of maximum growth by a factor of two at 0.3. These comparisons give no universal error bound.

== The time and length units <scales>

Here is a direct check of the surface variable. Use #cite(<Dysthe1979>,supplement:[pp. 107–109, Eqs. (2.6)–(2.8), (2.18)–(2.19)]). Write $Φ_1$ for the coefficient of $exp(i(κ X-ω_c T))$ in the velocity potential at the still surface, before adding its conjugate. Because @elevation takes the real part, the corresponding surface coefficient is $U/2$, so the linear pressure condition gives $g U/2=i ω_c Φ_1$. The dimensionless potential amplitude in that paper is $V=2κ^2 Φ_1/ω_c$, so $κ U=i V$ to leading order since $ω_c^2=g κ$.

In coordinates $ξ=κ X$, $τ=ω_c T$ the one-dimensional part of that paper’s equation (2.19), dropping fourth-order terms, is
$ 2i(V_τ+V_ξ/2)-V_(ξ ξ)/4-abs(V)^2 V=0. $
Substitution of $V=-i κ U$ and translation by the group speed remove the transport term. In physical units this gives
$ i U_T = ω_c/(8κ^2) U_(Z Z) + (ω_c κ^2)/2 abs(U)^2 U. $ <dimensional>
The derivative here holds $Z$ fixed. The coefficients have units of square metres per second and inverse square metres per second respectively. Both terms give metres per second. A plane modulation of wavenumber $Δ κ$ and a uniform wave of amplitude $a$ give the two frequency shifts on the preceding page.

Set $x=Z/L_0$, $t=T/T_0$ and $U=a overline(ψ(x,t))$. Conjugation changes both signs on the right. The resulting coefficients in @model-eq are $c=ω_c T_0/(8κ^2 L_0^2)$ and $λ=-ω_c T_0 ε^2/2$. Choosing the defaults $c=1\/2$ and $λ=-1$ therefore gives
$ L_0=1/(sqrt(2) ε κ), quad T_0=2/(ω_c ε^2). $ <scale>
The uniform solution $ψ=e^(i t)$ increases the carrier frequency by $1/T_0$, as required. Omitting the conjugate would lower it.

== The physical growth rate <physical-rate>

For unit background put $K=abs(Δ κ)L_0$ and $δ=abs(Δ κ)/(2κ)$, the fractional frequency offset to first order. Then $K=sqrt(2)δ/ε$. Substitution in @nls gives
$ g_s/T_0=(ω_c δ)/2 sqrt(2ε^2-δ^2), quad 0<δ<sqrt(2)ε. $ <bf>
This is the longitudinal narrow-band instability of #cite(<Benjamin1967a>,supplement:[p. 428, Eq. (54)]) and the longitudinal gravity case of #cite(<Zakharov1968>,supplement:[p. 193, Eq. (3.9)]). In the latter notation, for $w λ<0$ the radicand requires $κ_0^2 < -4w abs(b_0)^2\/λ$. The printed cutoff below Eq. (3.9) lacks the minus sign. The maximum occurs at $δ=ε$ and equals $ω_c ε^2/2$. The reduction assumes small steepness and offsets of its order.

== How deep must the water be? <deep-enough>

A single wave hardly feels a bed that lies more than half a wavelength down. A long group does. Its waves carry water forward in their crests, and this water has to come back. Under a group much longer than the depth it returns through the whole depth, as a weak current against the waves. This current slows the crests most where the group is highest. The nonlinear term does the opposite there, and so the current weakens the focusing.

#proposition[Let a weak group with the carrier $κ$ travel over a flat bed at the depth $d$, and let $e^(-2κ d)$ be negligible. Let one Fourier component of its squared amplitude $abs(U)^2$ have the wavenumber $k_m$ along the train, where $0<k_m≪κ$, and let this component travel at the group speed $c_g$ without appreciable change, with no free long wave beside it. Assume $κ tanh(k_m d)>k_m\/4$ so that the response stays on the positive side of the pole. To leading order the returning water takes from the nonlinear shift of the frequency, which this component causes in @dimensional, the fraction
$ r = k_m/(κ tanh(k_m d) - k_m\/4). $ <return-fraction>
For $k_m d≪1$ this is about $1\/(κ d-1\/4)$, and for $k_m d≫1$ it is about $k_m\/κ$. The fraction grows with $k_m$.] <return-flow>
#proof[Write $a=abs(U)$ for the local slowly varying amplitude. In the fast derivatives hold this profile fixed to the order retained. The first harmonic has the elevation $η_1=a cos θ$ and the potential $φ_1=(a ω_c\/κ)e^(κ z) sin θ$ with $θ=κ X-ω_c T$. It carries the volume $chevron.l η_1 ∂_X φ_1 chevron.r=ω_c a^2\/2$ forward per unit of time and width, where the angle brackets average over the phase $θ$. Let $φ_0$ be the potential and $ζ$ the elevation of the slow motion that this flux drives. The balance of mass and the average of Bernoulli's law at the surface are
$ ∂_T ζ-∂_z φ_0+∂_X (ω_c a^2\/2)=0, quad ∂_T φ_0+g ζ=0. $
In the first law, integrating $∇^2 φ_0=0$ from the flat bed $z=-d$, where $∂_z φ_0=0$, to $z=0$ identifies $∂_X integral_(-d)^0 ∂_X φ_0 dif z$ with $-∂_z φ_0|_(z=0)$. In the second law, expanding Bernoulli's relation from $z=η_1$ to $z=0$ leaves two first-harmonic terms, $chevron.l η_1 ∂_T ∂_z φ_1 chevron.r=-ω_c^2 a^2\/2$ and $chevron.l abs(∇ φ_1)^2 chevron.r\/2=ω_c^2 a^2\/2$, which cancel. The slow motion travels with the group, so that $∂_T=-c_g ∂_X$, and $c_g^2=g\/(4κ)$. Eliminate $ζ=c_g ∂_X φ_0\/g$ to find, at the surface,
$ ∂_z φ_0+1/(4κ) ∂_X^2 φ_0=∂_X (ω_c a^2\/2). $
Let $b e^(i k_m (X-c_g T))$ be the component of $a^2$. The harmonic function without flow through the bed is $φ_0=F cosh(k_m (z+d))e^(i k_m (X-c_g T))$, and the last equation determines $F$. The current at the surface is
$ ∂_X φ_0=-(ω_c b)/2 k_m/(tanh(k_m d)-k_m\/(4κ)) e^(i k_m (X-c_g T)). $
The carrier moves the water in a layer of the thickness $1\/κ$, and across this layer the current changes by a relative amount of the order $k_m\/κ$. A uniform current adds its speed to that of the crests, and so it shifts the frequency by $κ ∂_X φ_0$. This is $-r$ times the shift $ω_c κ^2 b e^(i k_m (X-c_g T))\/2$ from the cubic term. Differentiating $log sqrt(g κ tanh(κ d))$ in $d$ gives $κ\/sinh(2κ d)$. The fractional frequency change $κ ζ\/sinh(2κ d)$ due to the mean elevation is thus negligible. The two limits follow from $tanh x∼x$ near zero and $tanh x → 1$ at infinity. For $x>0$ we have $sinh(2x)>2x$, so $tanh x\/x$ has negative derivative. Thus $κ tanh(k_m d)\/k_m-1\/4$ falls while positive and its reciprocal $r$ rises.]

The return flow also follows from #cite(<Peregrine1983>,supplement:[p. 41, Eqs. (A.2)–(A.7)]). In his notation the intensity oscillates at $k_m=2K$. Differentiating the square of (A.5) gives $∂_x abs(A)^2=-K A_0^2 sin(2K(x-c_g t))$. Thus (A.2c) with the sine of (A.6) requires a minus sign in front of the fraction for $B$ in (A.7). Its denominator is correct. For a deep carrier it is that of @return-fraction times $2g\/κ$. The fraction $k_m\/κ$ is as small as the terms that the equation leaves out. The number $1\/(κ d-1\/4)$ need not be small. It is a tenth at $κ d=10.25$, where the water is 1.6 wavelengths deep. A uniform current is not in the proposition. It depends on the total discharge of the channel.

*Any depth.* In shallower water the bed changes the dispersion and the harmonics as well. The equations of #cite(<Benney1969a>,supplement:[p. 379, Eq. (1.19)]) couple the group to the mean flow in two horizontal dimensions. See also #cite(<Ablowitz2011>,supplement:[pp. 156, 158]). For one dimension #cite(<Hasimoto1972>,supplement:[p. 807, Eqs. (4.6) and (4.7)]) gave both coefficients for a group much longer than the depth. With $q=κ d$, $σ=tanh q$, $p=1-σ^2$ and $s=σ+p q$ the dispersion and the focusing are
$ D &= ((σ-p q)^2+4p q^2 σ^2)/σ^(3\/2), \
  R &= 1/(4σ^(3\/2)) ((9-10σ^2+9σ^4)/(2σ^2)-(4σ+2p s+p^2 q)/(q-s^2\/(4σ))) $ <any-depth>
times those of deep water with the same $κ$, $a$ and $g$. In the notation of that paper $D=-2μ T_0\/L_0^2$ and $R=-ν T_0 (g a\/(2ω))^2$, where $ω=sqrt(g κ σ)$, because the amplitude of their potential is $g a\/(2ω)$, see p. 808, above Eq. (5.3). @depths-table gives $D$ and $R$ for six depths. Bisection of $R$ in @any-depth gives the change of sign at $κ d≈1.362783$. In shallower water a train is stable to long modulations along its direction. Benjamin's result is reported in #cite(<Benjamin1967a>,supplement:[p. 429]). The independent calculation of #cite(<Whitham1967>,supplement:[p. 410]) gives the rounded value $1.36$.

#figure(kind:table,placement:none,numbers-table("depths",compact:true),caption:[A group much longer than the depth, compared with deep water: the depth in wavelengths of the carrier, the speed of its crests, $D$, $R$ and the rule $1-1\/(κ d-1\/4)$.]) <depths-table>

#drawing("depth",placement:auto,width:99%,caption:[Left, the speed of the crests, $D$ and $R$ against the depth. Right, the largest modulus in time for the disturbance of the cover, with the coefficients that belong to each depth and the units of deep water.]) <fig-depth>

The speed of the crests is a poor judge of the depth. It is within one per cent of its value in deep water for $κ d>2.31$, where barely half of the focusing is left. At the sampling interval of 0.1 in @fig-depth the largest modulus comes at the time #number("deepTime") in deep water and at #number("depthTimes") for $κ d=5$. For $κ d=2$ the disturbance only oscillates. A uniform train of unit amplitude is unstable for $0<K^2<4R\/D$, and at this depth the disturbance with $K=1$ lies outside the band. The same band follows from Eq. (6.5) of #cite(<Hasimoto1972>,supplement:[p. 808]). Their Eq. (6.6) prints a factor two outside the root that belongs under it.

*What to do.* Compare the depth with both lengths before you start. The carrier gives $κ d$, and a modulation of $abs(U)^2$ of length $L_m$ gives $k_m d$ with $k_m=2π\/L_m$. For $κ d$ above ten and a long group the equation of deep water overrates the focusing by about a tenth at most.

For smaller $κ d$ and $k_m d≪1$ take $D$ and $R$ from @any-depth. The disturbance of the cover then runs with `CubicSchroedinger(points=127, dispersion=D/2, λ=-R)`. Another group needs its own `length`, the physical period divided by $L_0$, and enough points. The units $L_0$ and $T_0$ of @scale keep the frequency $ω_c$ of deep water. The crests move with the frequency $ω=sqrt(g κ σ)$ and the group at the speed $(1+p q\/σ)ω\/(2κ)$. The rule $R≈1-1\/(κ d-1\/4)$ is right within 0.006 for $κ d⩾2$. Near the change of sign higher orders decide about stability, and in shallow water the theory also asks for $a\/d≪(κ d)^2$.

*How accurate is the depth rule?* To bound the error without subtracting two nearly equal corrections, put $h=1\/q$, $u=s^2\/(4σ)$ and write
$ A &= (9-10σ^2+9σ^4)/(8σ^(7\/2)), quad B=(4σ+2p s+p^2 q)/(4σ^(3\/2)), \
  R-1+1/(q-1\/4) &= A-1-((B-1)h)/(1-u h)-((u-1\/4)h^2)/((1-u h)(1-h\/4)). $
With $z=e^(-2q)$ use $σ=(1-z)\/(1+z)$ and $p=4z\/(1+z)^2$. Outward interval arithmetic at 75 decimal places on $[2,3]$ and $[3,8]$, with respective cell widths $1\/10000$ and $1\/500$, bounds the absolute error by $0.00588325$ and $0.00306991$. For $q⩾8$ use $0⩽h⩽1\/8$, $0.9999997⩽σ⩽1$, $0⩽p⩽5 times 10^(-7)$ and $0⩽p q⩽4 times 10^(-6)$ since $4q e^(-2q)$ decreases. Using $p(p q)$ for $p^2 q$ gives a bound of $0.000001842$ on this last interval.

When the group is about as long as the depth or shorter, apply @return-fraction to each component of $abs(U)^2$ with $0<abs(k_m)≪κ$. Each loses its own fraction, at least that of a long group. No single value of $λ$ represents them all.

== Can the whole focus be trusted? <limits>

Take a hundred-metre carrier and a modulation spanning 24 wavelengths. Then $κ L_0=24$ makes the period $2π$ of the computation correspond to 2400 metres. Its wavenumber is $k_m=κ\/24$. In an ocean 4000 metres deep the returning water takes 4 per cent of the focusing of this initial modulation by @return-fraction, rising above 10 per cent from the third harmonic onwards at the focus, and in a sea of 100 metres it would take 17 per cent. Choose $ε$ from @scale so that this modulation has $K=k_m L_0=1$. The program below evolves the opening wave, shifts to the frame travelling at group speed $c_g$, reconstructs the first harmonic of @elevation and checks both small parameters at the focus. The surface at that moment stands in @fig-packet.

#drawing("packet",placement:none,width:99%,caption:[The first harmonic at time #number("time") in envelope units. The dashed curves give $±a abs(ψ)$, the solid curve gives @elevation with the computed complex phase. Distances are measured from the centre travelling at group speed.]) <fig-packet>

#example("water")

For a fixed gauge at $X$ use $x=(X-c_g T)/L_0$ modulo the dimensionless period $2π$, sum @series there and conjugate before multiplying by the carrier phase. After about 4.85 hours the group centre has travelled 109.091 km. Its position within the 2.400 km period is 1.091 km, and the envelope amplitude reaches 1.28 m. The highest crest of 1.27 m lies 19 m ahead of the centre. The deepest trough lies 49.5 m behind the crest and 30.5 m behind the centre. The crest-to-trough wave height has risen from 0.95 m to 2.51 m. A crest need not fall at the maximum of the envelope. This first-order reconstruction leaves out the phase-locked higher harmonics of the carrier that sharpen crests and flatten troughs, reviewed in #cite(<Craik2005>,supplement:[pp. 30–32, Eq. (4b)]), the induced mean flow and mean-surface depression (set-down) beneath the group, see #cite(<Longuet-Higgins1962a>,supplement:[p. 490]), higher-order envelope asymmetry, and breaking, with deep-water periodic waves bounded near $κ a≈0.44$ as computed in #cite(<Williams1981>,supplement:[p. 140]).

*Check both small quantities again.* The initial $ε≈0.0295$ becomes a local estimate $ε max abs(ψ)≈0.0805$. The relative root mean square offset
$ 1/(κ L_0) sqrt((sum_j k_j^2 abs(a_j)^2)/(sum_j abs(a_j)^2)) $
rises from $0.000295$ to $0.0722$. About eleven per cent of the action at this instant has offsets exceeding a tenth of the carrier wavenumber. Check the model again if the band broadens or the train steepens. Grid refinement cannot restore omitted physics or predict breaking.
