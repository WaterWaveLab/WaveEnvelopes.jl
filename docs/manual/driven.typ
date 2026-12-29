// Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
#import "/WaterWaveDocs/manual.typ": *
= What enters and leaves a sea? <drift>

Growth and damping act on the coefficient itself, following the modal forcing and dissipation framework of #cite(<Majda1997>,supplement:[p. 16, Eq. (2.11)]) and #cite(<Zakharov2001>,supplement:[p. 591, Eq. (12.1)]). A gain $r_j$ and a loss $γ_j$, both nonnegative, give a net amplitude rate $ρ_j=r_j-γ_j$. Add independent complex noise of real strength $σ_j$. The equation in the Itô stochastic convention of #cite(<Gardiner2004>,supplement:[pp. 83–84 and 93–95, Sections 4.2.1 and 4.3.1]) is
$ dif a_j=(-i G_j+ρ_j a_j)dif t+σ_j dif W_j. $ <forced>
Each $W_j$ has independent real and imaginary Brownian parts, each of variance $t/2$, so that
$ bb(E) abs(W_j (t))^2 = t. $
The units of $σ_j$ are those of $a_j$ divided by the square root of time. A growth term alone leaves a zero initial field unchanged.

== Two exact balances

Let $cal(L)Y$ be the instantaneous conditional mean rate of $Y$ given the present state, obtained from Itô's formula as in #cite(<Gardiner2004>,supplement:[p. 96, Eqs. (4.3.17)–(4.3.18)]). The call #name("budget") evaluates
$ cal(L)cal(A) &= 2 sum_j ρ_j abs(a_j)^2+sum_j σ_j^2, \
  cal(L)cal(H) &= 2 sum_j ρ_j "Re"(overline(G_j)a_j)
  +sum_j σ_j^2 (ω_j+2λ s_j^2 ⟨abs(φ)^2⟩_x). $ <balances>
#proof[The conservative drift cancels by @proof-grid. The remaining deterministic terms follow from @action and @gradient with variation $ρ_j a_j$. Apply the multivariate differential to the real and imaginary parts of all retained coefficients. The terms linear in the noise increments have zero conditional mean. Each real second derivative contributes one half times the variance rate $σ_j^2/2$. Mixed increments vanish in mean by independence.

For $a_j=ξ+i η$ the sum of second derivatives of $ξ^2+η^2$ is four. This gives the entire noise term of the action and the $ω_j$ part of the energy. At each position $φ$ is a fixed offset plus $s_j e^(i k_j x) a_j$. The two real coordinate directions therefore rotate and scale by $s_j$, multiplying the Laplacian by $s_j^2$. In field coordinates $u,v$ the second derivatives of $(u^2+v^2)^2$ are $12u^2+4v^2$ and $4u^2+12v^2$. The sum is $16 abs(φ)^2$. Multiply by $λ/2$, by $s_j^2 σ_j^2/4$ and take the spatial mean to obtain the last term.]

In either row the missing stochastic increment along a single trajectory is $2 "Re" sum_j overline(Z_j) σ_j dif W_j$ with $Z_j=a_j$ or $G_j$. The formulas hold locally, and in expectation over a finite interval when the integrals are integrable and the stochastic integral has zero mean. Without noise they hold pointwise in time. At stationarity with these moments finite the expected gain equals the expected loss.

*Why multiply before squaring?* By @action applied to $φ$, the quartic contribution of noise to @balances is
$ 2λ (norm((s_j a_j)_j)_2 norm((s_j σ_j)_j)_2)^2. $
A large filtered noise can accompany a very weak wave. Take one wave with $s_j=2^80$, $σ_j=1$, $a_j=2^(-100)$ and $λ=1$. In single precision the squared noise norm overflows. The product of the norms is $2^60$, so the answer $2^121$ fits. Likewise the quadratic input uses $(ω_j σ_j)σ_j$ since $σ_j^2$ alone can underflow to zero in finite precision. These orders of multiplication help when the intermediate products themselves fit.

The net deterministic rate forms $r_j-γ_j$ on each wave before summation. If one wave has equal gain and loss of $2^60$ and a second has unit gain alone, both with unit action, the deterministic action rate is two. Subtracting the separately rounded totals in double precision gives zero. Cancellation across different waves can still cost digits.

== When has a mean settled? <windows>

Start at rest and drive the four waves $±2,±3$ in the following sea. The first printed line gives both inputs at rest, when only the noise can feed the wave. The second gives an arithmetic mean of the conditional net action rate on one path. A single trajectory has no reason to give zero.

#example("noise")

#drawing("balances",placement:none,width:92%,caption:[Gain from noise and growth against loss to damping, with step $1\/32$. Each pair averages ten time units and is offset horizontally for clarity. Bars give one standard error of the mean over 32 independent starts. The first interval includes the initial growth from rest.]) <fig-balances>

@fig-balances sets the gain against the loss. In @balances the gain uses $r_j$ in place of $ρ_j$ and includes the noise term. Compute the loss with $γ_j$ and no noise. The library gives the pieces as `growth`, `noise` and `damping`. The fields `action` and `energy` at the top level are the net rates. For an indefinite energy even the damping contribution labelled loss can be negative. Check action first.

A useful waiting time depends on the slowest relevant process. Here the smallest damping rate is $0.15$ and the driven waves have net decay rates above $0.12$. Discarding twenty units allows several decay times for the power of a free wave. Interactions can take longer. We check the choice by looking for drift in successive windows and by comparing the size of the change with the variation between independent starts.

== What does a residual measure? <residual>

For a quantity $Y$ and a window from $t_1$ to $t_2$ form one residual per trajectory,
$ e_Y = (Y(t_2)-Y(t_1))/(t_2-t_1)
     - 1/(t_2-t_1) integral_(t_1)^(t_2) cal(L)Y dif t. $
Its expectation is zero for the exact evolution under the moment conditions above, even during filling. Keeping the endpoint term separates the balance check from the question of stationarity. Omitting it tests a further hypothesis, that the ensemble mean has stopped changing.

#figure(kind:table,placement:none,numbers-table("rates",compact:true),caption:[Two balances on times 20 to 100. Each entry averages 32 paths with seeds 1 to 32. The last column measures the standard error of the residual.]) <rates>

@rates gives the two residuals for two steps. We use trapezoidal integration on samples a quarter unit apart. For $m$ independent residuals with common variance, the variance of their mean is that variance divided by $m$, since cross covariances vanish. Estimate its square root by
$ sqrt((sum_(l=1)^m (e_l-overline(e))^2)/(m(m-1))). $
Compute the residual before its uncertainty, since gains, losses and endpoints on one path are correlated. The two residuals at each step are smaller than one estimated standard error. This leaves room for bias from both the step and the sampling interval. Repeat with closer samples to test the quadrature.

#figure(kind:table,placement:none,numbers-table("windows",compact:true),caption:[The later half against the earlier half after filling, with step $1\/32$. Each error refers to the quantity on its left. The outer loss counts only action dissipated outside the four driven waves.]) <blocks>

@blocks compares the two halves of the time after filling. The outer loss is $2 sum_(j " outside") γ_j abs(a_j)^2$. Unlike total loss it depends strongly on which waves receive action from the interaction. Subtract the earlier mean from the later one on each path before computing the last row. Neighbouring times on one trajectory are generally correlated. Counting them as independent can make the uncertainty too small.

As a rough check, add twice the standard error to the absolute change. For a tolerance of $0.03$ in action this passes. For $0.001$ in outer loss the evidence is still insufficient. This check assumes no further slow trend.

Decide first how much change matters. If a late window still drifts, lengthen the run. If the uncertainty exceeds the requested accuracy, add independent starts. Halve the step and compare the observable itself before accepting its mean. The same seed with a different step does not by itself give the same Brownian path.
