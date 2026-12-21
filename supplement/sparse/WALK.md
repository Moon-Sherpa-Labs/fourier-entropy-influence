# Information shared with a walk on the input cube

Use a real normalized polynomial $P$, the law $p_s=a_s^2$ of its frequency label $S$, entropy $H$ in nats and degree moment $I$. The Gaussian observations have the same marginal law as those in [GAUSSIAN](GAUSSIAN.md). The random walk below lives on the **input** cube. It has independent fair initial coordinates when $P$ is a Boolean sign.

## 1. Finite experiment

Choose a deterministic finite schedule $(i_j,h_j)_{1\le j\le M}$ of coordinates and positive time increments. The reference observation experiment draws $S$ once and, at each step $j$, reports $Y_j=\sqrt{h_j}\mathbf1_{i_j\in S}+N_j$ with independent fresh standard normal noise. Let $W=\mathsf I(S;Y_{1:M})$. In a second experiment couple the observations to a walk $X^0,\ldots,X^M$ as follows. The second experiment need not draw $S$. Only its observation law is required to agree.

* Initially $X^0$ has density $P^2$ with respect to the uniform cube. After any history of observations use the normalized real polynomial $F$ whose coefficients have the original signs and squared magnitudes equal to the posterior probabilities of the labels. Initially $F=P$.
* At the next step $(i,h)$ flip input coordinate $i$ independently with probability $(1-\rho)/2$, $\rho=e^{-h/8}$. Call the resulting point $x$. Write $F(x)=a+b$, where $a$ is the sum of terms omitting $i$ and $b$ the sum of terms containing $i$, **including** the current sign $x_i$.
* Draw the report $z$ from the standard normal law $Q$ multiplied by the density
$$
                \frac{(a+b e^{l/2})^2}{a^2+b^2+2\rho ab},
       \qquad l=\sqrt h z-h/2 .                                     \tag{1}
$$
Use any convention on zero-probability states with both $a,b$ zero. Report $Y_j=z$ and update $F$ by multiplying the coefficients containing $i$ by $e^{l/2}$ and normalizing in squared norm.

The density integrates to one because $\mathbb E_Q e^l=1$ and $\mathbb E_Q e^{l/2}=\rho$. Conditional on the preceding reports, the old point has density $F^2$ by induction. Just after the flip its density is the denominator of (1). Multiplying by (1) and summing over the cube gives $1-\pi_i+\pi_i e^l$ by orthogonality, where $\pi_i$ is the prior at this step given the preceding reports. This is exactly the reference report density. Conditional on the appended report the point now has density equal to the square of the updated polynomial, proving the induction. The walk itself has the stated independent flip transitions regardless of past reports.

Define
$$
                 J=\mathsf I(X^{0:M};Y_{1:M})
$$
in this second experiment. We prove $J\le W$ for every finite schedule, with an exact nonnegative remainder. On splitting each step into successively finer steps at the same site, $W$ is unchanged and $J\to W$. These statements do not assert a Markov chain through the original $S$.

## 2. Exact finite gap

Within each step interpolate the Gaussian observation for an elapsed time $r\in[0,h]$. Use the polynomial $F$ at the beginning of the step. For a uniform auxiliary input $x$ and an independent standard normal $N$ put
$$
  A=a^2,\quad B=b^2 e^{\sqrt r N-r/2},\qquad \delta=1-e^{-(h-r)/4}.
$$
Take expectations over previous reports with their actual law and over this independent pair. Then
$$
 \boxed{\quad W-J=\frac12\sum_{j=1}^M\int_0^{h_j}
     \mathbb E\,D_\delta(A,B)\,dr,\quad
   D_\delta(A,B)=\frac{\delta AB(A+B)}{(A-B)^2+4\delta AB}.\quad}    \tag{2}
$$
Zero branches and the immaterial terminal value at $\delta=0$ are set to zero.

To prove (2), use the chain rule in the reports. Given the past reports, the current input point suffices among the whole path for the new report, since future flips use independent randomness. The common expected log density of the next report relative to $Q$ cancels between $W$ and $J$. In $W$ the conditional mean log density given the label is $h\pi_i/2$. In $J$ the other term is
$$
       \mathbb E_x \operatorname{Ent}_{z\sim Q} (a+b e^{l/2})^2 .
$$
Here the denominator in (1) is also the predicted law of $x$ relative to uniform, so the expectation in the display is uniform.

For fixed $a,b$ interpolate the density. Write $v=b e^{(\sqrt r N-r/2)/2}$, $\gamma=e^{-(h-r)/8}$ and $L_r=a^2+v^2+2\gamma av$. At zero it is the denominator of (1), at $h$ it is the numerator. As a function of the log likelihood $w=\sqrt r N-r/2$, $L_r$ satisfies
$$
  \left(\partial_r+\tfrac12\partial_{ww}-\tfrac12\partial_w\right)L_r=0,
                     \qquad \partial_w L_r=v^2+\gamma av.
$$
Thus Gaussian integration by parts or differentiation of the normal density gives
$$
       \frac{d}{dr}\mathbb E L_r\ln L_r
                    =\tfrac12\mathbb E (v^2+\gamma av)^2/L_r .
$$
For $0<r<h$ positive denominators off the null branch follow from $\gamma<1$. On compact subintervals the lower bound $L_r\ge(1-\gamma)(a^2+v^2)$ gives at most polynomial times exponential growth in $w$ for differentiation. The right side is bounded by $\mathbb E v^2/2=b^2/2$ by completing the square. The endpoint expectations are continuous by domination using $|s\ln s|\le1+s^2$. Integrating gives the entropy in the previous display.

Subtract from $h b^2/2$, whose input average is $h\pi_i/2$. The difference in integrands, apart from $1/2$, is
$$
                 v^2-(v^2+\gamma av)^2/L_r
                     =(1-\gamma^2)a^2v^2/L_r .
$$
Average the two choices of input sign $x_i$ to get exactly $D_\delta$. This proves (2).

## 3. Refinement, fixed increments and endpoints

At positive elapsed time the two reports obtained by splitting any step combine by the Gaussian rule in [DEFICIT](DEFICIT.md). The posterior, and all normalized coefficient signs and magnitudes, depend only on the combined reports. In (2) one may therefore use $A,B$ from the original polynomial evaluated at the current vector of cumulative times, with **reference** Gaussian radii and fair signs as in [REAL_GAUSSIAN](REAL_GAUSSIAN.md). Indeed the past density cancels the normalization by homogeneity of $D_\delta$ of degree one, and independent log likelihoods add. This also applies to the minimum of the squared amplitudes $\min(A,B)$ and to the kernel $k(A,B)$ there.

The kernel $D_\delta$ increases with $\delta$ and
$$
             0\le D_\delta(A,B)\le D_1(A,B)=AB/(A+B)\le\min(A,B).
$$
On refining a step, the remaining time to the next end of a step only decreases at each intermediate time. Hence $J$ increases weakly. For each positive own time the probability of $A=B>0$ is zero by the continuous own Gaussian radius, and elsewhere $D_\delta\to0$ as $\delta\to0$. Domination by the mean of $\min(A,B)$, integrable even along an infinite path by REAL_GAUSSIAN (1), proves the refinement assertion. Every finite schedule can be extended to such a path. For a countable schedule sending all times to infinity define $J$ as the limit on prefixes, which exists by the chain rule and $J\le W\le H$. Then $W\to H$ by Gaussian decoding. Refining this entire schedule with mesh tending to zero gives $J\to H$, again by dominated convergence.

There is a bound even without taking a fine mesh. Suppose each step has the same length $h>0$, the order is deterministic and each site occurs infinitely often. Write
$$
                 \alpha(h)=\frac4h(1-e^{-h/4}).
$$
Then for every real unit polynomial
$$
                \boxed{\quad |J-\alpha(h)H|\le104 I .\quad}         \tag{3}
$$
In particular for signs one can take $h=4$, so the coefficient is $1-e^{-1}$. A dimension-free bound on $J/I$ at that one step size and for one chosen such order per sign would imply FEI. No such bound is proved here.


To verify (3) put $m=\min(A,B)$, $z=m/\max(A,B)$ off the zero branches. Then
$$
 D_\delta-\delta m=
    \frac{m\delta z(3-4\delta-z)}{(1-z)^2+4\delta z},\qquad
      |D_\delta-\delta m|\le mz\le3(k(A,B)-m).
$$
For the negative sign of the numerator use $4\delta+z-3\le1+z$ and the denominator at least $\delta(1+z)^2$. For the positive sign subtract $\delta(3-4\delta-z)$ from the denominator. What remains is
$4\delta^2+(5z-3)\delta+(1-z)^2\ge 4\delta^2-3(1-z)\delta+(1-z)^2\ge0$.
The last bound by $k$ follows from the first two terms in the positive series for $\operatorname{atanh}$. Thus replacing $D_\delta$ in (2) by $\delta m$ costs at most $75I$ after integration, by (1) and (4) of REAL_GAUSSIAN and $T(P)\ge0$.

Let $V_i$ be the expected posterior variance at the current cumulative times. In the integrals with the current direction $i$, replacing $\mathbb E m$ by $V_i$ costs at most $27I$ including the factor $1/2$. In fact both are bounded above by the expected smaller posterior probability of the bit. Half its integral is at most $H+I$ by (7) there with shift zero. The half integrals of $\mathbb E m,V_i$ are at least $H-25I,H$ respectively. The two differences therefore cost at most $26I$ and $I$ in total, even with the multiplier $\delta\in[0,1]$.

Finally $V_i$ is nonincreasing along the entire path by conditional variance, starting at most at $\mu_i$. Within one step $\delta$ has average $1-\alpha(h)$ and the integral of the negative part of $\delta-(1-\alpha(h))$ is at most $\int_0^h e^{-(h-r)/4}\,dr\le4$. Subtract the value of $V_i$ at the end of the step, which does not change its integral against this centered multiplier. The absolute error is at most four times the drop in $V_i$ on that step, since both signs of the multiplier have equal absolute integral. Sum the drops over the disjoint steps testing $i$ and then over $i$, charging at most $2I$ including the factor $1/2$. Since $\tfrac12\sum_i\int V_i\,dt_i=H$, this proves (3).

## 4. What the coupling distinguishes

The finite experiment only needs Gaussian draws and changes of sign of individual inputs. For a fixed prefix and a Boolean sign, the last point is uniform and
$$
 \mathsf I(X^M;Y_{1:M})=\mathbb E T(P_Y)\le2 I
$$
by the conditional two-point bound. The observations contain information about the **whole** path beyond this. For a one-site real polynomial with equal constant and linear amplitudes the conditional law in (1) even vanishes at an isolated report for the negative choice of input. No positive lower bound on the conditional density is used.

The information about a single point cannot simply be substituted for $J$. Even a sign on two bits exceptional at one input has $H=2\ln2$ and $\mathbb E T(P_Y)\to0$ as the observations become complete, while $J$ tends to $H$ in the fine schedule limit. In the unrestricted real-polynomial setting the normalized sum of $n$ singleton characters gives $I=1$, $H=\ln n$. By (3) its fixed-step path information is unbounded with $n$. Its initial law on the input cube fails the required uniformity. Exploiting that initial uniformity remains a problem.


## 5. A multiplicative bound for signs, with no additive error

For any finite schedule of steps of lengths at most $h_*=8\ln2$, $\delta\le3/4$. Since $D_\delta$ increases in $\delta$,
$$
 D_\delta(A,B)\le D_{3/4}(A,B)=\tfrac34 m\,\frac{1+z}{1+z+z^2}
                                 \le\tfrac34 m\le\tfrac34 k(A,B).
$$
In (2) the integral of $k/2$ on the same schedule is $G_R(\mathrm{end})-G_R(0)$ by [REAL_GAUSSIAN §1](REAL_GAUSSIAN.md). For a sign $G_R(0)=0$ and $G_R(\mathrm{end})\le W$ because the conditional entropy of the squared posterior polynomial is nonnegative. Consequently for **every prefix**
$$
              \boxed{\qquad W/4\le J\le W .\qquad}                  \tag{4}
$$
This also works on infinite schedules by taking limits. In particular one can take the deterministic cyclic order with **all** steps of length $8\ln2$, so the independent input flip probability is exactly $1/4$. Then $H/4\le J\le H$. The normalization is ordinary mutual information in nats, without division by the number of steps. A common finite constant for $J/I$ on these walks would suffice. This statement has no such constant.

At fine meshes the relative comparison is uniform in the sign and dimension. If each step has $1-e^{-h_j/4}\le\epsilon<1$, then
$$
    0\le W-J\le\max\{2\sqrt{\epsilon},\,8/\ln(1/\epsilon)\}\,W .
$$
Indeed for $z\le1-\epsilon^{1/4}$ the denominator of $D_\delta/m$ is at least $\sqrt\epsilon$. Otherwise $k/m=\operatorname{atanh}(\sqrt z)/\sqrt z\ge\tfrac12\ln(1/(1-z))\ge\tfrac18\ln(1/\epsilon)$. Use $D_\delta\le m$ in the second case and integrate as before. The point $z=1$ with positive amplitudes has measure zero in the integrated kernel. The real polynomial with constant and linear coefficients both $1/\sqrt2$ has a nonuniform initial point, so the zero-initial-entropy argument in this section does not apply to it.
