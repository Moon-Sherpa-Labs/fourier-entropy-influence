# Weighted thresholds and several transitions

All signs here are on the finite uniform cube, with [the Walsh and influence conventions of HITS](HITS.md). Use nats. A linear threshold sign takes one sign on $\{\sum_i w_i X_i\ge\theta\}$ and the other on its complement, or uses a strict cut. Coefficients are real. A tie must receive a common specified value.

## 1. A bound on every group of variables

For $A$ a set of coordinates let $X^{(A)}$ keep the exterior $X_{A^c}$ and resample all of $A$ independently. Then for any sign
$$
 V_f(A)=\sum_{S:S\cap A\ne\emptyset}\widehat f(S)^2
       =\mathbb E\operatorname{Var}(f\mid X_{A^c})
       =2\Pr(f(X)\ne f(X^{(A)})).
$$
Averaging over $A$ removes exactly the displayed labels, so the first identity follows by Parseval. The second uses two conditionally independent copies.

For a linear threshold $f$ with $\mu_i=\Pr[f(X)\ne f(X^{\oplus i})]$,
$$
       V_f(A)\le 2\sqrt3\,
          \frac{\sum_{i\in A}|w_i|\mu_i}{\|w_A\|_2}
              \le 2\sqrt3\,\|\mu_A\|_2.                           \tag{1}
$$
A zero denominator has zero left side and we use zero in the middle. Flip input signs and, if necessary, the output so the threshold is increasing with nonnegative weights. These operations preserve all squared coefficients and the influences. Fix the exterior. Write $T=\sum_{i\in A}|w_i|X_i$, $\sigma=\|w_A\|_2$, and $\tau$ for the threshold after absorbing the fixed terms. Constant restrictions satisfy the inequality directly.

On a nonconstant restriction put $p=\Pr(f=1)$ and $v_*=4p(1-p)$. Let $a=\mathbb E(T-\tau\mid f=1)$ and $b=\mathbb E(\tau-T\mid f=-1)$. These are nonnegative, including when a level ties. Symmetry of $T$ and the triangle inequality give
$$
 a+b\ge p a+(1-p)b=\mathbb E|T-\tau|\ge\mathbb E|T|
                                            \ge \sigma/\sqrt3 .
$$
For the last step, $\mathbb ET^4=3\sigma^4-2\sum_{i\in A}w_i^4$ by expansion and $\mathbb E T^2\le(\mathbb E|T|)^{2/3}(\mathbb E T^4)^{1/3}$ by Hölder. Now
$$
 \sum_{i\in A}|w_i|\mu_i^{\rm face}
       =\mathbb E fT=\tfrac12 v_*(a+b).
$$
The first equality holds because each increasing signed half-difference is the edge-change indicator. The second is the two-cell covariance identity using $\mathbb E T=0$. Thus $v_*\le2\sqrt3\sum_{i\in A}|w_i|\mu_i^{\rm face}/\sigma$. Average over exteriors, **with the same weights in every face**, then use Cauchy–Schwarz to prove (1).

Applying [HITS (3)](HITS.md) with $b_i=\mu_i$ gives
$$
 \boxed{\quad H(f)\le[4+\ln(36(2\sqrt3)^3)]I(f)\le12 I(f).\quad}     \tag{2}
$$
Indeed $36(2\sqrt3)^3<1728<(8/3)^8<e^8$. No enumeration or restriction on dimension, weight ratios, margin or bias of the output is used. Constants and dummy bits are included.

## 2. Several cuts and cancellation

Take signs $g_1,\ldots,g_r$, $r\ge1$, each satisfying the last estimate in (1) for its own influences, and let $f$ be any Boolean sign of their outputs. Put $b_i=\sum_j\mu_i(g_j)$ and $B=\sum_j I(g_j)$. Pointwise comparison on an edge gives $\mu_i(f)\le b_i$. Under resampling $A$, any output change requires a factor change. Hence
$$
 V_f(A)\le\sum_j V_{g_j}(A)\le 2\sqrt{3r}\,
                 \left(\sum_{i\in A}\sum_j\mu_i(g_j)^2\right)^{1/2}
                   \le 2\sqrt{3r}\,\|b_A\|_2.
$$
This yields
$$
          H(f)\le(12+\tfrac32\ln r)B.                             \tag{3}
$$
If the factors are thresholds with the **same absolute weight vector**, even with different input flips and thresholds, sum the middle expression of (1) before Cauchy–Schwarz. This removes $\sqrt r$ and gives $H(f)\le12B$.

For a product $f=\prod_j g_j$, let $N_i$ count the factors changing under flip $i$, and $N_A$ count the factors changing between the two resampled endpoints. The exact equalities are
$$
 \begin{aligned}
  I(f)&=B-2\sum_i\mathbb E\lfloor N_i/2\rfloor,\\
  V_f(A)&=\sum_j V_{g_j}(A)-4\mathbb E\lfloor N_A/2\rfloor .
 \end{aligned}                                                    \tag{4}
$$
Indeed an endpoint disagreement has indicator $N-2\lfloor N/2\rfloor$. This retains the cancellations in resampling even when no single edge changes twice. There is no entropy subadditivity assumption on factors with shared variables.

Consequently for a product of such common-weight cuts with pairwise disjoint changing edges, $H(f)\le12 I(f)$, with no dependence on the number of factors. This includes a sign profile on the distinct values of a weighted sum if **every cube edge crosses at most one profile transition**. Use a single threshold at each transition between consecutive attainable values, then take their product up to overall sign. Constant profiles need no factor. More generally if every edge crosses at most $k$ transitions and every positive crossing count is odd, $B\le k I(f)$.

On equal weights an edge always crosses at most one transition. The earlier [common comparison with exact remainder](../mixtures/COMMON.md) and [sharp symmetric result](../mixtures/MAXIMUM.md) are stronger there. On arbitrary weights, even two different cuts can change the same edge. For example an interior one-point exception on an injectively ordered cube has many cancelling changes across a cut near the middle. [Failures](FAILURES.md) gives explicit counts. Arbitrary profiles of an injective linear score include every sign, so (4) is an essential limitation.
