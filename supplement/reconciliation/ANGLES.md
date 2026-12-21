# An exact comparison for fields with a common angle between distinct outputs

This continues the [two-vector calculation](TRACE.md). It is a written deduction from [ROUNDING](../vector/ROUNDING.md) and the [partition identity](../vector/COARSENING.md). It does not determine the unrestricted first-power constant or give a finite upper bound on the Boolean constant.

Let $C_*$ be the sign supremum in bits. Consider nonconstant unit-vector fields whose distinct values have pairwise common angle $\theta\in(0,\pi]$. Let $C_J^{\rm eq}(\theta)$ and $C_V^{\rm eq}(\theta)$ be the first-power entropy suprema divided by angular and chord cost respectively, over this class across all input dimensions and all feasible alphabet sizes. A superscript $2$ in place of $\rm eq$ will restrict to two values. Then for $\pi/2\le\theta\le\pi$,
$$
 \boxed{\begin{aligned}
  C_J^{\rm eq}(\theta)=C_J^{2}(\theta)&=
              \frac{\pi\sin^2(\theta/2)}{\theta}C_* ,\\
  C_V^{\rm eq}(\theta)=C_V^{2}(\theta)&=\sin(\theta/2)C_* .
 \end{aligned}}                                                    \tag{1}
$$
Here the superscript $2$ indicates alphabet size. For $0<\theta\le\pi/2$, $C_V^{\rm eq}(\theta)\le C_J^{\rm eq}(\theta)\le C_*$. In particular at $2\pi/3$ the multiplier $9/8$ is exact **for the first supremum with that angle fixed**, with the possibility of infinite values. It is not an individual entropy ratio.

## Proof

The inverse images form an ordinary partition. Use its squared law $Q$ and energy $I(Q)$, half the sum of label-change probabilities. Write $r=\cos\theta$, $\lambda=1-r$. For $m$ distinct outputs, their Gram matrix is $(1-r){\rm Id}+r\mathbf1\mathbf1^t$, so feasibility requires and suffices that $r\ge-1/(m-1)$. In particular two outputs always work. Since equal labels give kernel value 1 and unequal labels value $r$, for any positive integer $l$ we have
$$
 q_l=r^l\delta_0+(1-r^l)Q,\qquad
 I_1=\lambda I(Q),\qquad
 J=(2\theta/\pi)I(Q),\qquad V=2\sin(\theta/2) I(Q).
$$
The first expression is a probability law by the tensor definition even for $r<0$. At negative $r$ and odd $l$ it must not be treated as a convex mixture.

When $r\le0$, $Q=\lambda^{-1}q_1+(1-\lambda^{-1})\delta_0$ **is** a convex mixture. Thus $H(q_1)\le\lambda H(Q)\le\lambda C_* I(Q)$. This gives both upper bounds of (1). Conversely for any sign $f$ take two output vectors as in TRACE. Then $q_1=(1-\lambda/2)\delta_0+(\lambda/2)p_f$. Concavity gives $H(q_1)\ge(\lambda/2)H(f)$. As $I(Q)=I(f)/2$, taking suprema gives both lower bounds without assuming any maximizer. Only the partition comparison is needed for (1).

For $0\le r<1$, $t_l=1-r^l$ increases to one. The law $Q$ has $Q(S)\le Q(0)$ since each indicator coefficient has magnitude at most the cell mass. Therefore $H((1-t)\delta_0+tQ)$ is nondecreasing on $[0,1]$. For $t>0$ its derivative is
$$
  \sum_{S\ne0:\,Q(S)>0} Q(S)
       \log_2\frac{1-t+tQ(0)}{tQ(S)}\ge0 .
$$
It follows that every $H(q_l)\ge H(q_1)$. Apply the odd-power identity of ROUNDING (1) with weights summing to one to conclude $H(q_1)\le C_* J$. Finally $V\ge J$. This last argument is restricted to the stated common-angle hypothesis.

## Optimizing the comparison

Put $\gamma(\theta)=\pi\sin^2(\theta/2)/\theta$. In $(0,\pi)$ the derivative has the sign of $\theta-\tan(\theta/2)$. That difference increases up to $\pi/2$ then decreases strictly to $-\infty$. It is positive at $2\pi/3$ since $2\pi/3>\sqrt3$. Thus the unique maximizing angle $\theta_0$ lies strictly between $2\pi/3$ and $\pi$, and
$$
 \sup_\theta C_J^{\rm eq}(\theta)=\gamma(\theta_0) C_*,
 \qquad \gamma(\theta_0)>9/8,\qquad
 \sup_\theta C_V^{\rm eq}(\theta)= C_* .
$$
At $\theta_0$ only two distinct outputs are feasible. With at least three values $\theta\le2\pi/3$ and the upper comparison is at most $(9/8)C_*$. The proof above uses two values for the lower direction.

The exact factor for a common angle says nothing about whether allowing unequal angles increases the unrestricted supremum further. The quadratic cost $I_1$ cannot uniformly replace $J$ for small angles even with two outputs, as [ROUNDING §5](../vector/ROUNDING.md) shows. The entropy monotonicity argument for nonnegative common inner products also cannot be applied to negative inner products.

## Fixing the exact number of values

The lower direction in (1) persists even if an exact feasible number $m\ge2$ of values is required. Fix two of the values and a sign on $n$ inputs. Append $b$ ignored bits. At $m-2$ distinct input vertices insert the other values, one at each. For sufficiently large $b$ both original values still occur. The changed fraction is $\epsilon=(m-2)2^{-n-b}$. Both edge costs change by at most $2(n+b)\epsilon$, since a changed endpoint is necessary and the cost per oriented edge is at most one. The squared spectral laws change in total $\ell^1$ distance by at most $4\sqrt\epsilon$ by Parseval and Cauchy–Schwarz applied to the difference of squared norms. Project to the original $n$ frequency bits. Their marginal entropy converges to the original entropy by continuity on a fixed alphabet, and the full entropy is at least this marginal entropy. Thus the limiting lower ratio is at least the original two-valued ratio. This proves the assertion, without assuming continuity uniform in dimension. In particular the supremum for common-angle fields using **at least three** values is exactly $(9/8)C_*$ for the angular ratio. Use three outputs forming a regular triangle at $2\pi/3$ for the lower bound.
