# Spectral filters, exact cases and an obstruction

Use the mean-absolute product rate $r_1$, the squared-error rate $r_2$ and the minimum-entropy constant $C_{\min}$ in [BRIDGE](BRIDGE.md). The estimates here are lower comparisons. They are tests of potential proofs via the two rates, with no universal upper bound implied.

## 1. A general two-coefficient lower bound

Fix a Fourier label $R$ of a sign $f$, write $a_S=\widehat f(S)$, $p=(1-|a_R|)/2$ and $b=\max_{S\ne R}|a_S|$. If $0<p<1/2$, then
$$
                     r_1(f)\ge 2(3p-2p^2)\log_2(1/b).
 \tag{1}
$$
One useful choice of $R$ is a largest coefficient. In that case $b$ is the next largest magnitude, counting ties. Multiplication by a character or a constant sign preserves both rates, since it only permutes the coefficient magnitudes, also for products. Make this change so that $R$ becomes the origin and $\mathbb E f=1-2p$.

On each block condition on $J=\mathbf1_{\{f=-1\}}$. For a nonempty label $S$,
$$
 \mathbb E[\chi_S\mid J=1]=-a_S/(2p),\qquad
 \mathbb E[\chi_S\mid J=0]=a_S/[2(1-p)].
$$
Hence the mean absolute value of this conditional mean is $|a_S|$. Each nonempty block of a product character therefore contributes a factor at most $b$ after conditioning on the whole vector of $J$'s. The blocks are independent. The contribution of characters with more than $d$ nonempty blocks to the conditioned approximant is at most $b^{d+1}\|h\|_A$ in mean absolute value. The others give a polynomial of degree at most $d$ in the event indicators. Symmetrizing across the blocks leaves a polynomial of that degree in the binomial count and cannot increase the error to $(-1)^K$.

The necessary part of [the degree theorem](PARITY.md) now proves (1) by the argument in §2 of [RARE](RARE.md). If $p=0$, the target is a character and its rate is zero. At $p=1/2$ a nonempty spectrum exists away from $R$ and the elementary minimum-entropy bound gives (1) with multiplier one. None of the conditional divisions above is needed at $p=0$.

**Consequence for a weaker problem.** For $f_r$ flipping one point, $b=2p$ and $I(f_r)=2rp$, $p=2^{-r}$. By (1) and the rate-to-Boolean rounding argument,
$$
        C_{\min}\ \ge\ (3-2^{1-r})(1-1/r)\quad(r\ge2),
        \qquad C_{\min}\ge3 .
$$
This refers to signs extracted in growing dimensions, not the minimum entropy of a single point flip. It is a lower bound for the weaker problem. No claim about its priority or the sharp constant is made.

## 2. An exact decomposition criterion

Suppose $f=\sum_j u_j$ for finitely many real functions with $f(x)u_j(x)\ge0$ at every input. Write $\pi_j=\mathbb E[f u_j]$. These are nonnegative and sum to one. If there are positive numbers $R_j$ satisfying
$$
             \sum_j R_j|\widehat u_j(S)|\le1
                         \quad\text{for all }S,
 \tag{2}
$$
then $r_1(f)\ge 2\sum_j\pi_j\log_2 R_j$.

Indeed in the expansion of $F_m$ keep only tuples with $\sum_i\log_2 R_{j_i}\ge m(L-\delta)$, where $L$ is the $\pi$-mean of the logarithms. All retained terms are aligned with $F_m$ pointwise and their sum $v$ has magnitude at most one. Its correlation with $F_m$ is the probability of the retained tuples under the product law $\pi^{\otimes m}$, tending to one. By (2), every Fourier coefficient of $v$ has magnitude at most $2^{-m(L-\delta)}$. For any approximant $h$ of error at most $\epsilon<1$, $\mathbb E[vh]\ge1-o(1)-\epsilon$. This gives the desired lower rate as $\delta\downarrow0$. The argument also works at any fixed error below one.

In particular suppose the $u_j$ are projections to disjoint sets of frequencies with constant nonzero coefficient magnitude $c_j$ on each set, and obey the alignment requirement. Then $R_j=1/c_j$ works and $\pi_j=\|\widehat u_j\|_2^2$ by orthogonality. The bound is exactly $H(f)$ and $r_1=r_2$. The alignment hypothesis is restrictive. Each $f u_j$ lies in $[0,1]$ and has mean equal to its mean square in this disjoint case, so it has to be an indicator. Merely grouping coefficients of the same magnitude need not have this property.

For instance, on three bits split a selector $s$ between outputting the sign of bit $x$ and the sign of bit $y$. Multiplying each branch by its selector indicator gives both disjoint input supports and disjoint Fourier supports. More generally the branches can use flat signed spectra of different sizes, provided no frequency is shared and each resulting projection is flat on its own support.

## 3. What conditioning on a large linear span buys

Let $V$ be any linear subspace of labels, and $a$ the projection of $f$ onto $V$. On a finite cube this is an average over translations by $V^\perp$, so $|a|\le1$. Put $u=(f-a)/2$ and $v=(f+a)/2$. Both are aligned with $f$. If $b=\max_{S\notin V}|\widehat f(S)|>0$, (2) holds with $R_u=2/b-1$ and $R_v=1$. Hence
$$
             r_1(f)\ge \left(\sum_{S\notin V}a_S^2\right)
                         \log_2(2/b-1).
$$
This can improve the elementary minimum-entropy lower bound when the small coefficients lie outside the span of the large ones. If the large labels span everything it supplies no such separation. The rare-event family in [RARE](RARE.md) shows that no use of the filter test can universally identify the mean-absolute rate with Shannon entropy.
