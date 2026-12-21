# The optimal ratio for ordinary phases and a bound by edge magnitudes

Use the ordinary case of [PHASES](PHASES.md), so $h$ is any real height on a finite fair cube, $p_t$ is the squared spectrum of $e^{ith}$ and $\nu(dt)=dt/(2\pi t^2)$. Write $C$ for the optimal Boolean sign ratio in nats over all dimensions, allowing infinity.

## 1. Additivity and the exact optimal constant

For heights on disjoint independent cubes the cost $F_h$ and energy $J$ both add under summation. Indeed $\exp(it\sum h_j)$ is a product at each fixed $t$, and a flip changes only one summand. In particular [PHASES (1)](PHASES.md) gives the finite comparison
$$
     \left|L_{\sum h_j}-\sum L_{h_j}\right|\le26\sum J(h_j).
$$
Repeatedly paying this error in a hierarchy would be unnecessary for a single sum.

In fact, writing $h^{[m]}$ for a sum of $m$ independent copies of one fixed height, we have
$$
 \lim_{m\to\infty}\frac{L_{h^{[m]}}}{m}=F_h,\qquad
 \boxed{\displaystyle \sup_{h:\,J>0}F_h/J=C.}                     \tag{1}
$$
To see the limit, for any nonconstant height of range length $d$ we have $R\le\ln(d/M)$, since the level variable with density $s/M$ has differential entropy $\ln M+R$ and support in an interval of length $d$. For the sum the range length is $md$, and $M_m=\frac12\mathbb E|h^{[m]}(X)-h^{[m]}(Y)|\le \sqrt{m\operatorname{Var}(h)/2}$ for independent $X,Y$. The error in [PHASES (1)](PHASES.md) is therefore $O_h(\sqrt m\ln(m+1))$. For example $x(2.4\ln(md/x)+8)$ is increasing on $0<x\le md$, and the square root bound is in that interval for all sufficiently large $m$. Constants satisfy the limit directly.

If $C$ is finite, apply the [indicator identity](../vector/INDICATORS.md) in nats to each level set. This gives $L_{h^{[m]}}\le C m J$. Divide by $m$ and use the limit. For the converse take $h=\mathbf1_A$, where $0<\mu=\Pr(A)<1$. For each nonempty label $p_t(S)=\lambda(t)\widehat{\mathbf1_A}(S)^2$, with $\lambda(t)=|e^{it}-1|^2\le4$ and $\int\lambda\,d\nu=1$ by the interval transform. Thus
$$
                 F_h\ge L_h-(2+\ln4)\mu(1-\mu)
$$
by dropping the nonnegative empty-label phase term and bounding the empty level term as in PHASES. Now use $A^k$ on disjoint copies. Both $L_{\mathbf1_{A^k}}$ and $J(\mathbf1_{A^k})$ are $k\mu^{k-1}$ times their original values by the product Walsh law and boundary formula. The error divided by the new energy tends to zero. Take the supremum over $A$ to conclude (1), even when $C$ is infinite.

The comparison has an actual phase entropy on the left, taken **before** mixing over $t$. Equalities for $C$ are reformulations. No finiteness claim follows from (1).

## 2. One finite upper estimate on real heights

Let $D_i=|h(X)-h(X^{\oplus i})|$ and $\operatorname{Ent}(U)=\mathbb E[U\ln(U/\mathbb EU)]$ for nonnegative $U$, zero if identically zero. Then
$$
 F_h\le 2(1+\ln2-c)J+\tfrac12\sum_i\operatorname{Ent}(D_i),
 \qquad
 L_h\le20J+\tfrac12\sum_i\operatorname{Ent}(D_i),                    \tag{2}
$$
where $c=\int\ln|t|\,\lambda(t)\nu(dt)\ge-1/\pi$. This last integral is absolutely convergent. The density $\lambda(t)/(2\pi t^2)$ is bounded by $1/(2\pi)$ near zero, so the negative part has the asserted bound. At infinity use $\lambda\le4$.

Discard zero-mean $D_i$. Under $p_t$ the probability $u_i(t)$ of occupying coordinate $i$ is $\mathbb E\lambda(tD_i)/4$ by the signed half-difference. At $t\ne0$ compare $p_t$ to a product law of inclusion probabilities $a_i^2 t^2/(1+a_i^2 t^2)$, $a_i>0$. Nonnegativity of relative entropy gives
$$
 H(p_t)\le\sum_i[\ln(1+a_i^2t^2)-2u_i(t)\ln(a_i|t|)].
$$
The integral of the first term is $a_i$ by parts. Scaling $t$ by $D_i$ at positive entries, the integrated bound per coordinate becomes
$$
       a_i-\tfrac12(\mathbb E D_i)(\ln a_i+c)
                      +\tfrac12\mathbb E[D_i\ln D_i].
$$
Take $a_i=\mathbb E D_i/2$ to get (2), using [PHASES (1)](PHASES.md) for the second bound. This gives an averaged estimate on level sets when edge magnitudes have bounded relative entropy in aggregate.

## 3. The unresolved step

On an indicator $D_i$ is exactly the indicator of a changing edge. Thus the correction in (2) involves the sum of $\mu_i\ln(1/\mu_i)$ for the flip probabilities of the associated sign. The ratio of this sum to total influence can diverge even on a one-point sign. The [failure ledger](FAILURES.md) also treats a balanced-scale family. Obtaining a dimension-free inequality from (1) requires controlling information about *joint* labels, or a different estimate. The estimate (2) alone leaves the gap.
