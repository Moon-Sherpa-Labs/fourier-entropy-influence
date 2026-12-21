# Locating the influence omitted by the partial ratio

Use [the fixed-site notation](FIBERS.md) throughout. The data sites are those outside the nonempty fixed set $U$. Let $I_{\rm data}$ be the sum of the original sign's flip probabilities on the data sites. Write $\partial_i g$ for the signed half-difference on the data cube and $J(g)=\sum_i\mathbb E|\partial_i g|$.

## 1. Minimal data influence at fixed table

For **every** realization of the table $g$ as the $U$ coefficient, the triangle inequality gives $I_{\rm data}\ge J(g)$. This minimum can always be attained. Order the $2^m$ control words and set $f(u,y)\chi_U(u)=+1$ on the first $2^{m-1}(1+g(y))$ words, $-1$ on the rest. On every data edge these two initial segments are nested, so the fraction of changing control words is exactly the absolute half-difference there. Take the positive parity words first and negative ones second. At $g=0$ this makes $f=+1$ identically on the controls.

For [the matching construction](BAND.md), $g$ is nonnegative. Let $\mu=\Pr(f=-1)=\mathbb E g/2$. Only data points with $|v-2d_0|\le w_0$ can have a negative control word. There every $z=\sum_i x_i$ satisfies $z\ge\sqrt{nd_0}$ for large $n$ by §2 of BAND. Since $g\ge0$,
$$
       I_{\rm data}=J(g)\ge\sum_i\widehat g(\{i\})
                   =\mathbb E[g z]\ge 2\mu\sqrt{nd_0}.             \tag{1}
$$
By Cauchy–Schwarz and $g\le1$ we have $q/2\le\mu\le\sqrt q/2$, so $\ln(1/\mu)=O(d_0)$ and $\mu$ decays faster than every inverse power of $n$. In particular $W_U/I\le(d+m)/\sqrt{nd_0}$ and $T_U/I\to0$. The full entropy tends to zero as well by the entropy bound for an alphabet of size $2^{n+m}$ with nonempty mass $4\mu(1-\mu)$.

## 2. A bounded full ratio for this construction

Each fixed-control data sign $f_u$ is symmetric by construction, even if it has multiple transitions. Hence $H(f_u)\le4L I(f_u)$ by [the audited comparison](../shattering/SURVIVAL.md). Let $R$ be the data part of the full Walsh label, with nonempty probability $r$. Partial Parseval shows its law is the mixture of these data laws over the uniform controls. In estimating the entropy of this mixture one needs no control description at the empty data label. Reveal the empty flag, then on the nonempty event reveal the mixture index at cost at most $mL$ and the conditional data label. The latter costs at most $\mathbb E_u H(f_u)$ after weighting back by $r$. Thus
$$
                   H(R)\le h(r)+r m L+4L I_{\rm data}.
$$
With $v_f=4\mu(1-\mu)$, adding all actual control frequencies costs at most $h(v_f)+v_f mL$ more. Reveal whether the full label is empty and use at most $m$ further bits if nonempty. Since $r\le v_f$ and $v_f$ tends to zero, (1) gives
$$
                     H(f)/I(f)\le 4L+o(1).
$$
Here the factor $4L$ uses the symmetric-class argument only on the fixed-control data functions. In particular the diverging partial ratio is not a disproof of FEI.

## 3. A necessary loss for every near-maximal realization

There is a general lower bound on the cost outside the selected frequencies. For any nonconstant $g$ put
$$
           d=W(g)/q,\qquad
           K=\frac1{W(g)}
                  \sum_{s\ne\emptyset}|s|\widehat g(s)^2\ln|s| .
$$
The real version of [RANGE §4](../lattice/RANGE.md), with height one and including the terms below the price at no extra cost, yields
$$
 \sum_{s\ne\emptyset}\eta(\widehat g(s)^2)
    \le W(g)(2K+15)
       +\sum_i\mathbb E(\partial_i g)^2\ln(1/(\partial_i g)^2)
    \le W(g)[2K+15+2\ln(J(g)/W(g))].                               \tag{2}
$$
For the last step use Jensen under weights proportional to squared half-differences and omit zeros. The constant before rounding in that note is $1/2+8+4+5/e<15$.

On every sequence attaining the asymptotic (1) of FIBERS to additive $o(1)$ we have
$$
            K=\ln d+o(1),\qquad
            \ln(I_{\rm data}/W_U)\ge (\tfrac12-o(1))\ln n .        \tag{3}
$$
Indeed (6) of that note gives $m\sim N/(2L)$, $d\sim N^2/(2L)$ and $b\sim2d$. The same slack argument gives $H(\gamma)\ge d(N-\ln d+1)-o(d)$. For the degree $k$ under $\gamma$ we have
$$
 H(\gamma)\le H(k)+\mathbb E\ln\binom nk
             \le H(k)+d(N+1-K).
$$
Here $H(k)\le (1+d)\ln(1+d)-d\ln d=O(1+\ln(1+d))$ by comparison with the geometric law of that mean. Jensen on $k\ln k$ yields $K\ge\ln d$, proving the first claim. The empty coefficient of $g$ contributes at most $q(b+1/e)=O(W(g))$. Substitute the partial ratio into (2) and use $I_{\rm data}\ge J(g)$ and $W_U/W(g)=1+m/d$. The resulting lower bound is in fact $N/2-3\ln N-O(1)$ on the second logarithm in (3).

The leading coefficient $1/2$ cannot be raised in (3). For the constructed table the spatial support of $g$ has probability $P\le O(q e^{3w_0})$ by (1) and (4) of BAND. Cauchy–Schwarz on the changing edges gives $J(g)\le\sqrt{2n P W(g)}$, and the realization in §1 achieves equality in $I_{\rm data}\ge J(g)$. Thus $\ln(I_{\rm data}/W_U)\le N/2+o(N)$. This quantifies the energy loss in restricting both sides of FEI to one upper family.
