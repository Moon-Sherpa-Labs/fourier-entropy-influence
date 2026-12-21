# The estimate after deleting the constant and linear components

Use [HALVES](HALVES.md) and [BLOCKS](BLOCKS.md) in nats. Let
$$
       D=V-\operatorname{Var} f,\qquad
       G_2^+=\sum_{|A|\ge2}\mathbb E\phi(f_A),\qquad
       H_2^+=\sum_{|A|\ge2}\eta(p_A),\quad \eta(t)=-t\ln t .
$$
For any sign on $r$ independent finite input spaces,
$$
                  \boxed{G_2^+\le(C_r+202)D.}                     \tag{1}
$$
In particular the additive cost uses just the excess $D$, which can vanish even at positive $V$. The order-two terms in the proof must be treated separately because the retained quantity excludes singleton labels. No assumption about the sign of $G_2^+$ is needed.

## 1. A quadratic-level bound

For a fair sign $g$ with squared Walsh coefficients $w_T$, we need
$$
                  \sum_{|T|=2}\eta(w_T)\le32 D(g).                \tag{2}
$$
Take the signed constant or signed dictator $\chi$ of largest nonnegative correlation with $g$. Write $A,M,R$ as in [TWISTS §1](TWISTS.md). For $u=g-\chi$ the squared half-difference energies $z_i=\mathbb E(\partial_i u)^2$ satisfy
$$
 W=\sum z_i\le A-M+(1-\sqrt M)^2+2D(g)\le14D(g).
$$
Indeed $1-M=R+(A-M)$, $A-M\le(3+\sqrt5)R$ and $R\le D(g)$. Subtracting a constant has no linear cost in the maximizing direction. The derivative $\partial_i u$ is a signed half-difference taking integer values, so its nonzero support has probability at most $z_i$.

Its linear projection $L_i$ has squared norm $r_i=\sum_{j\ne i}w_{\{i,j\}}$. Expanding the fourth moment gives $\mathbb E L_i^4\le3r_i^2$. Applying Cauchy–Schwarz twice on the support of the derivative yields
$$
 r_i=\mathbb E[(\partial_i u)L_i]\le
                  \sqrt{z_i}\,3^{1/4}\sqrt{r_i}\, z_i^{1/4},
 \qquad r_i\le\sqrt3\,z_i^{3/2}.
$$
For each pair compare its weight $w$ with $Q_{ij}=\min(1,z_i)\min(1,z_j)/\max(1,W)^2$. Ignore zero $w$, for which $Q$ is unnecessary. Then
$\eta(w)\le w\ln(1/Q_{ij})+Q_{ij}/e$, because $-x\ln x\le1/e$. Summing gives
$$
 \sum_{|T|=2}\eta(w_T)
 \le \frac{W}{2e}+\sum_{i:z_i>0}r_i\ln_+(1/z_i)+2\ln_+ W
 \le\frac{1/2+2\sqrt3+2}{e} W\le32D(g).
$$
Here $\ln_+ t=\max(0,\ln t)$ for positive $t$, and set $\ln_+0=0$. We used $\sum Q_{ij}\le W/2$, $\sum_{|T|=2}w_T\le1$, $\sqrt z\ln_+(1/z)\le2/e$, $e>2.7$ and $\sqrt3<7/4$. This includes $W=0$ by direct zero terms.

For a sign on uniform $M$-symbol spaces, take the independent-pair law $\nu$ of [BLOCKS (1)](BLOCKS.md). By (2) on each sampled sign and the mixing bound there,
$$
 \sum_{|T|=2}\eta(\nu_T)\le(22+2\ln M)D,\qquad
 \sum_{|T|=2}\nu_T\le D/2.                                        \tag{3}
$$
## 2. One pass through the coordinates

For $M=2^k$, $k\ge2$, use the successive independent halvings in [HALVES](HALVES.md), $\alpha=1/(M-1)$, $q=1-\alpha$. At a step $j$ use the current components before this halving. Denote the current masses by $p^*_A$.

* If the partner $T$ without $j$ has $|T|\ge2$, both terms are retained in $G_2^+$. Charge (3) of HALVES.
* At $|T|=1$ just the active term is retained. At $s=1$ the active-only part of that proof gives expected new $\phi$ at least $\mathbb E\phi(b)-(1+\ln4)\alpha\ge q\mathbb E\phi(b)-(1+\ln4)\alpha$. Since the expected new second moment is $qs$, rescaling cancels the log of the scale against the factor $q$. Thus for general $s$ the expected loss is at most $\alpha[\mathbb E_x\phi(b)+(1+\ln4)s]$, including $s=0$. On averaging in $y$, Jensen bounds the first term by $\eta(p^*_{T+j})$.
* For $|T|=0$ neither term is retained.

The expected sum of all the current active masses in these charges is at most $\sum_{|A|\ge2}|A|p_A\le2D$ over the whole pass. Indeed an initial label can only lose members in the averaged law. The ratio terms in the first case cost at most $H_2^+$ before multiplication by $\alpha$. For details, retain the current submeasure on $|A|\ge2$. Conditional entropy of a submeasure means its mass times the corresponding conditional entropy of its normalization, zero at zero mass. This quantity is homogeneous, concave, nonnegative and therefore nondecreasing under adding mass. These facts follow from summing the binary entropy perspectives for every value of the conditioning variables. For the first case, by log-sum the ratio charge is bounded by the conditional entropy of bit $j$ given all other bits of this submeasure. Condition just on later bits instead and average over the previous halvings. The mean current suffix submeasure is dominated by the initial high-degree suffix submeasure, since only earlier coordinates have been thinned and the high-degree cutoff may discard mass. Apply concavity, then monotonicity. The reverse chain rule gives at most $H_2^++R\ln R\le H_2^+$ in total, where $R=\sum_{|A|\ge2}p_A$.

The extra charges $\eta(p^*_{T+j})$ in the second case also use the current law, including earlier random choices. For a pair $U$ containing the current coordinate, its mean mass satisfies
$$
 \mathbb E p^*_U\le\sum_{A\supseteq U}\alpha^{|A|-2}p_A\le4\nu_U .
$$
Each extra member must have been deleted already and $\alpha\le1/2$. Thus $\mathbb E\eta(p^*_U)\le 4\eta(\nu_U)+4\nu_U/e$ by concavity and writing the mean as $4t\nu_U$, $0\le t\le1$. Each pair is charged only at its two coordinates. By (3) the total is at most $(180+16\ln M)D$.

Finally $H_2^+\le G_2^++2D\ln M$ by the pointwise support estimate of HALVES. The common mass cost is at most $2(4+\ln8)D$. Combining all charges yields
$$
 \mathbb E G_2^+(f')\ge qG_2^+(f)-\alpha(194+18\ln M)D,\qquad
 \mathbb E D(f')\le qD .                                          \tag{4}
$$
For the last assertion the initial contribution of each $|A|=d\ge1$ changes from $d-1$ to $qd-1+\alpha^d$ in expectation by thinning. This is at most $q(d-1)$. Empty labels contribute zero.

## 3. Iterating and passing to arbitrary laws

On two symbols $G_2^+\le H(f)\le(C_r+18)D$ by [TWISTS](TWISTS.md). Iterating (4) adds at most
$$
 \sum_{k=2}^\infty\frac{194+18 k\ln2}{2^k-2}<184.
$$
Use $\ln2<0.694$ in the first seven summands, and bound the remaining sum by $(194+180\cdot0.694)/255$ as in HALVES. Pass to positive arbitrary finite laws by duplication and continuity as there. This proves (1).
