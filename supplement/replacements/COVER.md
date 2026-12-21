# An exact rate for one method of rounding integer tables

Work with natural logs on subsets of a finite coordinate set $[n]$. Here is a refinement of the [integer approximation bounds](../UNIVERSAL.md). It uses the positions of occupied Walsh coefficients. Their signs and some of their arithmetic structure are still lost. We distinguish the cost of the method from a lower bound on the true minimum over integer tables.

## 1. A weighted covering problem

Take any $A\subseteq[n]$ and any nonempty downward closed family $\mathcal D$ on $[n]\setminus A$. Put
$$
     B=\{A\cup t:t\in\mathcal D\},\qquad
     w(B)=\sum_{t\in\mathcal D}4^{-|t|}.
$$
We allow every such $B$, including singletons, for which $w=1$. For a family $\Gamma$ let $M(\Gamma)$ be the minimum total weight of a cover by these $B$. For the empty family set $M=0$. For a law $p$ on labels, put
$$
  \mathcal R_n=\operatorname{conv}\{\mathbf1_B/w(B)\},\qquad
  J(p)=\min_{r\in\mathcal R_n}\sum_{s:p_s>0}p_s\ln(1/r_s).        \tag{1}
$$
Coordinates of $r$ lie in $[0,1]$, and need not sum to one. The minimum exists by compactness and lower semicontinuity, is finite by singletons, and requires positivity on the support.

**Finite rounding bound.** For a real table $F$ on the fair cube, take a nonempty family $\Gamma$ of labels of degree at most $d$ and $a>0$. There exists an integer table $G$ of degree at most $d$ with
$$
            \|F-G/a\|_2^2
           \le\sum_{s\notin\Gamma}\widehat F(s)^2+
                                     M(\Gamma)/(4a^2).          \tag{2}
$$
Use a minimizing cover and discard its members missing $\Gamma$. Within each member discard labels of size above $d$, which only lowers the cost and preserves downward closure after removing the fixed $A$. Write $U$ for the union. Process $s\in U$ in decreasing size, choosing any covering member with fixed part $A$. The integer-valued polynomial
$$
          \chi_A(x)\prod_{i\in s\setminus A}(1+x_i)/2
$$
has coefficient $2^{-|s\setminus A|}$ at $s$. All its other coefficients are on strictly smaller labels in the same member. Start at zero and add an integer multiple to bring the current coefficient within $2^{-|s\setminus A|}/2$ of $a\widehat F(s)$. Later steps preserve this accuracy. Each squared error charged to a member is bounded by its corresponding summand of $w(B)/4$, and no summand is used twice. Outside $U$ the table has zero coefficients. Parseval proves (2). In particular, cancellations between different additions on lower labels are included before rounding those labels.

## 2. Duality and the order of products

For $v\ge0$, impose all inequalities
$$
                       \sum_{s\in B} v_s\le w(B).                 \tag{3}
$$
Then with entropy in nats,
$$
                     J(p)=H(p)+\max_v\sum_s p_s\ln v_s.          \tag{4}
$$
Indeed $\sum_s v_s r_s\le1$ and Jensen applied to $r_s v_s/p_s$ gives the lower bound on (1) for each such $v$. Take a minimizing $r$. The nonnegative directional derivative toward each $\mathbf1_B/w(B)$ gives feasibility of $v_s=p_s/r_s$ on the support, zero elsewhere. This gives equality. Zero-probability terms are omitted, and $\ln0=-\infty$ on positive-probability terms.

For laws $p,q$ on disjoint blocks,
$$
 \boxed{\quad J(p\otimes q)=J(p)+J(q),\qquad
               \max(0,H(p)-I_p\ln4)\le J(p)\le H(p),\quad}      \tag{5}
$$
where $I_p=\sum_s p_s|s|$. The upper product bound follows by using product covers in (1), as products of members are members and weights multiply. For the reverse bound take the product of dual maximizers. For any joint member, fix the label on the first block and sum over the second using (3) there. Multiply by the first dual entry and sum over the first block. In the bound so obtained, exchange the two sums, then use (3) on the first block for each fixed second label. Both slices after removal of their respective fixed parts are downward closed or empty. This gives exactly the joint weight bound, including for nonproduct members. The two inequalities in (5) follow from singletons in (1), $r_s\le1$, and the feasible choice $v_s=4^{-|s|}$ in (3).

The covering rate is exact. For any fixed $0<\rho<1$ and $0<\epsilon$,
$$
 \lim_{m\to\infty}\frac1m\ln
   \min_{\substack{p^{\otimes m}(\Gamma)\ge\rho\\
                  |s|\le m(I_p+\epsilon)\ \forall s\in\Gamma}} M(\Gamma)
                                 =J(p).                         \tag{6}
$$
The minimum may be taken infinite at first. The limit also holds if the degree condition is omitted. For the upper bound draw $S_1,\ldots,S_m$ independently from $p$. With probability tending to one the degree condition and $\prod_j r_{S_j}\ge e^{-m(J+\delta)}$ both hold, by the law of large numbers at the fixed minimizer in (1), for each fixed $\delta>0$. Use this family as $\Gamma$. Write $r^{\otimes m}$ as a mixture with weights $\alpha_B$ of the joint member vectors. Fractional weights $e^{m(J+\delta)}\alpha_B/w(B)$ cover every label of $\Gamma$ to total at least one, at total cost $W=e^{m(J+\delta)}$. When $b>0$ labels are uncovered some member covers at least $b/W$ remaining labels per unit cost by averaging. Choosing it and charging equally to its newly covered labels gives cost at most $W(1+\ln|\Gamma|)$ by the harmonic sum. The extra factor is at most $1+mn\ln2$.

Conversely $v^{\otimes m}$ from (4) obeys all joint inequalities. On an event of probability tending to one it is at least $p^{\otimes m}(s)e^{m(J-\delta)}$ by that same fixed-law argument, since $\mathbb E\ln(v_S/p_S)=J$. Every eligible cover thus costs at least $(\rho-o(1))e^{m(J-\delta)}$. Send $\delta$ to zero after the product limit. The estimates have no uniform onset over all $n,p$.

## 3. Application and limitation

Let $p$ be the Walsh law of a fixed sign $f$, $I=I(f)$, $F_m$ its product on disjoint blocks. Use any fixed $0<\rho<1$. Among integer tables of degree at most $m(I+\epsilon)$ with $\langle F_m,G\rangle\ge\rho\|G\|_2>0$ let the least norm be $s_m(\epsilon)$. Use $+\infty$ when empty. Then
$$
 \boxed{\quad
 \max(0,H(p)/2-I\ln2)\le
 \lim_{\epsilon\downarrow0}\liminf_m\frac{\ln s_m(\epsilon)}m
 \le\lim_{\epsilon\downarrow0}\limsup_m\frac{\ln s_m(\epsilon)}m
 \le J(p)/2 .\quad}                                             \tag{7}
$$
For the upper bound use the high-mass sets in the upper proof of (6), with $a=e^{m(J/2+\delta)}$. Then (2) has vanishing right side, so $\|G\|_2/a\to1$ and normalized correlation tends to one. The lower bound follows from $\|G\|_2\ge\rho$ and the [quantization argument](../UNIVERSAL.md) with threshold $\rho$. More explicitly, degree at most $d$ gives $\sum_s|\widehat G(s)|\le 2^d\|G\|_2^2$. The overlap on labels with $p^{\otimes m}(s)\le e^{-m(H-\delta)}$ is at least $(\rho-o(1))\|G\|_2$. Thus $2^d\|G\|_2\ge(\rho-o(1))e^{m(H-\delta)/2}$. The outer limits exist by monotonicity.

In the original notation $A_m$ of UNIVERSAL with correlation $1/2$, this gives
$$
       \limsup_m\frac{\ln A_m(f)}m\le I\ln2+J(p)/2.
$$
A dimension-free bound on $J(p)/I$ would give FEI, and conversely, by (5). Substituting the lower bound on $J$ into this upper estimate cannot prove FEI. Equations (6) and (7) have different content. The first is an exact rate for a specific covering cost. The second bounds a true approximation cost that can be strictly smaller. See [examples and failed extensions](SAVINGS.md).
