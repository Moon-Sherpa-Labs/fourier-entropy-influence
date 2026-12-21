# Reporting a subset at a fixed price for omissions

All entropy and information are in nats. For any law $p$ of a subset $S$ of $[n]$, write $I=\mathbb E|S|$, $H=H(S)$. For a parameter $t\ge0$ define
$$
        F_t(p)=\min_{A\subseteq S}\left\{\mathsf I(S;A)+t\,\mathbb E|S\setminus A|\right\}.   \tag{1}
$$
Minimize over all conditional distributions on subsets of the observed label, with no further constraints. The problem differs from [symmetric Hamming distortion](../shattering/PREDICTION.md), which also permits false positives. It differs from [completion after a mask](../spacings/BUDGET.md), where the observation law is fixed.

For $I=0$ all quantities in (1) vanish. The finite-dimensional minimum exists by compactness and continuity. $F_t$ is increasing in the weak sense, concave and $I$-Lipschitz by taking the infimum of affine functions with slopes in $[0,I]$. Choosing the empty subset and the entire label gives $0\le F_t\le\min(tI,H)$. Since $A$ and $S\setminus A$ determine $S$, subadditivity and concavity of binary entropy $h$ give, with $r=\mathbb E|S\setminus A|$,
$$
  H(S\mid A)\le n h(r/n),\qquad
               0\le H-F_t\le n\ln(1+e^{-t}).                    \tag{2}
$$
This follows by maximizing $h(u)-tu$, with the zero-dimensional case direct. In particular $F_t\to H$ for each fixed law. The additive estimate in (2) is not uniform over dimension after division by influence.

The value adds on independent products. Indeed for a product and any reported set the full conditional entropy is at most the sum of the individual conditional entropies given their respective parts of the report. The unconditional entropies add, as do omissions. The product of individual minimizers attains equality.

## 1. An exact comparison with laws having small inclusion probabilities

Say a nonnegative array $w$ is admissible at $t$ if
$$
       W_w(A)=\sum_{s\supseteq A} w_s\le e^{-t|A|}
                      \qquad(A\subseteq[n]).                     \tag{3}
$$
The empty constraint allows total mass at most one. One may add any shortfall to the empty label to get a probability. Write $D(p\Vert w)=\sum_s p_s\ln(p_s/w_s)$ with the usual infinite cost at missing support. Then
$$
 \boxed{\displaystyle
  F_t(p)=\min_{q}\mathbb E_p[-\ln Z_S(q)]
        =tI-\min_{w\ \mathrm{admissible}}D(p\Vert w),\qquad
  Z_s(q)=\sum_{A\subseteq s}q_A e^{-t|s\setminus A|}.}           \tag{4}
$$
Here $q$ is any probability law on reports. For a conditional reporting rule the mean divergence of that rule from $q$ equals the mutual information plus the divergence of the actual report law from $q$. Optimize jointly, first fixing $q$. At each $s$ the divergence plus cost has minimum $-\ln Z_s$, attained by the distribution
$$
                Q(A\mid s)=q_A e^{-t|s\setminus A|}/Z_s(q)
                         \quad(A\subseteq s).                    \tag{5}
$$
This follows by subtracting the divergence from (5). A zero $Z_s$ on positive support has infinite cost.

For admissible $w$, $\sum_s w_s e^{t|s|}Z_s(q)\le1$ by (3). Applying Jensen to the ratio with $p_s$ on positive support yields $\mathbb E_p[-\ln Z_S]\ge tI-D(p\Vert w)$. To prove attainment take a minimizing $q$ in (4). The derivative towards any point mass at $A$ must be nonnegative, so
$$
  \sum_{s\supseteq A}\frac{p_s e^{-t|s\setminus A|}}{Z_s(q)}\le1.
$$
Equality holds on positive $q_A$ by averaging. Thus $w_s=p_s e^{-t|s|}/Z_s(q)$ on positive support, zero elsewhere, is admissible and attains equality in (4).

In particular $F_t=tI$ exactly when $p$ itself satisfies (3). The equality characterization follows since zero divergence to a subprobability requires equality. Given any positive-probability report $A$ in the optimal rule (5), the remaining label $S\setminus A$ satisfies (3) on its own sites. Indeed its probability of containing $B$ disjoint from $A$ is $e^{t|A|} W_w(A\cup B)$. At every finite $t$ this describes a valid posterior, including reports with no omitted sites.

## 2. What Boolean integrality gives at the endpoint

For signs with expectation-normalized Walsh coefficients $p_s=\widehat f(s)^2$, pick a nonempty inclusion-maximal positive label $s$. The signed derivative $D_s f=\mathbb E_{x_s} f\chi_s$ is constant on the remaining variables since all strict supersets have zero coefficient. It is a multiple of $2^{1-|s|}$, hence
$$
                 W_p(s)=p_s\ge4^{1-|s|}.
$$
For $t\ge\ln4$ a nonconstant sign therefore has $F_t<tI$. More generally for any family of such maximal labels the admissible mass on them is at most $\sum_s e^{-t|s|}$, so (4) also allows a binary divergence bound by projecting to that family. For a sign on $n\ge1$ bits the strict argument uses just one positive atom, potentially as small as $4^{1-n}$. No additive improvement of order $I$ follows from strictness alone.

For a product law with single-site marginal $u$ and $a=e^{-t}$, the one-site value is
$$
 F_t(\mathrm{Bern}(u))=
 \begin{cases}
 t u,& u\le a,\\
 h(u)+(1-u)\ln(1-a),& u>a.
 \end{cases}                                                     \tag{6}
$$
Use $w(1)=\min(u,a)$ in (4). This includes $t=0$ by the first branch and deterministic $u=1$ by continuity. The product formula extends (6) to independent but unequal marginals. For $t>\ln4$ the example of independent rare sites attaining $tI$ cannot be a nonconstant sign spectrum.

## 3. Truncating the sequential membership prices

Test each site once in a fixed order, or using a deterministic rule that only uses previous membership answers. Let $u_i$ be the conditional probability of membership just before testing $i$. At a positive answer write $Y_i=\ln(1/u_i)$. Null histories never enter. Then
$$
    C_t^{\rm ord}:=\mathbb E\sum_{i\in S}\min(t,Y_i)\le F_t(p).    \tag{7}
$$
For any report $A$ use the chain rule for the information of the membership answers about $A$. Conditional on the past answers and $A$, let $v$ be the new membership probability at this test. If $i\in A$, then $v=1$ and the divergence from $\mathrm{Bern}(u_i)$ is $Y_i$. Otherwise the divergence is nonnegative. Summation gives $\mathsf I(S;A)\ge\mathbb E\sum_{i\in A}Y_i$. Add the cost of omissions. This uses the exact subset constraint. Independent random choices for the testing rule can be averaged by conditioning on its coins.

For a **fixed permutation** there is a reverse estimate with the dual total correlation $D=H-\sum_i H(S_i\mid S_{-i})$,
$$
 \boxed{\displaystyle
    C_t^{\rm ord}\le F_t(p)\le C_t^{\rm ord}+(1+\ln2)I+D .}      \tag{8}
$$
Here $S_i$ is the bit of membership and subscripts $<i$ and $>i$ use this permutation. In (1) report $B_i=S_i\mathbf1_{u_i\ge e^{-t}}$. The rule is deterministic and causal. In particular $B_{\le i}$ is determined by $S_{\le i}$. The cost of omissions already has the desired form. We need to bound
$$
  H(B)=\sum_i H(B_i\mid S_{<i})
             +\sum_i\mathsf I(B_i;S_{<i}\mid B_{<i}).
$$
The first sum is at most $\mathbb E\sum_{i\in B}Y_i+I$ by $h(u)\le u\ln(1/u)+u$. For the second let
$$
 P_i=\mathsf I(S_{<i};S_{\ge i}\mid B_{<i}),\quad
 D_i=\mathsf I(S_i;S_{>i}\mid S_{<i}).
$$
The endpoints $P_1,P_{n+1}$ vanish and $\sum_i D_i=D$. Expanding $P_{i+1}$ by removing the conditioning on $B_i$ and then separating $S_i$ gives
$$
 D_i+P_i-P_{i+1}
   =\mathsf I(B_i;S_{>i}\mid B_{<i})
      +\mathsf I(S_{<i};S_i\mid S_{>i},B_{<i}).                  \tag{9}
$$
On the left of the desired leakage estimate, first adjoin $S_{>i}$ to $S_{<i}$, then in the resulting conditional term adjoin $S_i$ to $B_i$. The chain rule gives
$$
 \mathsf I(B_i;S_{<i}\mid B_{<i})
 \le D_i+P_i-P_{i+1}+H(B_i\mid S_i).
$$
Since $B_i=0$ whenever $S_i=0$, $\sum_i H(B_i\mid S_i)\le I\ln2$. Summation proves (8). At a sign maximizing $H/I$ up through its dimension, $D\le2I$ by [the erasure estimate](../arrivals/INTERVAL.md). Thus the upper error there is at most $(3+\ln2)I$ independent of $t$ and of the permutation.

The dependence charge is needed for arbitrary laws. With probability $u=e^{-2nt}$ take the full label, otherwise the empty label, $n\ge2$, $t>0$. This law satisfies (3), so $F_t=tnu$. In any fixed order $C_t^{\rm ord}=tu$ since the first bit determines every later bit. The difference divided by $I$ is $t(1-1/n)$. There is no claim that this example is a sign spectrum.
