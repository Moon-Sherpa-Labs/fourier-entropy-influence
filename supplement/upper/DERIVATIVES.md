# A derivative criterion for the universal upper bound

This is a conditional route. The theorem in Section 1 is conditional. The subsequent [sharp-cutoff obstruction](SHARP-CUTOFF.md) disproves its universal hypothesis for that projection, including on typical labels. Other approximants remain open. Section 2 rules out a natural way of obtaining it. Section 3 gives an exact arithmetic test that the derivative rounding step itself can fail for degree cutoffs that are too low.

## 1. A sufficient estimate

Fix a nonconstant Boolean sign $f$. Let $F_m$ be the product of $m$ independent copies, $I=I(f)>0$, $H=H(f)$ in bits, and $p_S=\widehat f(S)^2$. Fix an absolute $L>1$ and set $d_m=\lfloor LmI\rfloor$. Let $g_m$ be the Fourier projection of $F_m$ on degrees at most $d_m$. The squared error is the upper tail probability of a sum of $m$ independent copies of $|S|$, so it decays exponentially for each fixed $f$ by a bounded-variable concentration estimate.

For a nonempty coordinate set $T$, use $D_T u$ for the signed average of $u$ on the $T$ face against the character of $T$, leaving the complementary inputs free. Put $\Lambda_T=2^{1-|T|}\mathbb Z$. Thus $D_T F_m$ takes values in $\Lambda_T$.

Define the window $\mathcal W_m$ by $\big||T|-mI\big|\le m^{2/3}$, omitting the empty set, and the rounding error
$$
R_m=\sum_{T\in\mathcal W_m}
\mathbb E\,\mathrm{dist}(D_Tg_m,\Lambda_T)^2 .
$$
**Conditional theorem.** If $\liminf_m R_m<1$ for this $f$, then
$$
H(f)\le 2(1+L h_2(1/L)) I(f)
$$
where $h_2$ denotes binary entropy. A fixed $L$ giving this hypothesis for every $f$ would settle the conjecture. It is also enough to have the estimate just on the extremizers in [the information reduction](RELAXATION.md). In particular $L=3$ would give a constant below $7.51$.

**Proof.** Write $a_T=\widehat F_m(T)$. Pass to a subsequence on which $R_m\le1-\eta$ for a fixed $\eta>0$. Restrict $\mathcal W_m$ to those sets with positive probability and $\big|-\log_2(a_T^2)-mH\big|\le m^{2/3}$. This smaller family $\mathcal A_m$ has mass tending to one, by Chebyshev applied to both independent sums of bounded random variables for the fixed $f$. For large $m$ all its degrees are at most $d_m$, and $\mathbb E D_T g_m=a_T$.

Let $b_T$ be the pointwise rounding of $D_Tg_m$ to the nearest lattice point. By Cauchy-Schwarz,
$$
\sum_{T\in\mathcal A_m} a_T\mathbb E b_T
\ge 1-o(1)-\sqrt{1-\eta}.
$$
This stays bounded away from zero. Rounding toward a nearest lattice containing zero gives $|b_T|\le2|D_Tg_m|$, while integrality gives $|b_T|\le2^{|T|-1} b_T^2$. For each $k$ we also have
$$
\sum_{|T|=k}\mathbb E (D_Tg_m)^2
=\sum_U\binom{|U|}{k}\widehat g_m(U)^2\le\binom{d_m}{k}.
$$
Every squared coefficient contributes once for each $k$-subset of its label, and $\|g_m\|_2\le1$. Therefore
$$
\sum_{T\in\mathcal A_m} a_T\mathbb E b_T
\le 2^{-mH/2+o(m)}\sum_{|k-mI|\le m^{2/3}} 2^{k+1}\binom{d_m}{k}.
$$
Here $k$ ranges over nonnegative integers. Using $\binom d k\le2^{d h_2(k/d)}$, the right side has exponent at most $-mH/2+mI(1+L h_2(1/L))+o(m)$. This proves the assertion.

The argument works for other approximating polynomials of degree at most $d_m$ with $\|g_m-F_m\|_2=o(1)$, since their inner products on $\mathcal A_m$ still tend to one and their norms tend to one. It also works if $R_m$ is summed over $\mathcal A_m$ only.

## 2. Why the direct error estimate fails

For any order $k\ge1$, comparison to the particular lattice element $D_TF_m$ gives
$$
\sum_{|T|=k}\mathbb E\,\mathrm{dist}(D_Tg_m,\Lambda_T)^2
\le \mathbb E\left[\binom{Z_m}{k}\mathbf1_{\{Z_m>d_m\}}\right],
$$
where $Z_m$ has the product spectral degree law. This is an equality if the left side is replaced by the sum of the squared errors relative to $D_TF_m$. For fixed $k$ the right side tends to zero by exponential concentration and the bound $(mn)^k$. That reasoning fails when $k$ grows with $m$.

For every fixed $L>1$, the right side can grow exponentially even **after division by** $\binom{d_m}{k}$ at $k=\lfloor mI\rfloor$. Indeed let $N=2^r$ and use the sign that outputs the parity of $N$ data bits when all $r$ control bits are positive, otherwise one. Its influence is $I=1+r/N$. A spectral sample includes all data bits with probability $1/N$ and otherwise none. Choose $r$ large enough that $2Lr/N<1/2$ and $2LI/N<1$.

Require the first $b_m=\lceil2LmI/N\rceil$ copies to include their data. This event has probability $N^{-b_m}$ and implies $Z_m\ge 2d_m$. For large $m$, $\binom{2d_m}{k}/\binom{d_m}{k}\ge2^k$. Hence the normalized upper estimate is at least
$$
2^{k-rb_m}\ge 2^{mI(1-2Lr/N)-1-r}.
$$
The growth concerns the proposed **upper estimate**. A different choice of lattice point can reduce the actual rounding error. No failure of the sufficient condition for large $L$ follows.

## 3. An exact exclusion for small cutoffs

The balanced 18-bit gate $A_0$ in [the lower-bound note](../PROOF.md) has influence $261/128$ and $H(A_0)/(I(A_0)-1)>6$, also reported in the [Numaro construction](https://numaro.tech/research/fourier-entropy-influence-2026/). The script [derivative_check.py](derivative_check.py) computes the gate directly, certifies the strict comparison with 6 by integer arithmetic and checks the simpler conclusion below.

For balanced iterated composition $f_j$ of $A_0$ with itself on disjoint inputs, the spectral sampling rule gives
$$
\frac{H(f_j)}{I(f_j)}=
\frac{H(A_0)}{I(A_0)-1}(1-I(A_0)^{-j}).
$$
Already at $j=4$ this is greater than 6. At $L=2$ the constant predicted in Section 1 is exactly 6. Its contrapositive thus gives $\liminf_m R_m\ge1$ on this fixed finite sign, even if only $\mathcal A_m$ is used. This is a failure of the sufficient condition itself at $L=2$, unlike Section 2. This particular calculation says nothing about larger cutoffs. See the subsequent obstruction for those.
