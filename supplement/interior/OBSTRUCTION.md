# The separate positive integral has linear loss, even for vanishing influence

Use [AVERAGING](AVERAGING.md). Write
$$
  \mathfrak A(f)=\int_0^Q(1-q/Q)\frac{2\bar A(q)}{q^2}\,dq,\qquad
  \mathfrak K(f)=\int_0^Q(1-q/Q)\frac{\bar\Delta(q)}{q^2}\,dq,
              \quad Q=2/3 .
$$
Their difference is $Z_f(Q)$. All entropies are in nats.

For every sign on $N$ inputs, $\mathfrak A(f)\le (N-1) I(f)$. Indeed $A_{ij}\le v_j$ by the block inequality $(ad-bc)^2\le(a^2+b^2)(c^2+d^2)$. It vanishes when $i$ is fixed. Condition on $i$ live, using that its bias is still symmetric and $\pi_j$ affine separately in each other bias. Thus $\bar A_{ij}\le(3q/2)q I_j(f)$. Integrating gives the assertion.

We construct signs on $N=n+k$ inputs, $n\ge4$, $k=\lceil2\log_2 n\rceil$, $\delta=2^{-k}$ with
$$
  \mathfrak A(f)\ge \delta\, n(n-1)/1152,\quad
  I(f)\le\delta(n+2k),\quad
  \max_i I_i(f)\le 2\delta,\quad H(f)=O(I(f)).
                                                                    \tag{1}
$$
Thus $\mathfrak A/I$ grows on the order of $N$. The same holds for $\mathfrak K/I$ by (4) of AVERAGING, (1) there and comparison with hard restriction. Indeed $\bar G(Q)/Q\ge0$ gives $Z_f(Q)\ge-7I/3$, and $B(Q)\le C_N I$ alone would give a dimension-dependent upper bound. A direct bound $B(Q)=O(I)$ for the constructed family is supplied below.

## 1. A random table on the data inputs

First use a random sign $g$ on $n$ variables with independent fair values at the vertices. For fixed $i\ne j$ and fixed other biases, fix an exterior label $T$. At the four corners in $i,j$ let $r_1,r_2,r_3,r_4$ be the derivatives $b_T$ of the four sections in rectangle order. They are independent, mean zero, with identical variance $\sigma_T^2$. As linear combinations of independent signs their fourth moments are at most $3\sigma_T^4$ by expanding the fourth power and retaining even multiplicities. By Parseval in the exterior, $\sum_T u_T\sigma_T^2=1$.

Let $D=(r_1r_4-r_2r_3)/4$. This is, up to sign, the determinant of the coefficients of $1,X_i,X_j,X_iX_j$ of the bilinear interpolation. The two changes of basis from endpoint values each have determinant of magnitude $1/2$. Translation of the origin in each variable preserves the determinant. Hence the determinant $ad-bc$ of [GENERATOR §2](GENERATOR.md) is $\pm u_T\sqrt{u_i u_j}\,D$. Independence and symmetry give
$$
    \mathbb E_g D^2=\sigma_T^4/8,\qquad
    \mathbb E_g D^4\le3\sigma_T^8/32,\qquad
    \mathbb E_g |D|\ge\sigma_T^2/(4\sqrt3).
$$
The last inequality follows from Hölder applied to $|D|^{2/3}|D|^{4/3}$. Also
$\mathbb E_g(a^2+b^2)=u_T\sigma_T^2(1+x_j^2)/2\le u_T\sigma_T^2$ by averaging the two independent $j$ sections and using Parseval in $i$. Cauchy–Schwarz with denominator $a^2+b^2$ therefore gives
$$
     \mathbb E_g\frac{(ad-bc)^2}{a^2+b^2}
                       \ge u_T u_i u_j \sigma_T^2/48 .              \tag{2}
$$
Use zero for $0/0$ in this calculation. The determinant vanishes when the denominator is zero. The case $u_T\sigma_T^2=0$ is trivial. Summing, then averaging biases gives $\mathbb E_g\bar A_{ij}\ge q^2/48$.

## 2. Rare control event

Let $B$ be the indicator of all $k$ new inputs equal to $+1$ and take $f=1+B(g-1)$. Keep only blocks with **both** nonempty control label $U$ and nonempty exterior data label $T$. Differentiating on $U$ introduces $g-1$, and differentiating also on $T$ removes its constant term. All four entries in this block are consequently those of $g$ multiplied by the signed amplitude $\sqrt{u_U} b_U(B)$. The term of $A$ is multiplied by $u_U b_U(B)^2$. The assertion for all $T$ in the preliminary argument was false. See [the failed comparisons](obstruction-debug.txt).

Summing over $U\ne\emptyset$ gives the multiplier $m(1-m)$ where $m=\prod_{\ell=1}^k(1+x_\ell)/2$ on the controls. Its expectation is $\delta[1-(1-q/2)^k]$ by independence. For the separate sum in (2) over $T\ne\emptyset$ the retained weight is $1-\sigma_\emptyset^2$, with $\sigma_\emptyset^2=\prod_{\ell\ne i,j}(1+x_\ell^2)/2$ on the data sites, since the exterior averaging probabilities have this sum of squares. Its mean retained weight is $1-(1-q/2)^{n-2}$. Independence of the two groups therefore gives
$$
  \mathbb E_g \bar A(f)\ge
    \frac{\delta n(n-1)q^2}{48}[1-(1-q/2)^k]\,[1-(1-q/2)^{n-2}] .
$$
Use $k\ge4$ and $n-2\ge2$. Integrating on a wider fixed interval recovers the constant in (1). Explicitly
$$
 \frac1{24}\int_{1/6}^{1/2}
       (1-3q/2)[1-(1-q/2)^4]\,[1-(1-q/2)^2]\,dq
          =\frac{14813807}{15049359360}>\frac1{1152}.
$$
To check the value, expand the two brackets. For terms of total degree $s$ multiply the coefficient by the increment of $q^{s+1}/(s+1)-3q^{s+2}/(2s+4)$ and divide the sum by 24. Thus some $g$ has $\mathfrak A(f)\ge\delta n(n-1)/1152$. This choice has the asserted influence bounds because each data bit requires the control event and a control bit requires all other controls positive. Moreover the general upper estimate gives $I(f)\ge\delta n(n-1)/(1152(N-1))$. In particular $I(f)=\Theta(\delta n)$ and tends to zero. Since the sum of data influences is $\delta I(g)$, $I(g)=\Omega(n)$ for large $n$. Some active vertex of $f$ then has sensitivity $\Omega(n)$, despite the tiny average.

The probability that $f=-1$ is at most $\delta$. Every restriction has nonempty spectral probability at most four times its negative-input probability. For a random hard restriction with any retention, the expectation of that input probability is the original negative-input probability. The spectral entropy of a restriction with nonempty mass $v$ is at most $h(v)+vN\ln2$ by the chain rule. By concavity, averaging gives at most $h(4\delta)+4\delta N\ln2=O(\delta n)$ since $4\delta\le1/2$. This proves both $H(f)=O(I(f))$ and $B(Q)=O(I(f))$. It completes (1) and the two-sided order estimate for $\mathfrak K/I$.

## 3. Scope

This is an existence proof by a finite random choice, with the sign selected after integration. It does not require one table to attain the expectation at every bias or every $q$. The lower bound for $\mathfrak A$ already comes from a fixed interval separated from zero. Both discarded terms can exceed the desired bound by a factor proportional to the ambient dimension. Neither this construction nor [the earlier oscillation family](../curvature/OSCILLATION.md) gives an unbounded Boolean entropy-to-influence ratio.
