# A test using the coefficient at full parity

For nonconstant signs on $n$ inputs write $p_S=\widehat f(S)^2$, $I=\sum_S|S|p_S$, $H=\sum_S p_S\ln(1/p_S)$ in nats and $C=\sup_{n,f}H/I$. Use expectation-normalized Walsh coefficients. Define
$$
   a_f=|\widehat f([n])|,\qquad
   B(f)=\sum_S\min(p_S,a_f^2),\qquad
   E(f)=\sum_{S:p_S\le a_f^2}p_S .
$$
The empty label is included. If $a_f=0$ both sums are zero. They also satisfy $0\le E\le B\le1$. Then
$$
 \boxed{\displaystyle
   C=\lim_{n\to\infty}\max_f \frac{2\ln n}{I(f)}E(f)
    =\lim_{n\to\infty}\max_f \frac{2\ln n}{I(f)}B(f).}             \tag{1}
$$
There is a stronger concentration statement in §2. Neither result bounds $C$ by an absolute number.

## 1. Upper bound uniform over all signs

For each $i$, $a_f\le\mathbb E|D_i f|=I_i$ since the half-difference has values $0,\pm1$. Thus $a_f\le I/n$. If $I\ge2\ln n$ the two normalized quantities in (1) are at most one. This suffices since the two-bit one-point sign has $H/I=2\ln2>1$. For $0<I<2\ln n$ and large $n$, $a_f^2<1/e$. With $a_f>0$ the function $\eta(p)=p\ln(1/p)$ increases up to $1/e$. Thus for $p\le1/e$,
$$
       \eta(p)\ge\ln(1/a_f^2)\min(p,a_f^2).
$$
At most two probabilities exceed $1/e$. Hence
$$
       \frac{2\ln n}{I} B(f)\le
       \frac{\ln n}{\ln n-\ln(2\ln n)}\,\frac{H}{I}
                  +\frac{4\ln n}{n},                             \tag{2}
$$
using $a_f^2/I\le I/n^2\le1/n$. This bound covers the zero case too by nonnegativity. It gives the desired upper limit when $C<\infty$. The cap on the large probabilities is important, since $\eta(1)=0$.

## 2. One window of probabilities and two windows of sizes

For **any fixed integer sequence** $r=r_n$ with
$$
          \lceil\log_2 n\rceil\le r=o(n),\quad
          L=2r\ln2,\quad w=L^{4/5},\quad \epsilon=e^{-\sqrt L},
$$
consider only balanced signs with $a_f=2^{-r}$ and $I(f)\le L$. At the true label $S$ require
$$
 \Pr\big(L\le-\ln p_S\le L+w,\quad ||S|-I(f)|\le w\big)
                                                       \ge1-\epsilon
$$
and independently at a uniform vertex $X$ require
$$
                   \Pr(|s_f(X)-I(f)|\le w)\ge1-\epsilon,          \tag{3}
$$
where $s_f$ counts changing directions. Let $V_n$ be the maximum of $L/I(f)$ on this class, taken as zero if empty. Then
$$
                      \boxed{\lim_{n\to\infty}V_n=C.}             \tag{4}
$$
The statements allow infinite limits. The upper comparison is exact up to the factor $1/(1-\epsilon)$ because $H(f)\ge(1-\epsilon)L$. In particular no control on the entropy of the exceptional labels is needed. This is a direct test involving the minimum influence on a class specified by concentration.

Fix a nonconstant seed $b$ on $k$ bits with $H_b/I_b>1$. Such seeds suffice for taking the supremum. For each large $n$ set
$$
 m=\left\lceil\frac{L+w/2}{H_b}\right\rceil,\qquad
 N=n-r,\qquad \delta=2^{-r}.
$$
On $N$ nonselector bits use $F=z\prod_{j=1}^m b(x_j)$ with a fresh sign bit $z$ and disjoint copies. Since $r=o(n)$, eventually at least one more site is unused. On the all-positive word of the selector bits replace $F$ by parity of the $N$ bits. The resulting $g$ is balanced on each selector word. The unused bit separates the two spectral supports. Expanding the indicator of the selector word as in [TILT](TILT.md) gives
$$
   a_g=\delta,\quad
   I(g)=(1-\delta)(1+m I_b)+\delta n,\quad
   I(g)/L\longrightarrow I_b/H_b<1.                            \tag{5}
$$
The cost of the selector flips is $r\delta$, using the unused bit for half disagreement. Also $n\delta\le1$. Ordinary product labels with no selector frequency have probability $(1-\delta)^2$ in total. On this component
$$
    -\ln p_S=-2\ln(1-\delta)+\sum_{j=1}^m(-\ln p^{\,b}_{S_j}),
       \qquad |S|=1+\sum_{j=1}^m |S_j|
$$
with independent seed labels. The first mean is $L+w/2+O_b(1)$, the second differs from $I(g)$ by at most one. For sensitivity, except on the selector word and its $r$ neighbors, $s_g=1+\sum_j s_b(X_j)$ at uniform inputs, again with independent summands and the second mean. The omitted probability is $(r+1)\delta$.

Each sum has bounded summands for the fixed seed, since only positive label probabilities can be sampled. Deviations of $w/4$ have probability at most $2\exp(-c_b w^2/m)$ for some $c_b>0$, by the bounded-sum estimate proved in [REGULAR](../leveled/REGULAR.md). A deterministic summand poses no problem. Since $w^2/m$ is of order $L^{3/5}$, the sum of these errors and $(r+3)\delta$ is eventually below $e^{-\sqrt L}$. This proves (3) and the label condition **for each fixed seed**, with no uniform onset in $b$. Consequently $\liminf_n V_n\ge H_b/I_b$. Taking the supremum over seeds only now gives (4).

For $r=\lceil\log_2 n\rceil$, $L/(2\ln n)\to1$, and the label window contributes at least $1-\epsilon$ to $E(g)$ since $p_{[n]}=e^{-L}$. This supplies both lower limits in (1). In this construction every unused product coordinate has $I_i=\delta=a_g$, so one could also impose attainment of the minimum single-site influence. The maximum sensitivity can still reach $N$, since all the nonselectors change the parity on the exceptional word. If $r=\lceil(\ln n)^3\rceil$ the exceptional-probability tolerance in (3) decays faster than every fixed inverse power of $n$. Even this does not control the maximum.

## 3. The zero-tolerance failure

In (3) and its simultaneous label condition, if the error in probability is set to zero while $a_f=2^{-r}$ is kept, the label $[n]$ must satisfy $|n-I(f)|\le w$. But $I(f)\le L$ and $L+w=o(n)$. Thus the zero-error class is empty eventually. More generally this happens whenever the label tolerance is strictly less than $4^{-r}$. There is no justification for replacing a vanishing error by zero. This obstruction is specific to this test. The earlier [amplitude and graph cutoffs](../leveled/LIMITS.md) have their own boundary values.

The reduction isolates a missing estimate. It would suffice to lower-bound $I(f)$ by $\gamma L$ for some absolute $\gamma>0$ on the windows of §2, for any one admissible sequence $r_n$ and all sufficiently large $n$. No such dimension-free $\gamma$ is proved here.
