# Sharp losses when a scaled integer table is rounded to a sign

This concerns a separate rounding step one might attempt after [integer approximation](INTEGER.md). It does not assume the edge or grid conditions of the [amplitude cutoff](../leveled/LIMITS.md).

## 1. A uniformly valid average bound

On $n$ fair bits set $\mathcal E(u)=\sum_s |s|\widehat u(s)^2$. Equivalently,
$$
 \mathcal E(u)=2^{-n-1}\sum_{xy\text{ unordered neighbors}}(u(x)-u(y))^2 .
$$
Indeed the expected squared difference across a flip of $i$ is $4\sum_{s\ni i}\widehat u(s)^2$, and summing over inputs counts each edge twice. For a sign this is its influence. Let $F$ be a sign, $G$ an integer table of degree at most $d$, $g=G/a$ with $a>0$, $R=g-F$, $\epsilon=\|R\|_2^2$ and $Q=\mathcal E(R)$. Use $b_t=2\mathbf1_{g\ge t}-1$.

For every $t\in[-1/2,1/2]$, $\Pr(b_t\ne F)\le4\epsilon$. For at least one such threshold,
$$
 \boxed{\displaystyle
 I(b_t)\le I(F)+\min\{8n\epsilon,\ 4a Q,\ 4\sqrt{2n\epsilon Q}\},
 \qquad Q\le d\epsilon+\sum_{|s|>d}|s|\,p_F(s).}                 \tag{1}
$$
In particular if $\deg F\le d$, the last two error terms can be bounded respectively by $4ad\epsilon$ and $4\epsilon\sqrt{2nd}$.

To prove this, count changing edges of $F$ at full cost. On other edges a threshold crossing requires an endpoint with $|R|\ge1/2$, an event at at most $4\epsilon\,2^n$ vertices that also contains every disagreement with $F$. There are thus at most $4n\epsilon\,2^n$ candidate unordered edges. For uniform $t$ in this unit interval the crossing probability on such an edge is at most $|R(x)-R(y)|$. The difference is a multiple of $1/a$ because $F$ is the same at both endpoints. Its absolute value is thus at most $a(R(x)-R(y))^2$. Use this, the candidate count alone or Cauchy–Schwarz on the candidate set, multiplying each unordered-edge total by $2/2^n$. All three bounds hold on the same expectation, which proves the assertion for some threshold. The bound on $Q$ is Parseval split at $d$. In the separate case $a=1$ even a fixed threshold at zero has $I(b_0)\le4\mathcal E(G)$, by squared differences on every crossing edge.

## 2. An explicit obstruction at almost perfect correlation

Use integers $q\ge1$, $d\ge 2q$, $h=d-q$, even $a\ge4$, and $N=a^2-1=2m+1$. On $d$ bits let $F$ be their parity, and let $J$ indicate that the first $q$ of them are all positive. Write $\tau=2^{-q}$. On $N$ additional disjoint blocks of $h$ bits let $X_i$ be their parities and put
$$
 n=d+hN,\qquad Z=\sum_{i=1}^N X_i,\qquad
                  G=a(1-J)F+J Z .                              \tag{2}
$$
This is an integer table of **exact** degree $d=I(F)$. The part on the first $d$ bits has coefficient $a(1-\tau)$ at their full set. Each term $JX_i$ has degree at most $q+h=d$ and does not contribute there. We have
$$
 \langle F,g\rangle=1-\tau,\quad
 \|g\|_2^2=1-\tau/a^2,\quad
       \epsilon=\tau(2-1/a^2),\quad Q\le d\epsilon .
$$
Indeed $F$ is balanced conditionally on each of $J=0,1$ because $h>0$, and $\mathbb E Z^2=N$. Every normalized degree moment of $G$ is at most $d$.

For $t>1$ or $t\le-1$, $b_t$ is constant on $J=0$, so $|\langle F,b_t\rangle|\le\tau$. For **every** $-1<t\le1$, $b_t=F$ off the selector and is a threshold of $Z$ on it. Its correlation is $1-\tau$. All these thresholds satisfy
$$
 I(b_t)\ \ge\ \tau hN \frac{\binom{2m}{m+\ell}}{4^m}
        \ \ge\ c\,\tau h a,\qquad
 \max_x s_{b_t}(x)\ \ge\ h(N+1)/2,                              \tag{3}
$$
where $2\ell$ is the unique even integer in $[at-1,at+1)$ and $c>0$ is absolute. To see the endpoints, a flip in a parity block switches precisely when the sum of the other $N-1$ parities is at least $at-1$ and strictly below $at+1$. Thus $|\ell|\le a/2$. The first inequality is the exact contribution of the $hN$ added sites. For maximum sensitivity take the adjacent attainable layers $2\ell-1$ and $2\ell+1$. From below, $m+1-\ell$ negative parities may flip upward. From above, $m+1+\ell$ positive parities may flip downward. Each block supplies $h$ sensitive sites.

Here is an elementary uniform constant. By induction $\binom{2m}m/4^m\ge1/(2\sqrt m)$ for $m\ge1$, using $(2m+1)/(2m+2)\ge\sqrt{m/(m+1)}$. By symmetry let $l=|\ell|$. The ratio to the central binomial coefficient equals
$$
 \prod_{j=1}^l\frac{m-j+1}{m+j}
 \ \ge\ \exp[-l^2/(m-l+1)]\ge e^{-1}
$$
using $\ln(1+x)\le x$ on the reciprocal factors and $m=(a^2-2)/2$. This proves (3), for example with $c=1/(4e)$. The opposite tie convention follows by sign reversal and changing the threshold accordingly.

## 3. Scope and uniformity

Take $a=2^{2q}$ and $d=8q$. Then $\ln\|G\|_2\le d\ln2/4$, $\epsilon\le2^{1-d/8}$, and every common threshold of absolute correlation at least a fixed $\rho>0$ has
$$
                         I(b_t)/I(F)\ \ge\ (7c/8)2^q
$$
eventually. In particular $G$ has no zeros, so tie-breaking at zero cannot help. This lower bound on excess influence has the order of both $ad\epsilon$ and $\epsilon\sqrt{nd}$ in (1). Thus along this sequence neither scale can be removed from the estimate using these hypotheses. Taking $d=q^2$ for $q\ge2$ instead yields $\ln\|G\|_2=o(d)$ with vanishing squared error and the same divergence up to constants, now with subexponential error decay in $d$.

The target $F$ itself has zero entropy. This example rules out a conversion of general scaled integer approximations by a common threshold, even if the threshold is selected after seeing the table. It permits other repairs, including using $F$ on the exceptional set. Its scaled table need not be bounded by one, and its ambient dimension differs from $d^2$. Clipping to $[-1,1]$ preserves all thresholds in $(-1,1]$ but need not preserve degree. The valid upper direction of the earlier cutoff comparison uses different hypotheses and still holds.
