# Forcing two different high moments in every completion of an amplitude cutoff

This extends the [maximum sensitivity obstruction](../collars/ROUNDING.md) to high moments of both sensitivity and Fourier degree. It applies to the **amplitude** test, with its stated tolerances. It makes no analogous assertion for the graph spectral projection test.

Use $n=d^2$, $M=\lceil\sqrt d\rceil$, $w=M\ln d$, $\epsilon_d=e^{-(\ln d)^{3/2}}$, and a spanning set $A$ of light edges of degree $d$ at every vertex. Write $B$ for the other edges. The real mean-zero array $g$ lies on the grid $[-1,1]\cap M^{-1}\mathbb Z$ and $\Pr(|g|<1)\le\epsilon_d$. At each vertex the sum of $|g(x)+g(y)|$ over its light neighbors and $|g(x)-g(y)|$ over its heavy neighbors is at most $20w$. Each heavy difference and every individual magnitude jump is at most $\ln d/M$. A completion $b$ is an arbitrary sign agreeing at all saturated values $|g|=1$. Denote its sensitivity at a uniform input by $s_b$ and its Fourier degree under the squared Walsh law by $D_b$. Use probability norms $\|Z\|_p=(\mathbb E|Z|^p)^{1/p}$, with maximum for $p=\infty$.

**Result.** Fix any nonconstant finite sign $f$. For all sufficiently large $d$ there are tests as above such that, for **every** sequence $p=p(d)$ with $p/(\sqrt d\ln d)\to\infty$,
$$
 \boxed{\quad
 \frac{\min_b\|s_b\|_p}{d\ln d}\to20,\qquad
 \frac{\min_b\|D_b\|_p}{d\ln d}\to10 .\quad}                    \tag{1}
$$
The same explicit completion supplies the two upper bounds. At every fixed $1\le h<\infty$, all completions of these tests satisfy the following limits uniformly.
$$
   \frac{\|s_b\|_h}{d},\ \frac{\|D_b\|_h}{d}\ \longrightarrow 1,
       \qquad
   H(b)/d,\ T(g)/d\ \longrightarrow H(f)/I(f).                 \tag{2}
$$
Here $T(g)$ is the entropy of the normalized squared Walsh masses times their sum. The constant 10 concerns the minimum on the constructed tests. No upper bound by 10 on every test is claimed.

## 1. Retaining the seed

Let $k,I_0,H_0$ be the dimension, influence and entropy of $f$. Use the construction of [the earlier rounding note §2](../collars/ROUNDING.md) up to its amplitude $u$, with
$$
 w_0=\sqrt d(\ln d)^{7/8},\quad
 m=\lfloor(d-4w_0-1)/I_0\rfloor,\quad
 r=\lfloor20M(w-w_0)\rfloor .
$$
In brief, $F$ is the product of $m$ disjoint copies with a fresh parity bit. Multiply $F$ by the amplitude
$$
  \left(1-M^{-1}\left\lceil (|s_F-\mathbb E s_F|-w_0)_+\right\rceil\right)_+
$$
to get $u$. Use its changing edges of $F$ with both endpoint sensitivities at most $d$, completed to degree $d$ using $d$ dummy directions as there. Leave $r$ further directions heavy. This fits since $1+mk+d+r=o(d^2)$. The earlier calculation gives $\Pr(|u|<1)=o_f(\epsilon_d)$, the vertex sum at most $20w_0$, and individual jumps in the capped quantities at most $k/M$. In particular $u=F$ at saturation. The fresh parity makes $u$ odd in that input. The estimates use a fixed seed before taking $d$ large.

## 2. Many exceptional centers

On the new $r$-cube choose a binary linear subspace $C$ of codimension
$$
                 l=\lceil 8 M\log_2 r\rceil .
$$
For large $d$ one can choose it so that nonzero vectors of $C$ have weight greater than $4M$ and every nonzero vector in $C^\perp$ has weight between $r/2-\sqrt{rl}$ and $r/2+\sqrt{rl}$. Indeed let $C$ be the kernel of a uniform $l$ by $r$ binary matrix with independent entries. The chance of a nonzero kernel vector of weight at most $4M$ is at most $(4M)r^{4M}2^{-l}$. Each prescribed nonzero sum of rows is uniform, and the probability any such sum misses the interval is at most $2^{l+1}e^{-2l}$ by the bounded-sum estimate. Since $l=o(r)$ both errors tend to zero and the interval excludes zero, so the rows are independent in the linear algebra sense on success. This is an existence argument. No search for a large matrix is used.

Write $\delta=|C|/2^r=2^{-l}$. Define on these new directions
$$
  a(z)=\min(1,-1+\operatorname{dist}(z,C)/M),\qquad
  g(x,z)=\operatorname{sign}(u(x)a(z))\,\min(|u(x)|,|a(z)|)
$$
with value zero at zero product. The second operation is odd and 1-Lipschitz in either argument separately and preserves the grid. Thus the old vertex costs do not increase, including the sums on light edges. The new costs total at most $r/M$. Individual caps hold eventually and the mean is zero. The extra event where $a$ differs from one has probability at most
$$
             \delta V,\qquad V=\sum_{j=0}^{2M-1}\binom rj
                   \le 2M r^{2M},
$$
so $\delta V=o(\epsilon_d)$. This verifies all the required conditions.

Both $g$ and every completion coincide with $F$ off an event of probability $\zeta=o_f(\epsilon_d)$. Hence $\|b-F\|_2\le2\sqrt\zeta$. The normalized Walsh laws differ in total variation by at most $2\sqrt\zeta$ for the signs by Cauchy–Schwarz, and [the entropy estimate](../leveled/LIMITS.md) gives entropy changes $o(1)$ even before dividing by $d$. The sensitivity differs from that of $F$ on a fraction at most $(n+1)\zeta$ by considering the input and all its neighbors. Both random variables are bounded by $n$, so each fixed moment divided by $d^h$ differs by $o(1)$ from that for $F$. For $F$ each of the two counts is one plus a sum of $m$ independent bounded seed counts with mean $I_0$. Their ratios to $d$ tend to one in mean square and remain bounded for this fixed seed, so every fixed positive moment converges. This proves (2).

## 3. Lower bounds valid even for arbitrary completions

Fix all the old and unused inputs with $|u|=1$. Divide $b$ on the new cube by this fixed value of $u$. Its negative set $E$ contains all centers, and lies in their disjoint radius $2M-1$ balls. Distinct such balls have no adjacent vertices. Put $\alpha=|E|/2^r$, so $\delta\le\alpha\le\delta V$.

In each ball choose a point of $E$ furthest from its center. All outward flips leave $E$, so at least a fraction $\delta$ of the fiber has sensitivity at least $r-2M+1$ on the new directions. This gives
$$
         \|s_b\|_p\ge (r-2M+1)\big[\Pr(|u|=1)\delta\big]^{1/p}.
$$
For the Fourier claim, count internal edges of $E$ by the farther endpoint, using the distance to the associated center. There are at most $(2M-1)|E|$. Thus its undirected boundary has size at least $(r-4M+2)|E|$ by subtracting **twice** the internal count from $r|E|$. Each boundary edge is counted at both endpoints, so the influence on this fiber is at least $2\alpha(r-4M+2)$. The nonempty spectral mass there is $4\alpha(1-\alpha)$ by the constant coefficient. Conditional on a nonempty label the mean degree is at least $(r-4M+2)/2$. Jensen on the fiber and averaging in the fixed inputs therefore give, for $p\ge1$,
$$
      \|D_b\|_p\ge \frac{r-4M+2}{2}
       \big[\Pr(|u|=1)\,4\delta(1-\delta V)\big]^{1/p}.
$$
Indeed the averaged restriction law is the projection of the full label onto the $r$ directions by Parseval, and the full size dominates the projected size. The two bracketed factors to the power $1/p$ tend to one under the stated growth condition since $l=O(\sqrt d\ln d)$. The maximum case follows by taking $p\to\infty$ or by monotonicity.

## 4. Matching completion and the scope of the obstruction

Take $b(x,z)=F(x)(1-2\mathbf1_C(z))$. This is a valid completion because $a=-1$ only on the centers and $a=1$ outside the balls. Its sensitivity is bounded by $r+1+mk$. The indicator of $C$ has Fourier coefficients $\delta$ on $C^\perp$ and zero elsewhere by character orthogonality. Thus its degree in the new directions is at most $r/2+\sqrt{r l}$. The degree from $F$ is at most $1+mk=O_f(d)$. This proves the upper bounds of (1), since $r/(d\ln d)\to20$ and $l/r\to0$.

For these tests the probability of a nonempty label of every completion tends to one, because $F$ is balanced. Thus for $K$ proportional to $d$, the single-moment hypothesis of [MOMENT](MOMENT.md) fails for **every** completion. Even $K\asymp d/\ln d$ is high enough for (1). The divergence can coexist with (2). If errors on a tiny fraction of saturated inputs are permitted, $F$ itself is a high-correlation replacement with degree $O_f(d)$. The implied constant depends on the seed. Consequently this construction does not defeat the unrestricted replacement option of [CORRELATION](CORRELATION.md) or the earlier average-influence reduction. It does rule out obtaining the needed uniform degree moment by demanding exact preservation of all saturated values on every amplitude test.
