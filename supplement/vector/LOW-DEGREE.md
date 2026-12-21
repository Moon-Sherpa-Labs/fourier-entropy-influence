# Failure of a low-degree Boolean approximation criterion

**Post-audit result.** This disproves the proposed sufficient condition (4) in [INDICATORS](INDICATORS.md). The example meets all the conditions in that note, including both spectral concentration requirements. Its own ratio tends to 4. The argument concerns exact degree of the approximating Boolean event in the original bits. The gate-count averaging here uses disjoint gates and is related to [the earlier obstruction](../activation/HIDDEN.md), where the restriction to polynomials of the chosen gate outputs was essential.

## 1. The event

Let $r$ be a growing integer. Use
$$
        t=r^4,\qquad g=r^3,\qquad m=\lfloor 2^r/r^2\rfloor,
        \qquad d=mt,\qquad q=2^{-r},\quad p=2^{-t}.
$$
Take $m$ disjoint blocks, each consisting of $g$ groups of $r$ bits. A bad group is all zeros. Let $M_j$ be the event that all $t$ bits of block $j$ are ones. Let
$$
 A=\{\text{no bad group anywhere}\}\cap\bigcup_{j=1}^m M_j ,
 \qquad A_j=\{\text{no bad group anywhere}\}\cap M_j .
$$
The coordinate symmetry group is transitive by permuting blocks, groups within each block and bits within each group.

Write $L=(m-1)g$ and $s=(1-q)^L$. Then $Lq\sim r$, $s=\exp(-(1+o(1))r)$, $\Pr(A_j)=ps$ and $\Pr(A_j\cap A_h)\le p^2$ for $j\ne h$. Consequently
$$
        mps-\binom m2 p^2\le\mu=\Pr(A)\le mps,\qquad
        \mu\sim mps,\quad b=\log_2(1/\mu)=t+O(r).
$$
In particular $b/d\to0$. In the rest of the proof all quantities $h,w,\sigma$ use the indicator normalization of [REGULAR](REGULAR.md).

## 2. The spectral conditions

Let $v_j=\mathbf1_{A_j}/\sqrt{ps}$ and $v=\mathbf1_A/\sqrt\mu$. The vector $v$ differs in $L^2$ from $m^{-1/2}\sum_j v_j$ by $O(\sqrt{mp/s})$. Indeed the squared difference between the unnormalized union and sum is bounded pointwise by $Z(Z-1)$ for $Z=\sum_j\mathbf1_{A_j}$, whose mean is at most $m(m-1)p^2$. Divide by $mps$ and use the preceding relative bound on $\mu$ to change normalization.

Under the squared Fourier law of each $v_j$ the subset chosen in block $j$ is uniform over $2^t$ possibilities. Each of the $L$ remaining groups independently contributes a nonempty label with probability $q$ by the spectrum of the complement of a point. Let $\mathcal T_j$ consist of tuples for which

* the main subset has size within $r^3$ of $t/2$, and
* at most $r^2$ outside groups have nonempty labels.

The mass outside $\mathcal T_j$ is at most $2e^{-2r^2}+(eLq/r^2)^{r^2}$. For the first term apply exponential Markov to the centered binomial with moment generating function $\cosh(z/2)^t\le e^{tz^2/8}$, optimizing at $z=4r^3/t$ and using both signs. For the second term use the union bound for $r^2$ specified successes. By the triangle inequality and Parseval, the squared $\ell^2$ mass of $\widehat v$ outside $\mathcal T=\bigcup_j\mathcal T_j$ is at most
$$
 \left[O(\sqrt{mp/s})+\sqrt{m\{2e^{-2r^2}+(eLq/r^2)^{r^2}\}}\right]^2
 =o(1/d).
$$
In particular interference between modes does not invalidate this estimate. On $\mathcal T$, label sizes lie between $t/2-r^3$ and $t/2+2r^3$, and
$$
 |\mathcal T|\le m\,2^t\sum_{a=0}^{r^2}\binom La 2^{ra}
                        \le 2^{t+O(r^3)}.
$$
Thus $w\sim t/2$, with concentration of $|S|/w$ at one. Transitivity gives $w_i=w/d$ identically. Therefore $D/b=(2w-b)/b\to0$ and $\max_i|2d w_i/b-1|\to0$. Also $b\le h\le1+\log_2|\mathcal T|+o(1)$ by splitting off the exceptional mass. Since surprise is always at least $b$, Markov applied to its excess over $b$ shows $-\log_2\sigma_A(S)/h\to1$ in probability. In this family $(h+b)/w\to4$.

## 3. Any Boolean event of degree polynomial in $r$ has vanishing normalized overlap

Let $E$ be nonempty with $\mathbf1_E$ a polynomial of degree at most $D_0$ in the input bits, where $D_0$ is at most any fixed polynomial in $r$. For each $j$ condition on $M_j$. For $0\le z\le L$ let $P_j(z)$ be the conditional probability of $E$ given additionally that exactly $z$ outside groups are bad.

This is a polynomial of degree at most $D_0$ on the integer grid. To see this, condition on the full outside vector of bad-group indicators first. The outside groups remain independent. The conditional mean of each monomial is a product of one affine factor per group touched by the monomial, using at most $D_0$ distinct groups. Averaging a product of $a$ distinct bad indicators given the count $z$ gives $\binom za/\binom La$. Linearity proves the assertion even though the original polynomial can inspect every input bit.

**Elementary mesh estimate.** If a polynomial $P$ of degree $D_0$ satisfies $0\le P(j)\le1$ on the integers $0,\ldots,L$, then for $4D_0^3\le L$,
$$
                    \sup_{[0,L]} |P'|\le 8 D_0^3/L .
$$
For positive degree, rescale to $[-1,1]$ and let $M$ be its supremum in absolute value. The expansion in $T_i(\cos\theta)=\cos(i\theta)$ has coefficients bounded by $2M$ by cosine orthogonality. The derivatives of $T_i$ are bounded by $i^2$ by $|\sin(i\theta)|\le i|\sin\theta|$, with endpoints by continuity. Rescaling gives $\sup|P'|\le4D_0^3 M/L$ since $\sum_{i=1}^{D_0}i^2\le D_0^3$. The nearest grid point is at distance at most $1/2$, giving $M\le1+2D_0^3 M/L\le1+M/2$. Constant polynomials satisfy the estimate directly.

Given $M_j$, the outside count is binomial of mean $Lq$. The mesh estimate applies for all large $r$, so
$$
     |\Pr(E\mid M_j)-P_j(0)|\le 8D_0^3 q=:\epsilon_r\longrightarrow0
$$
uniformly over all $j$ and all such $E$. Write $z_*=(1/m)\sum_j P_j(0)$. Then
$$
 \Pr(A\cap E)\le mps\,z_*,\qquad
 \Pr(E)\ge mp(z_*-\epsilon_r)-\binom m2p^2 .
$$
If the normalized squared overlap is at least some $\delta>0$, then $\Pr(A\cap E)\ge\delta\mu$ and $\Pr(E)\le\mu/\delta$ by the trivial two upper bounds on the intersection. The first forces $z_*\ge\delta(1-o(1))$. The second then contradicts the lower bound for $\Pr(E)$, because $\mu/(mp)\sim s\to0$. Hence
$$
    \sup_{0<\Pr(E),\ \deg\mathbf1_E\le D_0}
        \frac{\Pr(A\cap E)^2}{\Pr(A)\Pr(E)}\longrightarrow0.
$$
In particular this holds for every fixed multiple of $b$ and even every fixed power of $b$.

**What survives.** The same cell has nearly all its spectral mass on $2^{t+O(r^3)}$ labels. Thus sparse approximation of the real indicator in Fourier space can succeed while every low-degree Boolean event fails the overlap test. This example separates those two possible sufficient criteria.
