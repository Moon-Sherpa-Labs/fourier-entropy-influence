# An obstruction in the original dimension, preserving balance

This strengthens [the deterministic construction](FLAT.md) in a different direction. It concerns the expectation of the best affine measurement statistic, allowing a tail on very small atoms. All logarithms without a subscript are natural, $L=\ln2$.

**Proposition.** For every sufficiently large $n$ and every Boolean sign $f$ on $n$ bits, there is a Boolean sign $g$ on those same bits with
$$
 \Pr(f\ne g)\le2n^{-6},\quad
 |I_i(f)-I_i(g)|\le4n^{-6},\quad |H(f)-H(g)|=o(1),
$$
uniformly in $f$. If $f$ is exactly balanced we may keep $g$ exactly balanced. Every affine subspace $U$ of the label cube of size at least $n^{10}$ satisfies
$$
             p^g(U)\ge \frac{1}{256 n^{12}}\frac{|U|}{2^n}.        \tag{1}
$$
Moreover with $B=B_{p^g}$ as in [FLAT](FLAT.md), $S\sim p^g$,
$$
  \Pr(B(S)>12\ln n+9L+t)\le e^{-t}\qquad(t\ge0).                   \tag{2}
$$
## Proof

Put $\delta=n^{-6}$, $N=2^n$, and independently flip each input sign with probability $\delta$. Write the multipliers as $\xi_x$. For one class $U$ of codimension $k$ let $V$ be the orthogonal complement of its direction, $\ell=|V|=2^k$ and $m=N/\ell=|U|$. Fix $s\in U$. By Parseval for the projection in [WITNESS (1)](WITNESS.md),
$$
       p^g(U)=\frac1m\sum_{C\in\mathbb F_2^n/V}Z_C^2,\qquad
       Z_C=\ell^{-1}\sum_{x\in C} f(x)(-1)^{s\cdot x}\xi_x .
$$
Indeed the projected function at each $x$ in the input coset $C$ equals $(-1)^{s\cdot x}Z_C$. The coset variables are independent.

Write $\ell Z_C=a+X$, where $a$ is its mean, $X$ a sum of $\ell$ independent centered variables of variance $v=4\delta(1-\delta)\ge2\delta$ each, bounded in magnitude by two. Their individual fourth moments are at most $4v$ and expanding gives $\mathbb E X^4\le4\ell v+3(\ell v)^2$. Hence
$$
 \mathbb E(\ell Z_C)^2=a^2+\ell v,\qquad
 \mathbb E(\ell Z_C)^4
 \le8(a^4+4\ell v+3(\ell v)^2)
 \le (32/\delta)(a^2+\ell v)^2
$$
using $8(3+4/(\ell v))\le32/\delta$ for $\delta\le1/2$. This bound is uniform even if the original coset sum is zero. By Cauchy-Schwarz on the event that $Z_C^2$ reaches half its mean,
$$
                   \Pr(Z_C^2\ge\delta/\ell)\ge \delta/128=:b .
$$
Indeed at least half the mean comes from that event with threshold half the mean.

For the number $K$ of successes, $\mathbb E 2^{-K}\le(1-b/2)^m\le e^{-bm/2}$. Thus $\Pr(K<bm/2)\le e^{-(1-L)bm/2}\le e^{-bm/8}$. Otherwise $p^g(U)\ge\delta^2/(256\ell)$. At most $2^{n^2+n}$ systems of $n$ binary equations with right sides are needed to represent all affine classes, using zero padding. So the failure probability of (1) is at most $2^{n^2+n}e^{-n^4/1024}$.

The probability of more than $2\delta N$ flips is at most $e^{-(2L-1)\delta N}$ by bounding the mean of two to the power of the number of flips by $(1+\delta)^N$. For balanced $f$, the counts of flips of the two signs are independent with identical distribution on $N/2+1$ values. Their coincidence probability is at least $1/(N/2+1)$ by Cauchy-Schwarz. Both failure probabilities together are smaller than this for large $n$, so all required events can occur together. Without balance omit this last event. The influence and entropy estimates follow by the same endpoint and total variation argument as in FLAT with disagreement $2n^{-6}$.

For classes in (1), the adjusted log mass is at most $12\ln n+9L$. For a smaller class containing $s$ it is at most
$$
        \ln(1/p^g_s)-nL+10\ln n+L .
$$
The probability that $\ln(1/p^g_S)>nL+t$ is at most $e^{-t}$ by counting atoms. This proves (2). The projection argument here needs no independence of coset sums across different affine classes.

## Implication for the universal question

If the universal ratio is unbounded, the [balanced regular reduction](../vector/REGULAR.md) supplies a sequence with $n\mu_i/\ln n\to1$ uniformly, $H/I\to\infty$ and exact balance. Apply these edits. All three properties persist, but $\mathbb E B(S)\le12\ln n+9L+1=O(I)$. Thus even in this regime the conditional assertion that an unbounded ratio would force $\mathbb E B/I\to\infty$ requires ruling out unbounded ratios themselves. This is an implication conditional on divergence. It supplies no signs with divergent ratio. There is no assertion that a maximizing sign can be changed while preserving exact maximality. The proof is probabilistic and asymptotic. No numerical sampling is used for (1).
