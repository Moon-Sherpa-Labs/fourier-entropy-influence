# Why optimizing the order of the scalar bound cannot suffice

Use [CHAIN](CHAIN.md) and bits. A unate set is monotone in each bit after some fixed input sign changes. At every restriction all crossing edges in a given direction point the same way from the set. Thus the conditional mean of the revealed sign has magnitude exactly $e_j$, the probability of an outside neighbor. In particular $\Delta_j=d_0(e_j)\ge c e_j^2/2$ by the power series in CHAIN (3). This holds at **every** history and for every adaptive order of revealing all the coordinates. Since the codimensions telescope,
$$
             \sum_j\mathbb E g_j^2\le\sum_j\mathbb E e_j^2
                      \le 2(\ln2)b .                              \tag{1}
$$
The expectation includes internal random choices of order if any, taken before observing the next bit.

For $D>0$, sample a step and its history with weight $g_j/D$ relative to its actual history probability. Jensen for the convex $-\log_2$ gives
$$
   \sum_j\mathbb E g_j\log_2(1/g_j)\ge
                  D\log_2[D/(2b\ln2)].                            \tag{2}
$$
Use $e_j/m$ in place of $g_j/D$ and $\Phi(e_j)\ge h_2(e_j/2)\ge(e_j/2)\log_2(1/e_j)$ to obtain
$$
 \sum_j\mathbb E[\Phi(e_j)-2\Delta_j]
                 \ge (m/2)\log_2[m/(2b\ln2)]-2b.                  \tag{3}
$$
Thus even the first Jensen relaxation in (4) of CHAIN can be arbitrarily expensive compared with the true entropy. This conclusion does not require guessing an optimal order.

## Odd majority

Let $A$ be strict majority on $d=2k+1$ bits. We have $b=1$ and
$m=d u_k$, $u_k=\binom{2k}k/4^k$, by counting the tied assignments of the other bits. The product formula for $u_k$ gives $1/(2\sqrt k)\le u_k\le1/\sqrt{k+1}$ at $k\ge1$. The lower bound follows by induction from $u_1=1/2$ and $u_k/u_{k-1}=1-1/(2k)\ge\sqrt{1-1/k}$. The upper bound follows from $\ln(1-x)\le-x$ and the harmonic sum. Thus $D=m-1$ is of order $\sqrt d$. Both (2) and (3) force the respective upper bounds for $B$ divided by $D$ to grow at least as $(1/4)\log_2 d-O(1)$. The upper bound (6) of CHAIN has the same leading coefficient on these sets.

For comparison, $B=H(f)/2$ for the balanced majority sign $f$, because the normalized indicator spectrum has half its mass at zero and half distributed as the sign spectrum. Here $H(f)=O(\sqrt d)$. We give details so the discrepancy is independent of any conjecture.

The mass of the sign at degree $l=2j+1$ is
$$
             W_l=\frac d l\,u_k u_j u_{k-j}\qquad (0\le j\le k).
$$
Indeed the signed derivative on one coordinate is the tie indicator on $2k$ bits. On a uniform tie, the expected product on $2j$ positions is $(-1)^j\binom kj/\binom{2k}{2j}$ by taking the coefficient of $x^{2j}$ in $(1-x^2)^k$. Multiply by $u_k$, square and sum over $\binom dl$ labels. Cancelling factorials gives the formula. The component at an even degree vanishes by oddness. Write $H(f)=H((W_l)_l)+\sum_l W_l\log_2\binom dl$. The first term is at most $\log_2(d+1)$ and the second at most
$$
      d u_k\sum_{j=0}^k u_j u_{k-j}\log_2(\exp(1)d/(2j+1)).
$$
The weights $u_j u_{k-j}$ sum to one by the total influence formula. For $j\ge k/2$ the log is bounded. For $j<k/2$ use $u_j u_{k-j}\le \sqrt2/\sqrt{(j+1)(k+1)}$. On each dyadic interval $2^{-r-1}<(j+1)/(k+1)\le2^{-r}$ the sum of weights is $O(2^{-r/2})$ and the log is $O(r+1)$. This proves the bound. Consequently the missing Jensen gap on these unate sets has order $D\log d$. It cannot be accounted for by any choice of ordering before the scalar relaxation.
