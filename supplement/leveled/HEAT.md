# Random walks with at most d edges missing at every vertex

Consider any spanning subgraph $B$ of the $n$-cube with minimum degree at least $n-d$, $0\le d\le n$. Write $L_B$ for the graph Laplacian (one term $(e_x-e_y)(e_x-e_y)^{\mathsf T}$ per unordered edge) and $K_t=e^{-tL_B}$ for $t\ge0$. Use $N=2^n$ and $w_s=\chi_s/\sqrt N$. Define
$$
       q_s(t)=w_s^{\mathsf T}K_t w_s,\qquad
       b_s(t)=-\ln q_s(t),\qquad Z(t)=\sum_s q_s(t).
$$
All these $q_s$ are strictly positive and at most one for finite $t$. These are **unnormalized** diagonal entries in the Walsh basis. Prices may use the entire graph.

## 1. Sharp return bound

For every vertex $x$,
$$
       K_t(x,x)\le ((1+e^{-2t})/2)^{n-d},\qquad
       Z(t)=\operatorname{Tr}K_t\le2^d(1+e^{-2t})^{n-d}.           \tag{1}
$$
For equality take the subgraph that never flips the first $d$ bits. This estimate holds at every time, including zero, and gives a bound on each low-eigenvalue subspace without a component expansion assumption.

Indeed the continuous-time walk flips across each available edge at rate one. Its transition matrix is $K_t$, for instance by using a Poisson clock of rate $n$ with uniform direction proposals and rejecting missing edges ($n=0$ is trivial). From a point at distance $j$ from $x$, at most $j$ neighbors are closer and at least $n-d-j$ are farther. Compare with the distance from the origin in the full $(n-d)$-cube, a birth-death process jumping up at rate $n-d-j$ and down at rate $j$. Couple the latter below the first distance, starting at zero. While the distances differ let the two walks move independently. Single jumps preserve order until equality. At equality couple every up jump of the smaller walk with an up jump of the first, and every down jump of the first with a down jump of the smaller walk. Use the nonnegative leftover rates for single jumps away from equality, choosing a uniform available edge of the indicated type for the first walk. This specifies a finite-state generator with the required marginals even though the first distance alone need not be Markov. It proves stochastic domination. The smaller walk is at zero with probability $((1+e^{-2t})/2)^{n-d}$ by independent flips, giving (1).

For the spectral projection $\Pi_\lambda$ onto all eigenvalues of $L_B$ at most $\lambda\ge0$,
$$
   \Pi_\lambda(x,x)\le e^{t\lambda}((1+e^{-2t})/2)^{n-d},
   \qquad \operatorname{rank}\Pi_\lambda\le e^{t\lambda} Z(t) .     \tag{2}
$$
This follows by diagonalizing $L_B$. In particular for $n=d^2$, $t=\ln d$ and $\lambda=1/t$ with $d\ge2$, the rank is at most $e^2 2^d$, and each diagonal entry is at most $e^2 2^d/N$. At $\lambda=0$ the $t\to\infty$ bound implies that there are at most $2^d$ components and each has at least $N/2^d$ vertices. These are statements about the graph eigenbasis. A low rank alone gives no such bound on the number of Walsh coordinates in a vector.

## 2. The graph prices on near-invariant signs

For any sign $f$ put $p_s=\widehat f(s)^2$ and $P(t,f)=\sum_s p_s b_s(t)$. Then
$$
              \boxed{\quad H(p)-\ln Z(t)\le P(t,f)
                          \le H(p)+2t I_B(f).\quad}               \tag{3}
$$
The left inequality is the entropy comparison with the probability $q/Z$. For the right, let $u=f/\sqrt N$. For any positive matrix $K$ of size $N$ let $q_s=w_s^{\mathsf T}K w_s$. For any probability vector $r$ with strictly positive components,
$$
             K\preceq\sum_s (q_s/r_s) w_sw_s^{\mathsf T}.
$$
Indeed for a vector with coefficients $z_s$ in this basis, its squared norm after applying $K^{1/2}$ is at most $(\sum_s |z_s|\sqrt{q_s})^2\le\sum_s z_s^2 q_s/r_s$. The matrix logarithm preserves the order by the inverse integral in [the earlier coupling calculation](../lattice/COUPLING.md). For $K=K_t$ evaluate on $u$ and take $r\to p$ through positive laws. Zero labels have zero contribution, so
$$
       -2t I_B(f)=u^{\mathsf T}\ln K_t\,u
                \le\sum_{p_s>0}p_s\ln(q_s(t)/p_s)=H(p)-P(t,f).
$$
This proves (3). The argument works for any unit scalar vector with the Rayleigh quotient in place of $2I_B$, and for any trace-one positive matrix by taking the corresponding trace. No entropy cancellation assumption enters this argument.

For [the regular tests](REGULAR.md) with $t=\ln d$ the loss on the left is at most $d\ln2+1$ and the error on the right is at most $2 e^{-d^{2/3}}\ln d$. Thus, putting $P_d=\max_{A,f}P(\ln d,f)/d$ on those tests,
$$
       C-\ln2\le\liminf_d P_d\le\limsup_d P_d\le C .               \tag{4}
$$
In particular a uniform bound $P_d\le K$ would imply $C\le K+\ln2$. This is a criterion for finiteness. (1) has supplied the required normalization at the indicated time, but a bound on the price expectation remains to be proved.

## 3. How fast the price grows

Let $\mu_s$ be the spectral law of $L_B$ at $w_s$, with probability equal to squared length of projection into each eigenspace. Then $q_s(t)=\int e^{-t\lambda}d\mu_s(\lambda)$. Put $a_s(t)=b_s'(t)$. It is the mean eigenvalue under the tilt by $e^{-t\lambda}$, and $a_s'(t)$ is minus its tilted variance. Thus
$$
  0\le a_s(t)\le a_s(0)=
      \frac4N\#\{xy\in B:\chi_s(x)\ne\chi_s(y)\}\le 2|s|,
      \qquad P(t,f)=\int_0^t\sum_s p_s a_s(u)\,du .                \tag{5}
$$
For the regular tests the integral through time one is at most $2(d+e^{-d^{2/3}})$. To prove (4) uniformly bounded it would suffice to control the rest through $\ln d$ by a constant times $d$. Bounding (5) throughout by its initial value loses a logarithm.

A subtlety is that at time $\ln d$ this price need not be a feasible **matrix certificate** from [DUAL](../conductance/DUAL.md). For instance, if a sign is exactly constant on the components of $B$ but has a positive nonzero frequency with $q_s(t)<1$, then $P(t,f)>0$ while its heavy-edge energy vanishes. A bound on the normalization and the order-preserving property of the logarithm do not prove the desired domination of a diagonal in the Walsh basis by $tL_B$. The inequality in (3) includes the output entropy itself.
