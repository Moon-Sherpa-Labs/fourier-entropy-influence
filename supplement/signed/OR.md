# A test of the interpolation method on disjunctions

This auxiliary argument records what does and does not transfer from [products of flips](PRODUCTS.md). Its polynomial dependence on the read limit is much weaker than the doubly logarithmic dependence [reported by Correia](https://www.tomdco.com/research/fei-dnf-pdt-robp) for arbitrary read-limited DNFs. Its purpose here is to separate two distinct roles of the read limit. No result from that report is assumed.

Let $J_j$ indicate the event that all bits in $V_j$ equal one, where $d_j=|V_j|\ge1$ and $\mu_j=2^{-d_j}$. Write $A$ for the event of no activation, $Q=\Pr(A)>0$, $f=1-2\mathbf1_A$, $M=\sum_j d_j\mu_j$, and $k\ge1$ for a bound on the number of sets $V_j$ containing any given variable. A common choice of polarity for each bit throughout all clauses is allowed by first complementing some inputs.

## A general lower bound on influence for excluded subcubes

Even with arbitrary polarities, assuming $Q>0$, one has $2 Q M\le k I(f)$. Fix a clause $j$. In every $V_j$-face, $A$ omits at least the vertex specified by the clause. A nonempty proper subset $B$ of a $d$-cube has at least $d$ outgoing undirected edges. Indeed for $d=1$ this holds. At larger $d$ split into halves. If both halves are nontrivial the induction bound gives $2(d-1)\ge d$. With just one nontrivial half at least one crossing edge augments $d-1$. If both are trivial but different there are $2^{d-1}\ge d$ crossing edges. Thus the number of outgoing edges is at least $d|B|/(2^d-1)$, also for empty $B$. Average on faces, counting each boundary edge twice, to give
$$
 \sum_{i\in V_j}I_i(f)\ge2Q\frac{d_j\mu_j}{1-\mu_j}.
$$
Sum over clauses and use the read bound.

## Interpolation with monotone events

Use $\rho,\phi_j,w_j$ from the product note. Apply (1) there to the normalized function $h=\mathbf1_A/\sqrt Q$. Formula (1) uses only real values and unit second moment of the input function, so it applies with $\pi_S=\widehat h(S)^2$ and its entropy $H(\pi)$. Use the family
$$
 F(z,x)=Q^{-1/2}\exp(-4\sum_j\mu_j w_j)\prod_j(1-\phi_j J_j(x)).
$$
At $z=0$ the product equals $\mathbf1_A$ and its derivative vanishes on $A$. Hence only the damping contributes to $\mathbb E[hF'(0)]$.

We use the elementary product-measure fact that two increasing functions have nonnegative covariance, and an increasing and a decreasing function have nonpositive covariance. For one bit it follows from the product of the two increments. Induct on coordinates by the conditional covariance formula, since averaging over a bit preserves monotonicity. Thus $Q\ge\prod_j(1-\mu_j)$ by applying positive correlation successively to the nonnegative decreasing indicators. This gives $-\ln Q\le2\sum_j\mu_j$. On the second edge the logarithm of the undamped Fourier norm including $Q^{-1/2}$ is at most $\sum_j\mu_j+\sum_j|\phi_j|\le2\sum_j\mu_j$, covered by $4\sum_j\mu_j\Re w_j$.

On the first edge put $a_j=\Re w_j$ and $R_j=|w_j|^2$. Then $R_j=2a_j/(1+\rho)$ and $R_j\le(1+1/(4k))^2$. Write
$$
 Z=\mathbb E\prod_j[1+(R_j-1)J_j].
$$
The product for $R_j>1$ is increasing and the other product decreasing, so $Z$ is at most the product of their expectations. For the increasing product, generalized Hölder as in the product note bounds the log expectation by
$$
 \sum_{R_j>1}\mu_j(R_j^k-1)/k\le 2\sum_{R_j>1}\mu_j R_j,
$$
using $R_j^k\le e^{1/2}<2$. For the decreasing product start with every clause forbidden, so the expectation is $Q$. First remove the prohibitions with $R_j>1$, then relax the others to the stated $R_j\in[0,1]$. For a single relaxation from zero to $v\in[0,1]$, denote the remaining decreasing product by $B$. Then $p=\mathbb E[B J_j]/\mathbb E B\le\mu_j$, so the expectation grows by a factor $1+vp/(1-p)\le\exp(2v\mu_j)$. Combining gives
$$
 \ln(Z/Q)\le 4\sum_j\mu_j R_j\le 5\sum_j\mu_j a_j,
$$
which is covered by the squared damping. Thus (1) gives $H(\pi)\le4(4k+1)M$.

Finally $p_S=4Q\pi_S$ for $S\ne\varnothing$. Bounding the empty term by $I/\ln 2$ as in [the cuts note](CUTS.md) gives
$$
 H(f)\le4Q H(\pi)+4Q\log_2(1/Q)+I/\ln 2
 \le [8k(4k+1)+(4k+1)/\ln 2]\,I.
$$
This calculation uses monotonicity for the partition function comparison. The bound from excluded subcubes alone does not supply it. For example, if two clauses demand opposite values of a shared bit, conditioning on the absence of the first can increase the probability of the second. With clauses $x=1$ and $(x=0,y=1)$ the second conditional probability is $1/2$ instead of $1/4$. The whole argument above concerns common polarities, and the first bound alone allows arbitrary polarities.
