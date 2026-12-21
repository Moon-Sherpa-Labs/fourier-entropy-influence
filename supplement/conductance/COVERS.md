# Overlapping sets of directions and cycles of dependence

All entropies are in nats. Use [CHAIN](CHAIN.md), with the same normalization. For a set $T$ of directions let
$$
 F(T)=\mathbb E H(p^{\mathrm{sec}}_T),\qquad
 I(T)=\sum_{i\in T}\Pr_p(i\in S),\qquad
 V(T)=\frac1N\sum_{e\parallel T}\|v_x-v_y\|,
$$
where the expectation fixes all sites outside $T$ uniformly, and $p^{\mathrm{sec}}_T$ is the Walsh law of that unit section. The edge sum includes edges in any one direction of $T$. Define $E_c(T),R_c(T)$ by restricting the energy and reciprocal edge sums of [DUAL](DUAL.md) in the same way. Each quantity except $F$ is additive in directions, and $I(T)\le V(T)\le\sqrt{E_c(T)R_c(T)}$. In particular $I([n])$ is ordinary influence for signs. The spectral marginal on $T$ is the average section law. Its entropy $H_T$ need not equal $F(T)$.

## 1. Two ways of joining sections

For any disjoint $A,B$,
$$
 F(A\cup B)\le F(A)+F(B)+2I(A\cup B).                             \tag{1}
$$
Indeed condition first on the other bits. The exact difference within the section is
$$
 \mathsf I(S_A;X_B)+\mathsf I(S_B;X_A)-\mathsf I(S_A;S_B),
$$
using the two mixed laws from [CHAIN (4)](CHAIN.md). The first two terms are at most twice the influences of $B,A$ in the section, and averaging preserves those influences by Parseval. This proves (1). The negative term can matter. Iterating on a binary tree of disjoint blocks $T_j$ covering $[n]$, with leaf depths $l_j$, gives
$$
                    H(p)\le\sum_j F(T_j)+2\sum_j l_j I(T_j).       \tag{2}
$$
For $m$ blocks one may take all depths at most $\lceil\log_2 m\rceil$. Alternatively use depths at most $\lceil\log_2(I([n])/I(T_j))\rceil$ for positive-cost blocks by a binary prefix code. Indeed the sum of two to the negative proposed lengths is at most one, so placing dyadic intervals from largest to smallest gives such a code. Zero-influence directions can be omitted since the field is constant along them. Unary vertices can be contracted.

A different joining rule uses a fractional cover, finite weights $w_T\ge0$ with $\sum_{T\ni i} w_T\ge1$ for all directions. Let $\tau=\sum_T w_T$. By thinning the sets one can have exact coverage one at each direction without changing $\tau$ if the allowed sets are hereditary. Specifically for a set drawn with probability $w_T/\tau$, keep each $i$ in it with probability $1/\sum_{B\ni i}w_B$. Retain the empty set if necessary. Below use the resulting weights, writing $w_T$ again. The chain rule for entropy in a common order and conditioning on fewer past bits give $H(p)\le\sum_T w_T H_T$. By CHAIN (4), $H_T\le F(T)+2I(T^c)$. Therefore
$$
                 H(p)\le\sum_T w_T F(T)+2(\tau-1)I([n]).           \tag{3}
$$
This also holds for an exact fractional cover without any hereditary assumption.

## 2. Logarithmic loss in the weight of a cover

Suppose a hereditary family of sets has a fractional cover of total weight $\tau$, and on all its members either
$$
      F(T)\le B V(T) \qquad\text{or, throughout instead,}\qquad
      F(T)\le B\sqrt{E_c(T)R_c(T)}.                                \tag{4}
$$
Then with $G(1)=0$ and for $\tau>1$
$$
 G(\tau)=\min\left\{\tau-1,\ 1+\log_2\tau
                          -(\tau-1)\log_2(1-1/\tau)\right\},
$$
we have, respectively,
$$
 \boxed{\quad H(p)\le B V([n])+2G(\tau) I([n]),
 \qquad H(p)\le B\sqrt{E_c([n])R_c([n])}+2G(\tau) I([n]).\quad}    \tag{5}
$$
For (3) use additivity and weighted Cauchy–Schwarz. For the other bound take independent draws from the exact cover distribution until every site has appeared. This finishes almost surely since the probability a given site remains uncovered after $j$ draws is $(1-1/\tau)^j$. Assign each site to its first draw. Each resulting nonempty block is an allowed subset. Site $i$ has assignment index $J_i$ with probability $\alpha_j=(1-1/\tau)^{j-1}/\tau$ for $j\ge1$. For each realized finite partition use (2) with depths at most $\lceil\log_2(1/\alpha_j)\rceil$ on its occupied indices. The first sum is bounded by (4), with Cauchy–Schwarz in the energy case. The expectation of the depth term divided by two is at most $I([n])(1+H_2(\alpha))$, where $H_2(\alpha)$ is the geometric entropy in bits, given by the last two terms in the second alternative of $G$. Dependence among the $J_i$ does not affect this step. This proves (5). In particular $G(\tau)\le\log_2\tau+1+1/\ln2$.

## 3. Applications and remaining gap

* In the weighted problem suppose each allowed set of directions has a splitting tree of [CHAIN §2](CHAIN.md) after **every** fixing of the outside bits. Trees may depend on these outside assignments. Then (4) holds in the energy version with $B=L$, by (2) of CHAIN and Cauchy–Schwarz within each restriction followed by Cauchy–Schwarz over restrictions. Explicitly $\Phi(q_u)\le L\sqrt{q_u}$ and constant $c_u$ give $L\sum\pi_u\sqrt{q_u}\le L\sqrt{E_{\rm sec} R_{\rm sec}}$. Thus $D(c)\le (L+2G(\tau))^2 R(c)/4$. The tree property is hereditary by following the designated branches at fixed sites and erasing those splits. A simpler sufficient condition is a coloring of directions by $m$ colors with no direction's weight depending on other bits of its own color. Use (2) with $m$ blocks for $G=\lceil\log_2 m\rceil$. Dependence between colors can be arbitrary in both directions, including a complete bipartite pattern.
* For a Boolean sign use the first version with $B=4\ln2$ if every indicated restriction is symmetric within its free set, allowing input bit complements that may depend on the restriction. This follows from the [multiple-transition inequality](../shattering/SURVIVAL.md) for the actual section, since fixed input bit complements preserve squared Fourier amplitudes. For example if the inputs are in $m$ blocks and the sign depends arbitrarily on the $m$ Hamming weights, then
$$
                 H(f)\le (4\ln2+2\lceil\log_2 m\rceil) I(f).
$$
The formula includes a single symmetric block. One may keep the sharper dimension-specific section constants and influence-dependent depths in (2). This argument uses no additivity conjecture for the actual entropies of individual thresholds.
* For general weights, even the best cover by single-site splitting trees can require $\tau=n$. Assign a light weight to the edges at one vertex and a different heavy weight everywhere else. For any two or more directions, the section containing that vertex has no possible first split of constant weight. Only singletons and the empty set qualify. The same example was used to test (1) of CHAIN after Jensen. A uniformly bounded cover has **not** been proved in general.

No implication from the failure of this cover condition to the size of the actual entropy is intended.
