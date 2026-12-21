# Fractional charges on projections

Continue with [RESTRICTIONS](RESTRICTIONS.md). For a family $B$ and $R\subseteq[n]$ write $B_R=\{s\cap R:s\in B\}$. Give each member $U$ of $B_R$ of size at least two a nonnegative price $P_R(U)$ such that for every subfamily $A$ of those members,
$$
                      \sum_{U\in A}P_R(U)\ge2|E(A)|.               \tag{1}
$$
Edges join labels differing in one coordinate. Set all prices at smaller sizes to zero. They can differ on every projection. Define
$$
 \begin{split}
      G(s)&=\int_0^1\mathbb E_{R_t}P_{R_t}(s\cap R_t)\,\frac{dt}{t^2}\\
          &=n\sum_{k=2}^n
           \frac{\mathbb E_{|R|=k}P_R(s\cap R)}{k(k-1)},
 \end{split}
$$
where $R_t$ retains each site with probability $t$ and fixed sizes are uniform. The equality follows by integrating each $t^{k-2}(1-t)^{n-k}$ term, or by integration by parts. These are finite sums even when some dimensions have no eligible edges.

**Theorem.** For every sign, every such family and every such choice of prices,
$$
              \sum_{s\in B}p_s[\ln(1/p_s)-G(s)]_+\le21 I.         \tag{2}
$$
Terms of zero mass are omitted. The labels outside $B$ are included in the influence on the right.

To prove this, apply the layer integration for (3) of RESTRICTIONS with (1) at the current projection. This replaces $2v_B(s)$ on the right of (5) there by $P_{[n]}(s)$, retaining $(12+2\sqrt5)P_2$. If coordinate $i$ is deleted, pass the same whole system of prices on all subsets of the remaining coordinates to the child. For a fixed original label, the coefficient of $r_s$ in the operator $\mathcal L$ applied to $\sum r_sG(s)$ is
$$
        (n-1)G(s)-\sum_i G_{[n]\setminus\{i\}}(s-i)=P_{[n]}(s).
$$
Indeed the average of a uniform $k$-subset after removing a uniform site is a uniform $k$-subset for $k<n$. In the finite series above, all those terms cancel. At $n\le1$ both sides are zero. Now use exactly the induction and final selection of RESTRICTIONS §3.

## 1. A choice using centers and a distance penalty

For each $R$ take any distribution $\nu_R$ on centers in $R$ and any $a_R>0$. One valid price at $|U|\ge2$ is
$$
   \frac{-1}{c(a_R)}\ln\sum_c \nu_R(c)e^{-a_R|U\triangle c|}.
$$
Indeed, apply the first comparison of [PREDICTION (3)](PREDICTION.md) to the uniform distribution on $A$. Its $e(p)$ is $|E(A)|/|A|$. Equation (2) there bounds $L_{a_R}$ above by the specified cost average. This proves (1). The confidence parameter can vary with the whole projection but the proof does not choose it separately at each vertex of one projection.

## 2. Online prediction and a conditional form of the price

One can also predict the successive membership bits of $U$ in any order, with each prediction a probability based on earlier true bits. The next site can be chosen from the remaining sites on the basis of these bits. Let $M_R(U)$ be the sum of mistake probabilities against the actual label, charging $1-p$ for an occupied site predicted with probability $p$ and $p$ for an empty site. Then $P_R(U)=2M_R(U)$ at sizes at least two satisfies (1). For neighboring labels their histories agree up to the unique site of disagreement, where the two costs sum to one. On a given label each incident edge uses a different site, so no charge is used twice. This argument requires no independence of the sites. A randomized order or rule independent of the unseen label can also be used by averaging.

For the cost of a single $s$ with $d=|s|\ge2$ the integral in (2) can be written
$$
      G(s)=d\sum_{k=2}^d \frac{\mathbb E_k P_R(s\cap R)}{k(k-1)} .   \tag{3}
$$
Here first take a uniform $k$-subset of $s$, then independently sample $t$ with density proportional to $t^{k-2}(1-t)^{d-k}$ on $[0,1]$, and retain each site outside $s$ independently with that probability. Take $R$ to be the union. This is precisely the conditional integral since the original density factor was $dt/t^2$. In particular each position of $s$ survives with probability $k/d$ and each position outside with probability $(k-1)/d$ by the two beta integrals. The orders the predictor uses may depend on $R$ but cannot use the hidden $s$ except through revealed bits.

The [simultaneous center estimate](EXPERTS.md) uses this representation to obtain a leading coefficient of two on the logarithmic cost even when each label uses a different center.

## 3. Limitation of unsigned prices

The best value of $\sum_s p_s G(s)$ using only the full projected laws and (1) can be much too large. Use the full support of a product of $m$ two-bit signs each exceptional at one input. The law is uniform on $n=2m$ bits with $I=n/2$. At a projection of size $l\ge1$ all labels are uniform and the induced graph of labels of size at least two has $l(2^{l-1}-l)$ edges. Indeed subtract the $l$ empty-to-singleton edges and $l(l-1)$ singleton-to-pair edges from $l2^{l-1}$. Hence the mean price is at least $l(1-l/2^{l-1})\ge l/2$ for $l\ge4$. The finite series for $G$ gives
$$
                 \mathbb E G(S)\ge (n/2)\sum_{l=4}^n1/(l-1)
$$
even though $H/I=2\ln2$. This excludes bounding that mean price by a universal multiple of $I$ for all signs using (1) on the entire support. The [counting theorem](CAPACITY.md) addresses selected families separately. The actual signed restriction formula retains a subtracted dependence term.
