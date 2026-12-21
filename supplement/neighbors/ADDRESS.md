# A family excluding every uniform improvement of the logarithmic moment

The lookup family already appeared in [the earlier research log](../upper/APPROACHES.md) as a power obstruction, and [the cyclic construction](../vector/OVERLAP.md) handles simultaneous coordinate tests. Here we compute the complete distribution on the simple lookup family. The proposed universal weak tail in the earlier version is false. This note uses the [pair sampling convention](TAIL.md). For any nonnegative nondecreasing function $G$ with $\limsup_{u\to\infty} G(u)/u=\infty$ we exhibit signs with
$$
     \sup_f \mathbb E G(\log_{2,+}Z)=\infty
$$
even within a single family of **bounded entropy-to-influence ratios**. In particular no uniform positive power moment of $Z$ and no uniform tail $K/t^\beta$ with $\beta>0$ can hold. The proof includes averaging over directions. The example also forbids uniform integrability of $\log_{2,+}Z$ over signs. It cannot rule out a uniform *mean*.

## 1. Construction and exact count

Take even $k\ge2$, $M=2^k$, an address $y$ of $k$ fair zero-one bits, $M$ fair signs $x_j$ and an independent fair selector sign $s$. Let
$$
    q(y)=(-1)^{\sum_{\ell=1}^{k/2} y_{2\ell-1}y_{2\ell}},\qquad
    f=\tfrac12(1+s)q(y)+\tfrac12(1-s)x_y .
$$
Every Walsh coefficient of $q$ has magnitude $1/\sqrt M$ by the product of the $k/2$ two-bit transforms. Each address bit has influence $1/2$ on both branches (on the address branch two distinct independent signs are compared), the selector has influence $1/2$, and every data bit has influence $1/(2M)$. Thus $I=k/2+1$.

There are two types of labels, in both cases using an arbitrary address subset and either state of the selector.
* The $2M$ labels without data have coefficient magnitude $1/(2\sqrt M)$.
* The $2M^2$ labels with one data bit have coefficient magnitude $1/(2M)$ by the expansion of $\mathbf1_{\{y=j\}}$.

They exhaust the spectrum and each class has probability $1/2$. Directly $H=2+3k/2<3I$. The sum of the expected address degree $k/2$, selector degree $1/2$ and data degree $1/2$ recovers $I$. Any active address or selector direction has $Z=1$. Any data direction in its occupied label has $Z=\sqrt M$. Consequently
$$
 \boxed{\Pr(Z=\sqrt M)=1/(k+2),\qquad
       \Pr(Z=1)=1-1/(k+2).}                                       \tag{1}
$$
The random variable $\log_{2,+} Z$ takes value $k/2$ with probability $1/(k+2)$ and zero otherwise. The claims follow, since a sequence of real heights realizing the limsup can be rounded up to integers. Its mean tends to $1/2$ and the mass of its mean above any fixed cutoff has supremum at least $1/2$. Moreover one can pad by a disjoint parity of any fixed degree to obtain exact balance or oddness under a chosen extra input flip, losing only an additive constant in influence. No invariance under simultaneous global negation of all inputs is asserted for that padding.

## 2. How the cost is distributed

The high value in (1) occurs in just **one** direction of a label. The other directions that make the addresses distinguishable account for most of the influence. This motivates grouping the logarithmic costs within each label, as in [the largest-ratio estimate](LARGEST.md). Merely proving a tail estimate for the ratio on one random edge that is integrable after multiplying by $dt/t$ would already be too strong by (1). The disproof concerns a proposed universal bound, not the [tail theorem on paths](PATH.md).
