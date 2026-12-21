# Failure of entropy monotonicity with nonnegative inner products

In [the common-angle proof](ANGLES.md) with nonnegative inner products, $H(q_l)\ge H(q_1)$ for all positive integers $l$. A proposed extension would require only that every inner product between output vectors be nonnegative. The following explicit four-bit counterexample has $H(q_3)<H(q_1)$.

Number the sixteen inputs by binary masks starting at zero. Give $\{0,1\}$ one vector, $\{4,6\}$ a second vector and each remaining vertex its own vector. Make all fourteen vectors orthogonal except for those of vertices $8$ and $11$, with inner product $r=1/8$. The exceptional Gram block has eigenvalues $1\pm r>0$, so such unit vectors exist. Repeated labels have inner product one. The output Gram matrix is entrywise nonnegative.

By the ordered-pair formula in [ROUNDING](../vector/ROUNDING.md),
$$
 q_l(S)=\frac1{16}\left(1+\frac{X+Y}{8}+\frac{r^l}{8}XY\right),
 \qquad X=\chi_S(1),\quad Y=\chi_S(2).
$$
Indeed the sixteen diagonal pairs contribute $16/256$, and each special unordered pair contributes two orientations. The differences are $1,2,8\oplus11=3$. In this calculation all pairs of inputs are included, irrespective of adjacency. The **edge** cost $J$ is unchanged by $r$ since $8$ and $11$ differ in two bits. Of the 32 undirected cube edges, two are internal and the other 30 join orthogonal vectors. Thus $J=2\cdot30\cdot(1/2)/16=15/8$. The same value is the mean degree of every $q_l$.

With $c=r^l/8$, the four values of $16q_l$ are $5/4+c,1-c,1-c,3/4+c$, each occurring four times counting multiplicity. Differentiating the entropy in bits gives
$$
 \frac{dH}{dc}=-\frac14\log_2
     \frac{(5/4+c)(3/4+c)}{(1-c)^2}.
$$
The numerator minus denominator is $4c-1/16$. Hence entropy increases strictly up to $c=1/64$. At $l=1$ this is exactly $c$, whereas at $l=3$ it is $1/4096$. In fact **every** $l>1$ gives a strict decrease relative to $l=1$, so the positive weighted odd-power average is also strictly smaller than $H(q_1)$. The same strict comparison holds for any $0<r\le1/8$. By continuity it persists for $l=3$ if all zero inner products become small positive ones, for example by mixing the Gram matrix with the all-ones matrix.

The failure can be amplified in absolute bits by taking independent tensor copies of the vector field. For each $l$ the laws become products and both the entropy difference and $J$ scale by the number of copies. This precludes paying for the discrepancy by a dimension-independent additive constant. It leaves open an estimate relative to the cost. No Boolean upper bound or violation follows. The test is retained in [angle_checks.py](angle_checks.py).
