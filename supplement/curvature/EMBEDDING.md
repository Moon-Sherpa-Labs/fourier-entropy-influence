# Isolating any table in a Boolean sign

Fix $k\ge2$ designated coordinates. All arrays are real in the frequency basis of [CURVATURE](CURVATURE.md). A product array is of the form $v_1\otimes\cdots\otimes v_k$, including zero. Let $B$ be any continuous real functional on $k$-arrays satisfying
$$
         B(\lambda C)=\lambda^2 B(C),\qquad
         B(C)=0 \text{ if any one coordinate factors off.}        \tag{1}
$$
Factoring off coordinate $i$ means $C=v_i\otimes D$ up to the ordering of coordinates. For $k=2$ this just says $B$ vanishes on rank at most one. Symmetrize $B$ in its coordinates if the application sums over all orders.

For any finite sign $f$ and subset $A$ of $k$ coordinates, measure the other coordinates in $Z$ with probability $t$ independently, and otherwise in $X$. Denote the sum of $B$ over the resulting unnormalized arrays, averaged over the basis choices, by $\mathcal A^A_t B$. The $k$ coordinates in $A$ are left in the frequency basis. Their order is the increasing order of indices.

**Theorem.** For every **fixed** $0<t\le1$, the following are equivalent.

1. $B(C)\le0$ on every real $k$-array.
2. For every sign and every designated $k$-set, $\mathcal A^A_t B\le0$.
3. For every sign, $\sum_{|A|=k}\mathcal A^A_t B\le0$.

In (2) one may even average over any one fixed probability law of $t$ with no atom at zero. In (3) the same holds for any fixed probability law supported in $[\tau,1]$ with $\tau>0$. For (3) the proof does **not** give the corresponding conclusion for the full integral starting at zero.

## 1. A single interesting outcome

Take any array $C$ for which $W^{\otimes k} C$ is proportional to a rational array, where $W$ is the orthogonal two-point transform. These include every rational $C$ since the entries of the transform have a common scale. Choose $\lambda>0$ making
$$
                  a_x=2^{k/2}\lambda(W^{\otimes k}C)_x
$$
dyadic rational and in $[-1,1]$ for every $k$-bit word $x$. Choose $m\ge1$ so each $a_x$ is the mean of a sign $g_x$ on $m$ fair bits. A table with $2^{m-1}(1+a_x)$ entries equal to one suffices. Take disjoint auxiliary blocks $y_x$ and set
$$
                    f(x,y)=g_x(y_x).
$$
For the empty auxiliary frequency the remaining spatial amplitude at $x$ is $2^{-k/2}a_x$. Thus the remaining frequency array is $\lambda C$. Every nonempty auxiliary frequency gives a zero slice unless contained in a single block $y_x$. In that case the remaining array in spatial coordinates is supported at that one word. It is a product array even after transforming to frequency coordinates. Consequently
$$
                      \mathcal A^{[k]}_1 B=\lambda^2B(C).           \tag{2}
$$
Signs of either orientation are allowed on each block. There is no favorable conditioning on a rare auxiliary outcome in (2). All outcomes have already been summed. For general continuous $B$, if there were a strict positive value, a rational array would also have a strict positive value. Thus it is enough to realize the indicated dense family. At $t=1$ the designated-set argument only needs (1) on product arrays.

## 2. Repeating only the auxiliary bits

Let $d=m2^k$ be the number of auxiliary bits. Replace each of them by the parity of a fresh block of $L$ bits, leaving the $k$ designated inputs unchanged. Write $f_L$ for the resulting sign. In the frequency basis, the replacement sends the empty coordinate state to $0^L$ and the occupied state to $1^L$, with the same amplitudes. This follows by pulling back the two characters.

First leave the original data set $A=[k]$ unmeasured. Whenever every parity block receives at least one $Z$ measurement, the corresponding logical frequency bit is determined. In one block with $h$ measurements in $X$ the only nonzero outcomes have agreeing $Z$ values. For each fixed value there are $2^h$ possible $X$ outcomes with scalar factors $\pm2^{-h/2}$. Squared factors sum to one. Thus by homogeneity the **sum** over outcomes is exactly (2). The probability that some block is missed is at most $d(1-t)^L$. Since $|B(C)|\le K\|C\|_2^2$ by continuity on the unit sphere, the absolute total for any basis choice is at most $K$. It follows that
$$
        |\mathcal A_t^{[k]}B(f_L)-\lambda^2 B(C)|
                                    \le2K d(1-t)^L.               \tag{3}
$$
For any other set $A$, choose one of its auxiliary bits. At least $L-k$ other bits of the same block are measured. If any of these receives a $Z$ measurement, the chosen bit has a fixed frequency value in every positive-mass outcome. This factors off a coordinate, and (1) gives zero. For $L>k$ it follows that
$$
 \left|\sum_{|A|=k}\mathcal A_t^A B(f_L)-\lambda^2 B(C)\right|
 \le 2Kd(1-t)^L+K\binom{k+dL}{k}(1-t)^{L-k}.                      \tag{4}
$$
For each fixed $k,d$ this tends to zero uniformly for $t\ge\tau>0$. This proves the theorem, using (3) and bounded convergence for the additional designated-set assertion. The forward implications are immediate.

For oriented nonsymmetric tests the all-set assertion is stated for increasing order. If one sums over ordered tuples instead, the exact test is on the symmetrization, since all orders of each set occur. The designated-set statement also holds with a fixed specified order.

## 3. Where the integrated argument differs

Every replacement costs influence $L$ times the original influence of that auxiliary variable, by independence of the block parities. Moreover at $t$ on the scale $1/L$ the number of unobserved blocks need not be small. A claim uniform down to $t=0$ based on dropping the two errors of (4) would be invalid. [The exact calculation](REPETITIONS.md) locates the missing entropy. In particular these embeddings rule out a pointwise method, including some averages over all coordinate sets. They give no disproof of the universal entropy inequality.
