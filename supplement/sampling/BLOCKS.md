# Independent pairs and activation of blocks

Continue with [the product-space definitions](HALVES.md), including $V=\sum v_j$. For a sign on a uniform bit cube partitioned into $r$ nonempty blocks, use each block as one product coordinate. In the ordinary Walsh law $p_S=\widehat f(S)^2$, $A$ is precisely the set of occupied blocks of $S$. Indeed $f_A$ sums the Walsh terms whose block support is exactly $A$. We first prove an identity that also applies to arbitrary finite product spaces.

## 1. Sampling with replacement

Independently for each coordinate $j$ draw two independent symbols $X_j^0,X_j^1$ with its specified law. Form a sign on $r$ fair bits
$$
 g_X(z)=f(X_1^{z_1},\ldots,X_r^{z_r}).
$$
Then
$$
 \mathbb E_X \widehat g_X(T)^2=\nu_T=\sum_{A\supseteq T}2^{-|A|}p_A,
 \qquad \mathbb E_X I(g_X)=V/2 .                                  \tag{1}
$$
In an orthonormal product basis starting with constants, each nonconstant factor $b$ becomes $(b(X^0)+b(X^1))/2$ in a missing bit and $(b(X^0)-b(X^1))/2$ in an occupied one. Each has mean zero and second moment $1/2$. Corresponding factors from distinct orthogonal functions have zero cross moment, by independence and centering. A constant factor contributes only to the missing bit. Hence every cross term between distinct basis tensors vanishes after averaging. This proves (1), including repeated samples. It extends the [binary calculation](../composition/FACES.md). It also applies to any sum of orthogonal components with the same squared masses, without a unit norm requirement.

The law $\nu$ is the result of retaining each member of $A$ independently with probability $1/2$. In nats this implies
$$
                     H(A)+(\ln2)V\le2H(\nu).
$$
Use the chain rule for the retained bits, conditioning also on the previous original bits. At conditional probability $u$ for the next original bit, $h(u/2)\ge h(u)/2+u(\ln2)/2$ by concavity of $-(1-u)\ln(1-u)$. Sum as in [the thinning estimate](../smoothing/CONTAINMENT.md).

## 2. Two bounds for a bit cube

For arbitrary signs on fair bits, let $I=\sum_S|S|p_S$, so $V\le I$. We get
$$
 \boxed{\ H(A)\le(C_r-\ln2)V+4I,\qquad
         H(A)\le(C_r+6.4)V+P\le(C_r+6.4)V+2I.\ }                  \tag{2}
$$
The entropy of the averaged law in (1) exceeds $\mathbb E H(g_X)$ by the sum over $T$ of
$\operatorname{Ent}_X(\widehat g_X(T)^2)$ where $\operatorname{Ent}(u)=\mathbb E u\ln(u/\mathbb E u)$ for $u\ge0$, set to zero at mean zero. On fair bits the [two-point entropy estimate](../smoothing/THINNING.md) bounds $\operatorname{Ent}(b^2)$ by twice the sum of squared half-differences averaged over edges. Sum these energies over $T$ and apply Parseval in $z$. For each fixed $z$, exactly one of the two words in each block is used, so the energy summed over both copies of all the bits is exactly $I$. Apply $C_r$ to each $g_X$, then use the thinning estimate. This gives the first bound. The second follows from [HALVES](HALVES.md) and the same two-point inequality on each $f_A$, whose energies sum to $I$ by disjoint Walsh supports.

With $M_j=\mathbb E[m_j h(|S\cap B_j|/m_j)]$ and block size $m_j$, an immediate application of the [conditional position identity](../radial/BLOCKS.md) is
$$
 H(f)\le (C_r-\ln2)V+(4+\ln3/3)I+\sum_j M_j .                      \tag{3}
$$
In particular at an exact maximizer on $n$ bits,
$$
         C_n(I-V)\le (4+\ln3/3)I+\sum_j M_j
$$
for every partition, since $C_r\le C_n$. Neither $I-V$ nor the position prices are controlled in the required direction for every sign. For the [two-word address example](../radial/BLOCKS.md), putting all data in one block and the address bits in singleton blocks gives exact joint entropy $2s\ln2$ with address length $s$ per word, because the data block is always occupied and the address labels are uniform. The remaining conditional entropy is another $2s\ln2$. Grouping the data by row also gives the same two entropies. For singleton data blocks the joint entropy becomes $4s\ln2$, still linear in $I=2s$. A replacement by the sum of the marginal entropies plus position prices fails for every partition of that family.

## 3. A mixing estimate for the higher levels

Suppose there are $M\ge2$ equally likely symbols per coordinate. Write
$$
 D=V-\operatorname{Var}f=\sum_{|A|\ge2}(|A|-1)p_A,\quad
 u=\sum_{|A|\ge2}f_A.
$$
In this subsection use $D(g_X)=I(g_X)-\operatorname{Var}(g_X)$. Then
$$
 \begin{split}
 \mathbb E D(g_X)&=\sum_{|A|\ge2}(|A|/2-1+2^{-|A|})p_A\le D/2,\\
 \sum_{|T|\ge2}\operatorname{Ent}_X(\widehat g_X(T)^2)
                              &\le 2(3+\ln M)D.                    \tag{4}
 \end{split}
$$
The first identity is (1). For the second, the indicated coefficients are identical for $f$ and $u$ for every pair sample since the omitted components depend on at most one bit. For a scalar $b$ on one uniform $M$-symbol space,
$$
                   \operatorname{Ent}(b^2)\le (3+\ln M)\operatorname{Var} b.
$$
Normalize to $\mathbb E b^2=1$ unless zero. Use the quadratic estimate of [HALVES §2](HALVES.md) on $[-\sqrt M,\sqrt M]$ with base $\mathbb E b$, averaging the linear term to zero and using $\phi(\mathbb E b)\ge0$. Tensorize by the chain rule for relative entropy of the probability density $b^2/\mathbb E b^2$ relative to the product law, conditioning each coordinate additionally on all the others. The resulting bound uses the sum of the coordinate variances. Sum over **all** $T$ for the sampled $u$, use Parseval in $z$ and the one-used-copy observation of §2. This leaves
$(3+\ln M)\sum_{|A|\ge2}|A|p_A\le2(3+\ln M)D$.
Omitting the unused nonnegative terms gives (4).
