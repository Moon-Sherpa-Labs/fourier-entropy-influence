# Applying the noise estimate to arbitrary affine frequency cells

Let $p_s=\widehat f(s)^2$ for a sign $f$ on a fair cube. Choose an affine subspace $U$ of frequency labels, of rank (codimension) $r\ge1$ and mass $m>0$. Write $t=\ln(1/m)$, $l=(r-1)\ln2$. Set $a_s=|s|$ or, when $U$ specifies the bits on $r$ sites, take just the number of occupied **other** sites. For $0<\rho_0\le\rho\le1$ put $\delta=(1-\rho)/(1+\rho)$ and $\gamma=\rho/(1+\rho)$. Then
$$
 \mathbb E[\rho^{a_S}\mid S\in U]
 \le \min\left(1,\frac{C_{\rho_0}r\, e^{-\delta(t-2l)}}
             {(1+(1-\rho)(t-2l)_+)^\gamma}\right).                \tag{1}
$$
Another consequence for each fixed $B\ge0$ is
$$
 \boxed{\quad \sum_{s\in U}p_s
       [t-2l-Q_B(a_s)]_+\le C_B r\,m,\qquad
            Q_B(a)=(2a-Ba^{1/3})_+ .\quad}                         \tag{2}
$$
This allows arbitrary further selections inside the cell. In [the earlier coordinate estimate](../channels/GRAPH.md) the mean degree was taken before comparison. A large degree on a discarded part of the cell cannot pay for the left side of (2).

## 1. Proof

Write the affine cell as $s_0+V^\perp$ with $\dim V=r$. The projection
$$
         g(x)=\mathbb E_{y\in V} f(x+y)(-1)^{s_0\cdot y}
$$
is supported spectrally exactly on the original positive labels in $U$, with their original coefficients. It satisfies $|g|\le1$, $\mathbb E g^2=m$, and takes values in $2^{1-r}\mathbb Z$. For coordinate constraints factor off the prescribed character, which gives the same values up to signs on the other cube and counts only its degree. Partition the nonzero inputs into $r$ ranges with upper amplitudes $b_j=2^{-j}$ for $0\le j\le r-1$ and lower bounds $|g|>b_j/2$. Let $g_j$ be the table restricted to such a range and zero outside it, $m_j=\mathbb E g_j^2$, $c_j=\Pr(g_j\ne0)$. Then $m_j\le b_j^2 c_j\le4m_j$ and $c_j\le e^{2l}m$ by the grid.

Use [POWER (1)](POWER.md) on the support of $g_j$ at both endpoints of a correlated pair. It bounds the squared seminorm $\sum_s\rho^{a_s}\widehat g_j(s)^2$ in the cube being transformed by
$$
 \frac{4C_{\rho_0}m_j e^{-\delta(t-2l)}}
                    {(1+(1-\rho)(t-2l)_+)^\gamma}.
$$
Take $\rho_0<1$ if necessary. The sum of the $r$ amplitudes costs at most a factor $r$ on the sum of squares by Cauchy–Schwarz. This gives (1). For (2) the inequality $t-2l\le\ln(1/c_j)$ permits the signed indicator comparison [SHARP](SHARP.md) applied to $g_j/b_j$ with the common cutoff $t-2l$. Again combine with Cauchy–Schwarz. The constants are independent of $f$, dimension, cell and rank.

## 2. Consequences for low degrees

Put $b=t-2l\ge1$. With $R=b^{1/3}$ and $\rho=e^{-2/R}$, (1) gives
$$
 \Pr\{2a_S\le b+h\mid S\in U\}
       \le \min\{1,C r b^{-1/3}\exp(h/b^{1/3})\}                 \tag{3}
$$
for any real $h$. Indeed $(1/R-\tanh(1/R))b\le1/3$, and the denominator has order $b^{1/3}$ since $\gamma=1/2-O(1/R)$ and $1-\rho\asymp1/R$. In particular at fixed rank, $o(1)$ of a very rare cell can lie at or below the critical degree plus any fixed multiple of $b^{1/3}$. The order $b^{-1/3}$ is necessary at rank one by the indicator in [SHARP §1](SHARP.md). Take the sign equal to one except that on the event it outputs a single independent data bit. The cell requiring that bit has exactly the normalized indicator spectrum on the other coordinates. The interval in (4) there lies below $b/2$ eventually.

For nonnegative weights $w_U$ on any collection of cells, (2) may be summed with cost at most $C_B\sum_U w_U r_U m_U$. No disjointness or common coordinate system is required. For example the sum over all single-site occupancy events costs at most $C_B I$ for an arbitrary sign, even with a different selection in every event. At these sites the number $a_s$ is $|s|-1$. The price left on each incidence still grows with the other degree.

## 3. Why this alone does not close FEI

An upper bound for $\ln(1/m)$ is useful only if the cell captures enough of $\ln(1/p_s)$. If the price $2l$ is subtracted, even the best adjusted log mass at each label is bounded above by the statistic of [FLAT](../channels/FLAT.md), which subtracts just $l$. Its product construction can make that statistic negligible per influence while preserving any fixed attained ratio in the limit. The sharp conditional low-degree obstruction and that contamination of cells are compatible. A proof for arbitrary labels would have to use other information in addition to individual cell mass.
