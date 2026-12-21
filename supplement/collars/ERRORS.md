# Allowing wrong values even at amplitude one

Use the tapered class and notation in [ROUNDING](ROUNDING.md). Put
$$
 e_g(b)=\Pr(|g|=1,\ b\ne g), \qquad
 R_d(\eta)=\max_{A,g}\ \min_{b:\ e_g(b)\le\eta}s_{\max}(b).
$$
Here $b$ always takes values in $\{-1,1\}$. There is no restriction at amplitude below one. Two rates follow.

1. If $\ln(1/\eta_d)/\sqrt d\to\infty$, then $R_d(\eta_d)/(d\ln d)\to20$.
2. If $\ln(1/\eta_d)\ln d/\sqrt d\to\infty$, then $R_d(\eta_d)/d\to\infty$.

The convention for $\eta_d=0$ is $+\infty$ for the logarithm. These are sufficient conditions for a loss in maximum sensitivity, with no necessity claim. Both allow many errors compared with a single point. Neither covers tolerances as large as $d^{-10}$ or even $\epsilon_d$. Both conclusions hold in constructions retaining the entropy ratio of **each fixed seed** as in ROUNDING (2). Thus these failures concern a proposed strengthening of the reduction. They do not contradict its actual upper comparison.

## 1. A layer estimate without symmetry of the output

Use $r$ heavy bits, an integer $q\ge0$ and $L=2M$ with $q+L\le r$. On these bits set
$$
 v(z)=\max(-1,\min(1,-1+(\operatorname{dist}(z,\mathcal C)-q)/M))
$$
for a nonempty list of centers $\mathcal C$, using the minimum Hamming distance. Distance changes by at most one on edges. Thus this works as a replacement for $a$ in ROUNDING, provided the fraction of the union of balls of radius $q+L-1$ is at most $\epsilon_d/2$. Take $r=\lfloor20Mw\rfloor$ for the parity construction or $r=\lfloor20M(w-w_0)\rfloor$ for the fixed-seed construction. In the latter, fix any saturated input of the earlier $u$, so the required values on this slice differ from those of $v$ by a common factor $\pm1$. Remove this factor from $b$ on the slice. At least half of the slices are of this kind eventually. For the parity construction all slices qualify.

Suppose $s_{\max}(b)\le D<r-q-L+1$. For a given center let $p_j$ denote the proportion of negative signs in its layer of radius $j$. From each negative word at least $r-j-D$ outward edges end at another negative word. Each endpoint at radius $j+1$ has exactly $j+1$ inward neighbors. Counting and dividing by the next layer size yields
$$
 p_{q+L}\ge\gamma p_q,\qquad
 \gamma=\prod_{j=q}^{q+L-1}\left(1-\frac{D}{r-j}\right)>0.           \tag{1}
$$
This is the estimate on **fractions**, including the inward multiplicity. The output may depend arbitrarily on all bits. Write $B_j=\binom rj$, $V_j=\sum_{i=0}^j B_i$.

## 2. Many centers for the full leading constant

Fix any $0<\delta<1$. Use $q=\lfloor\delta r/4\rfloor$, $D=\lfloor(1-\delta)r\rfloor$. Eventually $q+L\le\delta r/2$ and $q+L\le r/3$. Thus $\gamma\ge\gamma_0=(\delta/2)^L$. Choose
$$
 \alpha=\epsilon_d\gamma_0/16,\qquad
 m_*=\left\lfloor\alpha\,2^r/V_{q+L}\right\rfloor .
$$
Since $V_{\lfloor r/3\rfloor}/2^r\le e^{-r/18}$ by the fair-bit tail bound, the quantity rounded down tends to infinity. The union of the larger balls occupies at most $\alpha$ of all words for every such list.

Sample $m_*$ centers independently and uniformly, allowing repetitions. For $j=q,q+L$ let $o_j$ be the average over the centers of the proportion of layer $j$ within distance $q+L$ of some **other list entry**. Conditioning on one center and one point on its layer, this proportion in expectation is at most $(m_*-1)V_{q+L}/2^r\le\alpha$, by a union bound. Fix a list with $o_q+o_{q+L}\le2\alpha$. This one list works for every slice and every output.

Write $\bar p_j$ for the layer proportion averaged over this list on the given slice. Outside the counted overlaps all initial words require a negative sign and all final words a positive one, and these occurrences are distinct. The error fraction on this slice is therefore at least
$$
 \begin{split}
 &\frac{m_* B_q}{2^r}
 \left(1-\bar p_q-o_q+\bar p_{q+L}-o_{q+L}\right)\\
 &\hspace{12mm}\ge
 \frac{\alpha B_q}{2 V_{q+L}}(\gamma_0-2\alpha).
 \end{split}                                                       \tag{2}
$$
Indeed one can count each nonoverlapped final-layer error with weight $B_q/B_{q+L}\le1$ before subtracting overlaps. The second inequality uses (1) and the factor two for rounding down.

Since $V_{q+L}\le(r+1)B_{q+L}$ and $B_q/B_{q+L}\ge(\delta/4)^L$ by consecutive binomial ratios, (2), averaged over at least half of the slices, implies
$$
                 e_g(b)\ \ge\
       \frac{\epsilon_d}{128(r+1)}
                  (\delta/2)^{2L}(\delta/4)^L
                 \ \ge\ \exp(-O_\delta(\sqrt d)).                  \tag{3}
$$
The displayed big-O means there is a constant depending only on $\delta$ in the exponent for all sufficiently large $d$ after fixing the seed. Therefore under the first assumption $R_d(\eta_d)>D$ eventually. Take the lower limit in $d$ before sending $\delta$ to zero. The common threshold upper bound in ROUNDING still applies. The list may depend on $\delta$.

## 3. A single larger ball for a linear cap

Fix $K>0$, set $D=\lfloor Kd\rfloor$, and use a single center. Put
$$
        J=\left\lfloor r/2-\sqrt r(\ln d)^{3/4}\right\rfloor,\qquad
        q=J-L .
$$
Eventually $r/3\le q<J<r/2$. By the fair-bit tail bound $V_J/2^r\le\epsilon_d^2$. In (1), $D/(r-j)\le 2D/r\le1/2$ eventually. Hence $\gamma\ge\exp(-4LD/r)$. There are no overlaps. The slice error is at least $B_q\gamma/2^r$.

For detail, the central binomial coefficient is at least $2^r/(r+1)$. To descend from it to $q$ takes $h=\lfloor r/2\rfloor-q$ steps, each of ratio at least $1-(4h+4)/r$. As $h=O(\sqrt r(\ln d)^{3/4})$, the product is at least $\exp(-8h(h+1)/r)$ eventually, using $\ln(1-x)\ge-2x$ for $0\le x\le1/2$. Consequently
$$
 e_g(b)\ge\frac{\exp(-8h(h+1)/r-4LD/r)}{2(r+1)}
              \ge\exp(-O_K(\sqrt d/\ln d)).
$$
Under the second assumption this exceeds $\eta_d$ eventually for each fixed $K$. This gives the second assertion. The calculation is valid even though the construction itself is independent of $K$.

In both constructions the modified input differs from the original fixed-seed product sign only on a set of mass at most $\epsilon_d$ eventually. Every output with the permitted errors differs on a set of mass at most $\epsilon_d+\eta_d$. Both terms decay faster than every inverse power of $d$ under either assumption. Thus [the averaged estimates](../leveled/LIMITS.md) still give $|H(b)-T(g)|=o(1)$ and $I(b)/d\to1$ uniformly over those outputs. No lower estimate for the universal entropy constant is inferred from the large maximum sensitivity.
