# Instability arbitrarily close to any fixed nonconstant sign

The [rigidity theorem](RIGIDITY.md) uses some signs of small entropy-influence ratio. One might hope to avoid the obstruction by testing the induction only near a large ratio. The following result works near **any given** nonconstant sign. It treats a nontrivial symmetric part of the pair potential, including erasure entropy. It does not cover a purely antisymmetric potential or a condition imposed only on exact extremizers.

## 1. Statement

Use the notation of the rigidity theorem, with $k_n=o(n)$. Let
$$
 F_0=aH+\sum_i P_i,\qquad F=F_0+R,\qquad
 \mathcal L F(g)=(n-1)F(g)-\sum_j\mathbb E F(g|j).
$$
Here $a$ is arbitrary, $P$ is continuous and homogeneous of degree two, and $R_n$ depends only on all the labeled spectral marginals of order at most $k_n$. Require $|R_n(g)|\le B(1+I(g))$ on all signs for one finite $B$. After subtracting the two axis terms from $P$, suppose its symmetric part is not identically zero. This subtraction leaves $\mathcal L F$ unchanged.

**Theorem.** For each fixed nonconstant sign $f$ on $b$ bits, there are two sequences of signs $g^+,g^-$ on increasing numbers of bits for which
$$
 \Pr(g^\pm\ne f)\to0,\quad
 H(g^\pm)\to H(f),\quad I(g^\pm)\to I(f),\quad
 \mathcal L F(g^+)\to+\infty,\quad
 \mathcal L F(g^-)\to-\infty.
$$
Here $f$ simply ignores the extra bits. The joint law of the original Fourier label coordinates is preserved exactly. The ratio therefore converges to that of $f$ on both sequences. There is no claim that the new functions are maximizers in their larger dimensions.

## 2. Choosing the auxiliary signs

Use a large integer $N$, choose $r=\lceil(3/2)\log_2 N\rceil$ and $p=2^{-r}$. Throughout this interval keep $r$ fixed. The number of data bits $d$ ranges through $N-1,\ldots,2N$, and the full dimension is $n=b+r+2+d$. For each $d$ take $q=\max(1,k_n,k_{n-1})$, which is $o(d)$ uniformly on this interval as $N\to\infty$.

The constructions of Sections 3 and 6 of the rigidity proof provide signs $B_d$ on the data bits whose spectral marginals and those of every data restriction are uniform through order $q$, with
$$
 \mathcal L F_0(B_d)\ge c d^2
$$
for a constant $c>0$ independent of the interval. Indeed the flat construction applies if the normalized $P(1,1)$ is nonzero. Otherwise use the unequal-pair construction and choose a translate attaining at least the average defect. The entropy term cannot cancel quadratic growth because $|\mathcal L H|\le 2d$ as shown in Section 9 of that proof. Applying the same reasoning to $-F_0$ gives a second choice with $\mathcal L F_0(B_d)\le-cd^2$, reducing $c$ if necessary. These two choices need only agree in their small marginal data.

## 3. Perturbation inside one input

Choose a bit $i$ of $f$ with $\tau=I_i(f)>0$. Write $J$ for the event that $r$ new controls are all one, $z,w$ for two fresh bits and $y$ for the $d$ data bits. Put
$$
 h=1-J+J(-1)^{z+w} B_d(y).
$$
Define $g$ by flipping input $i$ of $f$ just when $h=-1$. The probability of disagreement is $\tau p/2$.

In the Fourier expansion of $f$ the substitution multiplies a term by $h$ exactly when its label contains $i$. Thus to sample from the new law, first choose $S$ from the original law. If $i\in S$, independently append a label of $h$, and otherwise append zeros. In particular
$$
 H(g)=H(f)+\tau H(h),\qquad I(g)=I(f)+\tau I(h).
$$
In $h$ the branch $1-J$ has both guard labels zero and the active branch has both one. The active spectral mass is $p$, and conditional on that branch the data label has the law of $B_d$, independent of the control label. The empty coefficient of $h$ is $1-p$. Thus its nonempty mass is $2p-p^2$ and
$$
 H(h)\le h_2(2p-p^2)+(2p-p^2)(r+2+d),\qquad I(h)\le (2p-p^2)(r+2+d).
$$
Both tend to zero uniformly on the interval. This proves all assertions about closeness.

## 4. The averaged restriction defect

For each data bit $\ell$, both the unperturbed label and the branch $1-J$ have no data. Since $P$ vanishes on the axes, only the active branch contributes to $P_\ell(g)$. The separate guard labels and homogeneity give
$$
 P_\ell(g)=\tau p P_\ell(B_d).
$$
Every pair sum on a non-data bit is independent of the choice of $B_d$ and stays unchanged upon fixing a data bit. In detail, pair sums on original bits other than $i$ are preserved by the substitution, using the identical factor for both entries. For $i$ the only pairs with both amplitudes nonzero have the new label zero, where the factor is $1-p$. The guard pair sums vanish since the two guard labels always agree. For each control bit the two branches are separated by the guards, and the common squared amplitudes of $B_d$ sum to one in the active branch. The corresponding entropy decomposition has a term $\tau p H(B_d)$ and a remainder independent of $B_d$, again unchanged under data restrictions. Consequently
$$
 F_0(g)=K+\tau p F_0(B_d),\qquad
 F_0(g|\ell)=K+\tau p F_0(B_d|\ell)
$$
with the same $K$ for every data restriction.

All exceptional restrictions, meaning those of the $b+r+2$ other bits, have $|F_0|=O_f(r+1)$, allowing constants depending on $P,a$. To check this, their entropy is at most $2H(g)$ because the average restricted law on remaining labels is the marginal, and entropy is concave. Each pair sum is bounded by a constant as in Section 5 of the rigidity proof. In the data pair sums one can sharpen this to $O(p)$ each, since only labels with a nonzero data part can contribute when the two amplitudes in a pair are both nonzero. Specifically the pair sum is bounded by a constant times the total mass of pairs with at least one nonempty data label and both amplitudes nonzero. In these restrictions the two spectral branches are still separated by at least one guard, so only pairs in the active branch can contribute. That branch has mass at most $2p$ in each restriction by the original guard-label probability and Parseval averaging. This last separation argument, not a general estimate from a small nonempty mass alone, gives the bound. The original sign $g$ obeys the same estimate. Since $d p=o(1)$, summing the exceptional terms costs $O_f((r+1)^2)$.

Subtract the $d$ data restriction values and the exceptional restrictions from $(n-1)F_0(g)$. Equivalently, use the sum of the $n$ losses minus $F_0(g)$. This gives
$$
 \mathcal L F_0(g)=\tau p\,\mathcal L F_0(B_d)+O_f((r+1)^2).
$$
For the two choices of $B_d$ this has the prescribed sign and absolute value at least $c'\sqrt N$ for all sufficiently large $N$, uniformly in $d$. Here $c'>0$ may depend on $f$.

## 5. The arbitrary correction cannot remove both conclusions

Throughout a fixed interval, put $u_d=R_n(g)$. The small marginals do not depend on the auxiliary choice because the active data law has uniform marginals through order $k_n$. Upon restricting any data bit the correction is exactly $u_{d-1}$, since the restricted law has uniform data marginals through order $k_{n-1}$ and all other label rules are unchanged. The controls, guard bits and original bits are placed before the data. The same indexing therefore works even for corrections distinguishing the names of coordinates.

The bounds on $I$ give $|u_d|=O_f(1)$. Each restricted sign has influence at most $2I(g)$ by averaging. Thus the exceptional correction terms are $O_f(r+1)$ in total, giving
$$
 \mathcal L R(g)=d(u_d-u_{d-1})+O_f(r+1).
$$
The mean of $d(u_d-u_{d-1})$ from $d=N$ to $2N$ is bounded in absolute value uniformly in $N$. Indeed its sum equals $2N u_{2N}-N u_{N-1}-\sum_{d=N}^{2N-1}u_d$. Averaging the preceding two estimates now yields a positive mean diverging at least as a constant times $\sqrt N$ for the positive choice, and a negative mean diverging in absolute value for the negative choice. Select a dimension attaining at least the first mean and, separately, one attaining at most the second. This completes the proof.

**Implication for the search.** A fixed ratio threshold alone cannot certify the averaged sign of this defect on all functions above that threshold when a strictly better example is available. A restriction argument which uses exact extremality has additional information. In fact in the construction every new data bit has influence $\tau p/2$ while the block of data alone has a cheap entropy description once the controls are fixed. A candidate proof can test for that structural defect directly.

More explicitly, the controls give the switch in [Section 3 of the partition argument](PARTITIONS.md), with selector codimension and number of moved directions both $r$ and branch disagreement $\delta=\tau/2$. If such a $g$ were a maximizer, that estimate would force its ratio to be at most $4+2/\ln2+2\log_2(2/\tau)/r$. This cap tends to $4+2/\ln2$ for the fixed base sign. Thus the perturbation has a direct exclusion test at any hypothetical much larger maximizing ratio.
