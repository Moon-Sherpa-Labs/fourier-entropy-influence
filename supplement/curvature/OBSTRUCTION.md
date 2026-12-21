# No bounded single-coordinate potential for the local curvature test

Use [the two-basis experiment](CURVATURE.md). A sufficient route to universal FEI would be a continuous real cost $R(a,b)$, homogeneous of degree two under real scalars, with $|R(a,b)|\le K b^2$ for some fixed finite $K$, satisfying
$$
      \sum_{i\ne j}\mathcal A^{ij}_t Q
             \le\sum_{i\ne j}\mathcal A^{ij}_t\mathcal D R          \tag{1}
$$
for every sign and every $0<t<1$. Indeed the right side is the derivative of the sum $P_R(t)$ of the one-coordinate costs. Integration against $1-t$ would give $H(f)\le\int_0^1P_R(t)\,dt-P_R(0)\le2K I(f)$.

**This route fails even for one fixed positive rate.** It also fails if the same test is averaged over any fixed probability distribution of rates bounded away from zero. The result concerns a specified form of the comparison. It does not preclude controlling the full integral using a contribution localized near zero.

## 1. Four tables suffice

Both sides of the pointwise inequality $Q(C)\le\mathcal D R(C)$ vanish at a rank-one table. For the potential this follows from homogeneity and preservation of the sum of squares of the other factor. Thus [the Boolean embedding](EMBEDDING.md) implies that (1) at one fixed $t>0$ for all signs would imply the pointwise inequality on every real matrix. The same reasoning works for an average on $[\tau,1]$.

At any matrix $C$ consider the list $C,CW,WC,WCW$, including repetitions. Right or left multiplication by $W$ changes the sign of the mixed entropy difference $Q$ by interchanging the two corresponding basis choices. The sum of $\delta R$ over the list vanishes by cancellation under right multiplication by $W$. The transpose terms cancel by left multiplication. Therefore an inequality at all four matrices forces equality at each of them. This uses only finite identities.

Now set $C=\operatorname{diag}(1,b)$ with $0<b<1$ and $m=1+b^2$. Measuring both in frequency gives identical bits of entropy $h_b(b^2/m)$. In either mixed measurement the two outcomes are independent. Both spatial measurements contribute a nonnegative mutual information $J_{XX}$. At this symmetric table the required equality reads
$$
 \frac{R(1,b)+R(1,-b)}2 - R(1,0)-R(0,b)
                   =m h_b(b^2/m)+J_{XX}(C)
                   \ge b^2\ln(1/b^2).                             \tag{2}
$$
The left side is at most $2K b^2$, since $R(1,0)=0$. This is impossible as $b\downarrow0$. If $R$ is nonnegative the bound is even $K b^2$.

In particular at $b=2^{-r}$ any cost valid on those four tables alone needs $K\ge r\ln 2$. They are attainable up to scaling with just $4(r+2)$ auxiliary bits per example by the direct construction of [EMBEDDING §1](EMBEDDING.md). In fact each transformed spatial table is proportional to integers of magnitude at most $2^r+1$ by multiplying out the two unnormalized Walsh matrices. Division by $2^{r+1}$ makes them means of signs on $r+2$ bits. This last statement concerns the designated pair at full auxiliary measurement. For the all-pair conclusion at smaller positive rates use the parity limit there.

## 2. Higher differences

The same obstruction applies if one takes any fixed order $k\ge2$ of the mixed difference and uses the alternating difference of a bounded one-coordinate cost on the other $k-1$ coordinates.

For an array $C$ on $k$ sites let $E_A(C)$ be the entropy of the squared amplitudes normalized by their sum, multiplied back by the mass, using $Z$ on $A$ and $X$ elsewhere. Define
$$
        Q_k(C)=\sum_{A\subseteq[k]}(-1)^{k-|A|} E_A(C).
$$
Define $\mathcal D_k R$ by choosing one remaining site $i$, taking the alternating difference on the other $k-1$ sites with sign $(-1)^{k-1-|A|}$, summing $R$ on the resulting two-component slices, and averaging over $i$. At $k=2$ these are exactly $Q,\mathcal D R$. The derivative interpretation follows by differentiating the same multilinear expectation $k$ times for entropy and $k-1$ times for the summed potential. The linear correction has zero $k$th derivative. For $k>2$ the lower-order Taylor terms at zero would also have to be considered in any application.

Both functionals vanish when any one site factors off. For entropy this follows by additivity on independent outputs. For a remaining-site cost, a different factorized site contributes its squared norm by homogeneity in either basis, so differencing there gives zero. If the remaining site itself factors off, its cost is independent of how all the other sites are measured after summation over outcomes. Hence [EMBEDDING](EMBEDDING.md) applies. The sum of either functional over the $2^k$ changes of bases on subsets of sites is zero. For $Q_k$ use any site and for each cost summand use any differenced site. Therefore a pointwise inequality again forces equality everywhere.

Take the array with value one at $0^k$, $b$ at $1^k$ and zero elsewhere. With at least one site measured in $Z$, the outcome entropy is $h_b(b^2/m)+(k-|A|)\ln2$ after normalization. With all in $X$, it is $k\ln2-[\ln2-h_b(1/2+b/m)]$ since only parity affects the squared amplitudes. For a remaining-site cost, as soon as one other site is measured in $Z$ the outcome sum is $R(1,0)+R(0,b)$. With all other sites measured in $X$ it is $[R(1,b)+R(1,-b)]/2$. Thus
$$
 \begin{aligned}
  Q_k&=(-1)^{k-1}m\big[h_b(b^2/m)+\ln2-h_b(1/2+b/m)\big],\\
  \mathcal D_k R&=(-1)^{k-1}\big[(R(1,b)+R(1,-b))/2-R(1,0)-R(0,b)\big].
 \end{aligned}
$$
Equality requires the same impossible logarithmic term as in (2).

One may also allow a potential with a different linear combination of increments on the distinguished sites provided its full difference has zero sum over the orbit and is $O(b^2)$ on this array. Those two properties already give the contradiction. No such conclusion is asserted for arbitrary multi-coordinate potentials.
