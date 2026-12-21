# Correcting the order-two term in the halving proof

This amends [EXCESS §2, the case with a singleton partner](../sampling/EXCESS.md). The historical file remains unchanged to preserve the error. Use the notation of [HALVES §2](../sampling/HALVES.md), $M\ge4$ even, $\alpha=1/(M-1)$, $q=1-\alpha$, $\phi(b)=-b^2\ln b^2$, and $c=1+\ln4$. The mean-zero list $b$ on $M$ symbols has mean square $s$. A uniformly retained half has mean $Z$ of this list and $U$ is a uniform member of the retained half.

At $s=1$ the previously asserted comparison
$$
       \mathbb E\phi(b)-c\alpha\ \ge\ q\mathbb E\phi(b)-c\alpha
$$
is reversed. Indeed $\mathbb E\phi(b)\le0$ by Jensen. At $M=4$, $b=(-\sqrt2,0,0,\sqrt2)$, one has $\mathbb E\phi(b)=-\ln2$, so the old left side is smaller by $(\ln2)/3$. This invalidates that intermediate step.

## Repair before dropping the signed term

At $s=1$, for $B=b(U)$ use the quadratic lower bound on $\phi(B-Z)$ with radius $|B|+1$, since $|Z|\le1$ by complementary halves. The inequality is obtained by adding $(3+2\ln(|B|+1))x^2$ to $\phi(x)$, which makes it convex on that interval. The conditional moments $\mathbb E(Z\mid U)=\alpha B$ and $\mathbb E(Z^2\mid U)=\alpha$ follow by sampling the other members and by complementary halves, respectively. Thus
$$
 \begin{aligned}
 \mathbb E\phi(B)-\mathbb E\phi(B-Z)
 &\le\alpha\mathbb E[B\phi'(B)+3+2\ln(1+|B|)]\\
 &\le\alpha[2\mathbb E\phi(B)+1+\ln4]
 \le\alpha[\mathbb E\phi(B)+c].
 \end{aligned}
$$
Here $B\phi'(B)=2\phi(B)-2B^2$, $\mathbb E|B|\le1$ and the last step uses the correct sign. Equivalently, the intermediate lower bound uses **$1-2\alpha$** times $\mathbb E\phi(B)$ before relaxing to $q$ times that expectation. For general $s>0$, apply the result to $b/\sqrt s$ and use $\mathbb E(B-Z)^2=qs$. The scale logarithms cancel and the result is
$$
           \mathbb E\phi(B-Z)\ge q\mathbb E\phi(B)-\alpha cs.        \tag{1}
$$
The zero list gives equality. This is exactly the inequality needed for an active pair whose inactive partner has degree one. Averaging over the other coordinates bounds the loss by $\alpha[\eta(p^*_{T+j})+cp^*_{T+j}]$ using concavity of $\eta(u)=-u\ln u$. The earlier [test of the whole step](../sampling/half_checks.py) did not test the wrong intermediate comparison. [The new test](repair_checks.py) exercises both comparisons directly.

## Dependency and constants

The mixed-pair estimate in HALVES discards the entire nonpositive term $2\alpha\mathbb E\phi(B)$ for an absolute cost at $s=1$. It needs no repair. The affected higher-level comparison in EXCESS, the [disjoint formula consequence](../sampling/FORMULAS.md) and the associated summary retain their conclusions with (1). Here are the details needed for reuse with a different base class.

Write $f_A$ for the product projection centered in coordinates in $A$ and averaged elsewhere, $p_A=\mathbb E f_A^2$, $G_2=\sum_{|A|\ge2}\mathbb E\phi(f_A)$, $D=\sum_{|A|\ge2}(|A|-1)p_A$. For $M=2^k$, $k\ge2$, one pass independently halves the alphabet of each coordinate, consecutively. Each step thins its coordinate with deletion probability $\alpha$ in the averaged label law. Thus $\mathbb E D'\le qD$ since $qd-1+\alpha^d\le q(d-1)$ for $d\ge1$, and the empty label contributes zero. The entropy charges before multiplying by $\alpha$ are as follows.

* All mass terms together cost at most $2(4+\ln8)D$ since an initial label only loses members and $\sum_{|A|\ge2}|A|p_A\le2D$.
* For partners both of degree at least two the additional logarithmic ratio in [HALVES (3)](../sampling/HALVES.md) costs at most $\sum_{|A|\ge2}\eta(p_A)\le G_2+2D\ln M$. The first bound uses the reverse chain rule on the high-degree submeasure as in EXCESS. In detail, augment each ratio by its nonnegative binary partner, then forget the earlier bits in the conditional entropy. After averaging the earlier selections the suffix submeasure can only have lost mass from the high-degree cutoff. Conditional entropy weighted by the submeasure mass is concave and increases under adding mass, by the binary entropy perspective. This bounds the sum by the initial chain cost. For the second bound use $f_A^2\le M^{|A|}p_A$.
* The additional pair term in (1) costs at most $(180+16\ln M)D$. Indeed let $\nu$ be the initial label thinned independently by one half. For a pair $U$ containing the current coordinate, $\mathbb E p^*_U\le4\nu_U$ since deleting each extra coordinate costs at most $1/2$. Concavity gives $\mathbb E\eta(p^*_U)\le4\eta(\nu_U)+4\nu_U/e$ by writing the mean as $4t\nu_U$, $0\le t\le1$. Sum twice over pairs and use [EXCESS (3)](../sampling/EXCESS.md), $\sum_{|U|=2}\eta(\nu_U)\le(22+2\ln M)D$ and $\sum_{|U|=2}\nu_U\le D/2$. These last two facts follow before the halving argument from the fair quadratic-level estimate there and [independent-pair mixing](../sampling/BLOCKS.md). They involve no FEI assumption.

Consequently $\mathbb E G'_2\ge qG_2-\alpha(194+18\ln M)D$. If every final fair two-symbol section has $G_2\le C_0 D$ with $C_0\ge0$, iteration gives
$$
 G_2\le (C_0+184)D,\qquad
 \sum_{k=2}^{\infty}\frac{194+18k\ln2}{2^k-2}<184 .                \tag{2}
$$
The sum is bounded with $\ln2<694/1000$ through $k=8$ and tail at most $(194+180\cdot.694)/255$ by geometric summation. No ratio is taken at zero excess. A common dyadic denominator realizes arbitrary dyadic probabilities by duplicating symbols, which leaves all original projections unchanged on pullback. Positive finite laws follow by continuity and zero-mass symbols may be removed. For a restricted class the section hypothesis must hold for all two-symbol choices including repeated original symbols.
