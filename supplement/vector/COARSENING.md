# Every partition with at least three cells admits a strictly better binary coarsening

**Status.** See [the stronger one-pair result](PAIR.md). The conclusion concerns a ratio for partitions with a specified normalization. The last sections explain the distinction between this reduction and a finite upper bound.

## 1. Definition

Let $\Pi$ partition the uniform bit cube $\Omega=\mathbb F_2^n$ into $m$ nonempty cells $A_j$ of masses $\mu_j$. Let $a_j(S)=\mathbb E_x\mathbf1_{A_j}(x)\chi_S(x)$, with $\chi_S(x)=(-1)^{S\cdot x}$. Put
$$
 Q(S)=\sum_{j=1}^m a_j(S)^2,\qquad
 H(Q)=\sum_{Q(S)>0} Q(S)\log_2(1/Q(S)),\qquad
 I(Q)=\sum_S |S|Q(S).
$$
Parseval gives mass one. Also $Q(0)=\sum\mu_j^2$, and
$$
 I(Q)=\tfrac12\sum_i\Pr[\Pi(x)\ne\Pi(x+e_i)].
$$
Indeed the vector of cell indicators has squared half-difference $1/2$ on changing edges and zero otherwise. By connectedness, $I(Q)>0$ iff $m\ge2$. Write
$$
 d=1-Q(0),\qquad D=d^2-\sum_{j<k}(2\mu_j\mu_k)^2 .
$$
Here $d=\sum_{j<k}2\mu_j\mu_k$. Thus $D>0$ for $m\ge3$ and $D=0$ for $m\le2$.

**Theorem.** If $m\ge2$, some nonconstant coloring of the cells with two colors induces a partition with law $R$ satisfying
$$
 \frac{H(R)}{I(R)}\ \ge\
 \frac{H(Q)}{I(Q)}+\frac{D}{4\ln(2)\, I(Q)}. \tag{1}
$$
In particular every finite-dimensional partition maximizer is binary.

## 2. The nonempty frequencies

Color each cell independently with a bit $B_j$ whose probability $t$ of one satisfies $t(1-t)=1/6$. Either root works. For $S\ne0$ the $a_j=a_j(S)$ sum to zero. The two new coefficients are $Y=\sum B_j a_j$ and $-Y$, so $R(S)=2Y^2$. Since $Y=\sum (B_j-t)a_j$, use the second and fourth centered moments of a Bernoulli bit. With $u=t(1-t)$ they are $u$ and $u(1-3u)=3u^2$ at the chosen $u=1/6$. Independence and centering give
$$
 \mathbb E Y^2=uQ(S),\qquad
 \mathbb E Y^4=3u^2\sum_j a_j^4+6u^2\sum_{j<k}a_j^2a_k^2
               =3u^2 Q(S)^2.
$$
Therefore
$$
 \mathbb E R(S)=Q(S)/3,\qquad
 \mathbb E R(S)^2=Q(S)^2/3. \tag{2}
$$
In particular $\mathbb E I(R)=I(Q)/3$.

Write $\eta(x)=-x\log_2 x$, including $\eta(0)=0$. If $Q(S)>0$, sample the colorings with probabilities reweighted by $R(S)/\mathbb E R(S)$. Their mean of $R(S)$ is exactly $Q(S)$ by (2). Jensen's inequality for the convex function $-\log_2$ gives
$$
                   \mathbb E \eta(R(S))\ge\tfrac13\eta(Q(S)).
$$
Outcomes with $R(S)=0$ disappear under the reweighting. If $Q(S)=0$ all terms vanish. This step avoids interchanging entropy and expectation.

## 3. The empty frequency and strict improvement

For an unordered pair $e=\{j,k\}$ put $b_e=2\mu_j\mu_k$ and $Z_e=\mathbf1_{\{B_j\ne B_k\}}$. Then
$$
 W=1-R(0)=\sum_e b_e Z_e,\qquad 0\le W\le d,\qquad\mathbb E W=d/3.
$$
This also covers all-one and all-zero colorings. Since $\eta''(x)=-1/(x\ln 2)\le-1/\ln2$ on $(0,1]$, the chord inequality with the quadratic correction is
$$
 \eta(1-W)\ge\frac Wd\eta(1-d)+\frac{W(d-W)}{2\ln2}.
$$
This uses $d>0$ and $\eta(1)=0$. For two distinct pairs $e,e'$, $\Pr(Z_e=1,Z_{e'}=0)$ is $1/6$ if the pairs share a vertex and $2/9$ if disjoint. In the first case the two ends of $e'$ must agree and the other vertex must differ, with probability $t^2(1-t)+(1-t)^2t$. Thus
$$
 \mathbb E W(d-W)\ge \tfrac16\sum_{e\ne e'} b_e b_{e'}=D/6 .
$$
The sum over distinct unordered edges counts both orders. Combining the estimates gives $\mathbb E H(R)\ge H(Q)/3+D/(12\ln2)$. Since $\mathbb E I(R)=I(Q)/3>0$, the ratio of these expectations is a weighted average of the ratios on colorings with positive influence. Zero-influence colorings contribute zero to both expectations. This proves (1). In dimension zero there is no nonconstant partition.

## 4. What the two regions represent

For a binary partition into two nonempty cells use the sign $f$ that is $+1$ on one region and $-1$ on the other. With $p_S=\widehat f(S)^2$, its law is $Q=(\delta_0+p)/2$ and $I(Q)=I(f)/2$, not $I(f)$. Let $v=1-p_0=\operatorname{Var}f$, and let $h_2$ be binary entropy. Then
$$
 \frac{H(Q)}{I(Q)}
 =\frac{H(f)+2h_2(v/2)-h_2(v)}{I(f)} . \tag{3}
$$
Indeed the two laws have the same conditional distribution away from zero. The bonus $b(v)=2h_2(v/2)-h_2(v)$ is nonnegative by concavity. It satisfies $b(v)\le 2v$ by convexity and $b(0)=0,b(1)=2$ (differentiate twice on $(0,1)$). Thus the gain in ratio is at most two by $v\le I(f)$. A binary partition is still an arbitrary Boolean sign up to a global reversal.

There is a short independent verification that the unrestricted optimal partition constant equals the unrestricted Boolean constant. Take the product of $k$ independent copies of the partition with law $Q$. Give each product cell an independent uniform sign, and let $f$ be the result. The expected squared coefficient at $S$ is $Q^{\otimes k}(S)$ and the fourth moment is at most three times the square of that mass by expanding independent sign sums. Reweighting and Jensen as in Section 2 yield
$$
 \mathbb E H(f)\ge kH(Q)-\log_2 3,\qquad \mathbb E I(f)=k I(Q).
$$
Thus any finite Boolean constant $C$ bounds $H(Q)/I(Q)$ by division by $k$ and passage to the limit. Conversely (3) shows that a partition bound suffices. This argument also follows from [the Gaussian vector result](ROUNDING.md), but does not require it. It is essential to allow dimension to grow when using this comparison of optimal constants. In fixed dimension one both nonconstant signs have zero entropy and the binary partition ratio is two.

**Limitation.** The reduction (1) removes all larger alphabets from the fixed-dimensional partition extremal problem. It gives no dimension-free upper bound for (3). In particular the two-region description alone cannot close the original gap.

## 5. Earlier merger calculation

For comparison, suppose $\Pi$ is a maximizing nonconstant partition in its dimension. Merge just cells $j,k$. The new law is $Q+2a_j a_k$, with the product taken pointwise. In this paragraph entropies and relative entropies use natural logarithms. Put $C=H_{\rm nat}(Q)/I(Q)$, $L(S)=-\ln Q(S)$ on its support. No merger creates mass outside this support. Maximality and the entropy tangent identity give
$$
 2\sum_S a_j(S)a_k(S)(L(S)-C|S|)
 \ \le\ {\rm KL}(Q+2a_j a_k\Vert Q).
$$
The sum on the left is over positive mass. Summing over pairs gives $-\ln Q(0)$ because the summed mass changes equal $\delta_0-Q$. A simple bound $\mathrm{KL}\le\chi^2$ gives $-\ln Q(0)\le 2$.

Here is the refinement to one nat. At a fixed positive label mass put $x_i=a_i/\sqrt{Q}$, $y_i=x_i^2$ and $s=\sum y_i^2$, so $\sum y_i=1$. The contribution to the sum of divergences divided by $Q$ can be written as $\sum_{i<j}F(2x_ix_j)$ after subtracting the linear terms, which integrate to zero for each pair. Here $F(t)=(1+t)\ln(1+t)-t$ with the endpoint value defined continuously. For $|t|\le1$,
$$
 F(t)\le t^2/2+|t|^3/2,\qquad
 F(t)\le t^2/2-t^3/6+t^4/3 .
$$
These follow from the Taylor coefficients $(-1)^j/[j(j-1)]$ for $j\ge2$ and their absolutely summable tails. The quadratic terms sum to $1-s$. If $s\ge1/2$, the first remainder sums to at most
$$
 4\sum_{i<j}(y_i y_j)^{3/2}\le 2(s-\sum_i y_i^3)\le 2(s-s^2)\le s .
$$
If $s\le1/2$, put $u=\sum y_i^3/s$, so $s\le u\le1$. The second remainder sums to at most
$$
 (2/3)\sum_i y_i^3+(8/3)(s^2-\sum_i y_i^4)
 \le s[(2/3)u+(8/3)(s-u^2)] .
$$
Here the signed cubic sum discards a nonpositive square and $\sum y_i^4\ge s u^2$. The bracket is at most one by replacing $s$ by $\min(u,1/2)$ and considering the intervals on either side of $u=1/2$. Thus $-\ln Q(0)\le1$. The newer coarsening theorem gives the stronger $Q(0)\ge1/2$ immediately because the maximizer is binary.

## 6. Tests

[coarsen.py](coarsen.py) enumerates all partitions on cubes through eight vertices, checks the two moments and the empty-label correction with integer weights, and verifies strict ratio improvement for every partition with at least three cells by comparing integer powers. It also checks larger samples. The explicit entropy gain with $\ln 2$ is evaluated numerically. The finite counts in [the output](coarsen-checks.txt) are not used in the proof.
