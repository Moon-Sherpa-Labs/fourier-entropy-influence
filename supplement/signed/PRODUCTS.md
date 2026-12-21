# An analytic estimate for products of flips

**Status.** The argument below gives a dimension-independent bound for each fixed read limit on binary polynomials and a more flexible sufficient condition using joint activations. The read limit is unbounded on arbitrary signs. This is a research draft for review. It makes no claim of priority.

## 1. An interpolation test

All inputs are independent uniform bits. For a sign $f$ let $a_S=\widehat f(S)$ and $H=\sum_{a_S\ne0} a_S^2\log_2(1/a_S^2)$. Suppose $F(z,x)$ is bounded and continuous on $0\le \Re z\le1$, analytic in the interior and analytic near zero, with $F(0,x)=f(x)$. If for every real $t$
$$
\|F(it,\cdot)\|_2\le1,\qquad
\|\widehat{F(1+it,\cdot)}\|_1\le1,
$$
then
$$
\frac{\ln 2}{2}H\le-\Re\mathbb E[f(X)\partial_z F(0,X)]. \tag{1}
$$
Indeed the scalar analytic function
$$
G(z)=\sum_{S:a_S\ne0}\operatorname{sgn}(a_S)|a_S|^{1-z}\widehat{F(z,\cdot)}(S)
$$
has absolute value at most one on the first edge by Cauchy-Schwarz and Parseval and on the second by the triangle inequality. The same holds inside by the three-lines theorem. Equivalently apply the maximum principle on expanding rectangles to $e^{\epsilon(z^2-1)}G(z)$, then send $\epsilon$ to zero. Now $G(0)=1$ and $\Re G'(0)\le0$. Differentiating gives (1). In particular no estimate on the minimum nonzero coefficient is used.

## 2. Setting up a product

Write $J_j$ for a nonconstant indicator of an event depending on coordinates in $V_j$, set $\mu_j=\mathbb E J_j$, and choose
$$
d_j\ge\max\left\{1,\log_2(\|\widehat J_j\|_1/\mu_j)\right\}.
$$
In particular a subcube fixing $d$ bits has $\mu=2^{-d}$ and $\|\widehat J\|_1=1$, so one can use $d_j=d$. For a sign $f=s\prod_j(1-2J_j)$, $s\in\{-1,1\}$, put $M=\sum_j\mu_jd_j$. Let $k\ge1$ be an integer such that each input coordinate lies in at most $k$ of the $V_j$.

**Product bound.**
$$
\boxed{\displaystyle H(f)\ \le\ (2+4/k)(4k+1)\, M.} \tag{2}
$$
The read restriction can be replaced by a joint moment condition given below. Overlap of active events at an input is allowed.

Set $\rho=(4k-1)/(4k+1)$ and define
$$
 u_j=2^{-d_j z},\qquad \phi_j=\frac{(1-\rho)u_j}{1-\rho u_j},
 \qquad w_j=1-\phi_j,\qquad
 F(z,x)=s\exp\left(-\frac4k\sum_j\mu_j w_j\right)\prod_j (1-2\phi_j J_j(x)).
$$
All denominators are bounded away from zero in the strip since $|u_j|\le1$. We have $\phi_j(0)=1$, $w_j(0)=0$ and
$$
 w_j'(0)=\frac{d_j\ln2}{1-\rho}=\tfrac12(4k+1)d_j\ln2.
$$
**First edge.** For $z=it$, $|u_j|=1$ and direct simplification gives
$$
 \Re w_j=\frac{(1+\rho)(1-\Re u_j)}{|1-\rho u_j|^2},
\qquad |1-2\phi_j|^2=1+\frac{4(1-\rho)}{1+\rho}\Re w_j
=1+\frac1k\Re w_j.
$$
Here $0\le\Re w_j\le2/(1+\rho)\le 5/4$, since the expression is increasing in $1-\Re u_j\in[0,2]$.

For nonnegative $b_j$ each depending on $V_j$, repeated Hölder gives
$\mathbb E\prod_j b_j\le\prod_j(\mathbb E b_j^k)^{1/k}$. To see this, integrate one coordinate conditional on the others. At most $k$ factors depend on it. Apply Hölder with exponents $k$, padding with factors 1. The resulting $k$-norms depend only on the remaining coordinates. Continue until there are no coordinates left. This is the usual read-$k$ form of generalized Hölder. Compare [Gavinsky, Lovett, Saks and Srinivasan](https://arxiv.org/abs/1205.1478) for related read-limited concentration.

Apply it to $b_j=1+J_j\Re w_j/k$. Writing $a=\Re w_j\in[0,5/4]$, we have $(1+a/k)^k-1\le e^a-1\le4a$. Thus
$$
 \ln\mathbb E\prod_j(1+J_j\Re w_j/k)
 \le\frac4k\sum_j\mu_j\Re w_j.
$$
The square of the scalar exponential supplies $-8\sum_j\mu_j\Re w_j/k$ in the logarithm, so $\|F(it)\|_2\le1$.

**Second edge.** When $z=1+it$, $|u_j|=2^{-d_j}\le1/2$. It follows that
$$
 |\phi_j|\le |u_j|,\qquad
 |\phi_j|\le 2(1-\rho)2^{-d_j}\le 2^{-d_j}/k,\qquad
 \Re w_j\ge1/2.
$$
The Fourier $\ell_1$ norm of a product is at most the product of Fourier $\ell_1$ norms by convolution. Therefore the logarithm of the spectral norm of the product is bounded by $\sum_j2|\phi_j|\|\widehat J_j\|_1\le2\sum_j\mu_j/k$, canceled by the scalar exponential.

**Derivative.** At $z=0$ the logarithmic derivative of each active factor is $-2w_j'(0)$, and the inactive factors have zero derivative. The damping contributes $-4\sum_j\mu_j w_j'(0)/k$. Substitution into (1) gives (2).

**General form.** In place of the read restriction it suffices that for every real $t$,
$$
 \ln\mathbb E\prod_j(1+J_j\Re w_j(it)/k)
 \le \frac8k\sum_j\mu_j\Re w_j(it). \tag{3}
$$
This is exactly the required first-edge bound. The second edge and derivative use no joint distribution assumptions. For example if $\mathbb E\prod_{j\in B}J_j\le\prod_{j\in B}\mu_j$ for every index set $B$, expansion in nonnegative terms gives (3) with $k=1$, regardless of how often inputs occur. A uniform finite $k$ in (3) and a bound $M\le L I$ for suitable representations of every sign would suffice for the conjecture. These two requirements have **not** been established.

## 3. A polynomial bound in the read limit for binary polynomials

Let $P$ be its unique multilinear polynomial over $\mathbb F_2$, meaning the polynomial representing the bit $(1-f)/2$ in coordinates $x_i\in\{0,1\}$. Each nonconstant monomial $J_j=\prod_{i\in V_j}x_i$ gives a flip. In this section assume each variable belongs to at most $k$ distinct monomials. There is no bound on their widths. Then
$$
\boxed{\displaystyle H(f)\le (k^2+2k)(4k+1)\, I(f).} \tag{4}
$$
**Cancellation lemma.** If a multilinear binary polynomial $Q$ has constant coefficient one and $t$ nonzero monomials including the constant, then $\Pr(Q=1)\ge1/t$.

Induct on the number of variables. This holds for a constant. Write $Q=Q_0+x Q_1$, with term counts $t_0,t_1$ and $t=t_0+t_1$. Denote $\Pr(R=1)$ by $v(R)$. If $Q_1$ has zero constant term, both $Q_0$ and $Q_0+Q_1$ have constant term one and at most $t$ terms, so their mean weight is at least $1/t$. If $Q_1$ has constant term one, then both $Q_0,Q_1$ do. The identity $2v(Q)=v(Q_0)+v(Q_0+Q_1)$ gives $2v(Q)\ge\max(v(Q_0),v(Q_1))$ by the triangle inequality for Hamming distance. Hence $v(Q)\ge1/(2\min(t_0,t_1))\ge1/t$. The example $\prod_{\ell=1}^r(1+x_\ell)$ attains equality.

If $Q$ instead has a shortest monomial of degree $b$, set all its variables to one. Only this monomial can contribute to the constant term because all other distinct monomials have at least one variable outside it. The restricted polynomial has at most $t$ terms. Consequently $v(Q)\ge2^{-b}/t$.

For an active input $i$, the binary derivative of $P$ contains exactly $t_i\le k$ distinct monomials obtained by removing $i$ from the terms containing it. Let $d$ be the smallest degree of these original terms. Then
$$
 I_i(f)\ge2^{1-d}/t_i,\qquad
 \sum_{j:i\in V_j}\mu_j\le t_i2^{-d}\le \tfrac12t_i^2 I_i(f).
$$
Summing gives $M\le k^2 I/2$. Combining this with (2) proves (4). A constant sign needs no gates.

This result concerns **parity of conjunctions**. An OR of the same conjunctions is a different function. See [Correia's report on read-limited formulas](https://www.tomdco.com/research/fei-dnf-pdt-robp) for a stronger reported dependence in the OR setting. The arguments here do not depend on that report.

## 4. Two obstacles to dropping the read bound

**Synchronization.** Take $r$ common bits and $m$ independent additional bits $y_j$. Let $U$ indicate that all common bits are one and let $J_j=U y_j$. Use their natural equal costs $d_j=r+1$. For any fixed proposed $k$ in (3), choose $t=1/(r+1)$ so all $u_j=-1$ and $a=\Re w_j=2/(1+\rho)>0$. The left side of (3) equals
$$
 \ln\left(1-2^{-r}+2^{-r}(1+a/(2k))^m\right).
$$
The right side is $4a m2^{-r}/k$. Taking $m=r^2$ and $r\to\infty$ disproves (3) for this representation. In fact $M=m(r+1)2^{-r-1}$ and $I=(m+r)2^{-r}$. Both desired estimates are obstructed. Yet the same product of flips equals a **single** flip on the affine event $U=1,\ \sum_j y_j=1\bmod 2$, of measure $2^{-r-1}$ and Fourier norm one. Here $M$ for the single event is at most $I$, and (3) holds for $k=1$.

**Cancellations in the binary expansion.** For $f=(-1)^{\prod_{\ell=1}^r(1+x_\ell)}$, the binary polynomial has all $2^r$ monomials. It gives $M=(r/2)(3/2)^{r-1}$ while $I=r2^{1-r}$. Changing the input convention by complementing all bits turns this polynomial into a single monomial. Thus a bound for the cost of the original polynomial cannot be required of all signs. These examples rule out particular representations only.

**Earlier unsuccessful estimate.** If $N=\sum_j J_j$ counts active events, expanding the product directly gives an absolute sum of $3^N$ at each input. Squaring this envelope for a tail estimate can introduce $\mathbb E9^N$. Even for disjoint pairs of coordinates with independent gates of probability $1/4$ this equals $3^m$ for $m$ gates, although the true entropy is additive and linear in $m$. The logarithm and the normalization in (1) avoid this loss for restricted read.

**Next issue.** A useful representation would need to handle simultaneous activations and ever smaller probabilities at the same time. The natural binary expansion can fail at both. A promising test is whether factoring shared controls or working on affine subspaces can be done with a total cost tied to actual influence.
