# A single degree band, sparse supports and an explicit optimal flow

Here is a shorter connection between the [flow test](../transport/DUAL.md) and symmetry on triples. It does not require the winner, tie, moment or degree-limit arguments. The theorem computes a limiting profile exactly for a family derived from arbitrary seeds. The remaining inequality is identified in §5.

Use natural logs. Fix $z>0$ and a nonconstant $n$-input sign $f$ with entropy $H$ and influence $I$. Write
$$
 N=2^d+1,\quad L=\ln N,\quad a=3/\ln2,\qquad
 v=a/2+z,\quad w=3+zH/(2I).
$$
Let $X=Y_+-Y_-$ for independent Poisson variables of mean $1/2$ and $\gamma=\mathbb E|X|$. Thus $0<\gamma<1$, since $\Pr(Y_++Y_-=1)=e^{-1}$ and $\mathbb E X^2=1$ with positive mass at zero. There exist real functions $b_N$ such that

* They are odd, invariant under the projective group of [SELECTOR](SELECTOR.md), mean zero and of norm $\|b_N\|_2=1$. They converge in distribution on the cube to $X$ and $\mathbb E|b_N|\to\gamma$.
* **Every** label of nonzero Fourier coefficient satisfies, uniformly,
$$
       |S|/L=v+O_{f,z}(L^{-1/3}),\qquad
       -\ln|\widehat b_N(S)|/L=w+O_{f,z}(L^{-1/3}).
                                                                    \tag{1}
$$
  Each label lies in a unique group translate of a coordinate set of size $O_{f,z}(L)$. Different translates meet in at most 13 coordinates. Only odd degrees occur and all one-, two- and three-coordinate inclusion probabilities are uniform given the degree.
* For the minimum mean absolute residual under edge capacity $u/L$, as defined in DUAL, for every $u\ge0$,
$$
     \boxed{\displaystyle \lim_{N\to\infty} R_{u/L}(b_N)
                         =\gamma\, (1-u(a+z))_+.}                   \tag{2}
$$
  This also holds for varying $u_N\to u$. The proof supplies the asymptotic primal and dual witnesses. The coefficient $a+z$ here differs from $v$ in (1).

## 1. A sum of marked prefixes

Use $G$ as in SELECTOR, $M=2|G|$, $k=3d+1$ and $m=\lfloor zL/I\rfloor$. Use an ordered template of size $b=k+mn=O_{f,z}(L)$ and full-template overlap at most 13 between distinct images. The random-set argument in SELECTOR §2 applies. For each signed index $j=(g,\sigma)$ use the first $k$ positions as a word and the rest as $m$ ordered blocks $U_{j,h}$ of length $n$. Write
$$
 A_j=\{\text{all word bits equal }\sigma\},\qquad
 F_j=\sigma\prod_{h=1}^m f(\sigma x_{U_{j,h}}),\qquad
                B=\sum_j \mathbf1_{A_j} F_j.
$$
The same word and data positions serve both orientations. This integer-valued sum is odd and group invariant by reindexing. The mean number of active indices is $\lambda=M2^{-k}=1-2^{-2d}$.

The counts of active indices with marks $+1$ and $-1$ converge jointly to $Y_+,Y_-$. Here is a direct verification. For a fixed ordered list of $p$ specified marks, expand the mixed falling factorial moment over tuples of distinct signed indices. Only an $O_p(b^2/N)$ fraction of the $M^p$ possible choices intersect or repeat templates. Opposite orientations in such a tuple are incompatible, and with distinct images the probability of all activations is at most $2^{13\binom p2-pk}$. Hence overlapping tuples contribute $o(1)$. On disjoint tuples the probability equals $2^{-pk}$ times a product of $p$ mark probabilities each equal to $(1+o(1))/2$, since $|\mathbb E f|^m\to0$. The moments converge to $2^{-p}$.

For completeness the first moments give tightness by Markov. Along any pointwise convergent subsequence of the count probabilities, the next order of moments gives uniform integrability at each fixed order. Hence the limiting nonnegative integer pair $(U,V)$ has the stated mixed factorial moments. For $s,t\ge0$ expand $\mathbb E(1+s)^U(1+t)^V$ by nonnegative terms, obtaining $e^{(s+t)/2}$. This absolute summability also permits $s,t\in[-1,0]$ by expansion with signs. The power series in $1+s,1+t$ therefore has precisely the coefficients of two independent Poisson variables. This identifies every subsequential limit. In particular $B$ tends in law to $X$, $\|B\|_2^2\to1$ and $\mathbb E|B|\to\gamma$.

## 2. Exact spectral projection

In each summand of $B$ the word indicator has all coefficient magnitudes $2^{-k}$. Its constant sign on each specified input means the coefficient signs on a word label $R$ are $\sigma^{|R|}$. A data label $T$ has product coefficient $c_T$ in the unoriented product, with the orientation contributing $\sigma^{1+|T|}$. The two orientations hence add to zero on even degrees and to $2^{1-k}c_T$ on odd degrees. For total degree above 13 only one image can supply this label.

Retain only those odd labels in the image with
$$
  ||R|-k/2|\le L^{2/3},\qquad ||T|-mI|\le L^{2/3},\qquad
  |-\ln c_T^2-mH|\le L^{2/3},\quad c_T\ne0.
$$
All these labels have degree above 13 for large $N$. Thus summing the retained pieces gives a genuine orthogonal projection $P$ of $B$. It is invariant and odd. Under the squared data law, the last two conditions have probability $1-o(1)$ by Chebyshev on independent copies of a fixed bounded degree and surprise. Under a uniform word subset the first condition fails with probability $o(1)$. Exactly half the word labels have either parity, so the total squared norm is
$$
    \|P\|_2^2= |G|\,2^{2-2k} 2^k(1/2+o(1))\longrightarrow1 .
$$
Since also $\|B\|_2^2\to1$, $b_N=P/\|P\|_2$ satisfies $\|b_N-B\|_2=o(1)$. Equation (1) follows by taking logs. Its stated norm, distribution, absolute mean and invariance follow as well. In particular $|R_\alpha(b_N)-R_\alpha(B)|\le\|b_N-B\|_1=o(1)$ uniformly in the capacity $\alpha$.

## 3. A flow for the unprojected sum

For each individual marked term and direction $i$, put an antisymmetric field $V_{j,i}$ on its edges. At an active vertex give each word direction value $F_j$ and the opposite endpoint its negative. At an inactive vertex this produces a nonzero word value exactly when a single incorrect word bit can be fixed. In each data direction use $\mathbf1_{A_j}D_i F_j$, with $D_i$ the half-difference. Use zero otherwise. All nonzero entries are $\pm1$. Distinct images can interfere, so let
$$
  V_i=\sum_j V_{j,i},\quad q_i=\sum_j |V_{j,i}|,\quad
  \mathcal E=\mathbb E\sum_i q_i(q_i-1),\qquad \kappa=k+mI .
$$
We have $\mathcal E=o(1)$. Indeed an ordered interfering pair must have intersecting templates, with both words at most one bit away from activation. Opposite orientations cannot both be so near when $k>2$. By transitivity the fraction of intersecting ordered pairs is at most $b^2/N$. Each pair has at most $b$ common directions and probability at most $(1+k)^2 2^{13-2k}$ for the two word conditions. This proves the claim by summation. Clipping each $V_i$ into $[-1,1]$ preserves antisymmetry and changes the divergence by at most $\mathcal E$ in mean absolute norm.

Write $s_j$ for the sensitivity of the product on its data and $C_j$ for the event of exactly one incorrect word bit. At every input
$$
    \sum_i V_i-\kappa B=
        \sum_j \mathbf1_{A_j}F_j(s_j-mI)-\sum_j\mathbf1_{C_j}F_j .
                                                                    \tag{3}
$$
For the first sum the mean absolute value is at most $\lambda\sqrt{m\operatorname{Var}(s_f)}$ by independence of the word from its own data and independence of the seed copies. The second sum has squared norm at most
$$
   \lambda k+\lambda^2 k^2 |\mathbb E f|^{2m}
                       +O(2^{13}\lambda^2 k^2 b^2/N)=O_{f,z}(L).
$$
The first term is the diagonal. Disjoint pairs factor, intersecting pairs use the same word estimate, and opposite orientations are incompatible. Thus the error $E=\|\sum_i V_i-\kappa B\|_1$ is $O_{f,z}(\sqrt L)=o(L)$.

At capacity $\alpha\ge0$ multiply the clipped field by $\beta=\min(\alpha,1/\kappa)$. It follows that
$$
             R_\alpha(B)\le (1-\alpha\kappa)_+\mathbb E|B|
                                          +\beta(E+\mathcal E).
                                                                    \tag{4}
$$
## 4. Matching lower estimate

Use $g=\operatorname{sgn}(B)$ with value zero at zero. It is an allowed bounded dual test by DUAL (2). If $q_i=0$ the sum is unchanged along the edge. If $q_i=1$, exactly one term changes, and the sign of $V_i$ agrees with that of the difference in $B$. For a word edge that difference is $V_i$ and for a data edge it is $2V_i$. By monotonicity of the sign map $|D_i g|=V_i D_i g$ in both cases. For $q_i\ge2$ their discrepancy is at most $1+q_i\le2q_i(q_i-1)$. By antisymmetry
$$
   \left|J(g)-\kappa\mathbb E|B|\right|\le
     |J(g)-\mathbb E g\sum_i V_i|+E\le 2\mathcal E+E .
$$
The dual test and nonnegativity give
$$
           R_\alpha(B)\ge (1-\alpha\kappa)_+\mathbb E|B|
                                          -\beta(E+2\mathcal E).
                                                                    \tag{5}
$$
For $\alpha>1/\kappa$ the right side is nonpositive. The estimates (4) and (5) hold before any limit. Since $\kappa/L\to a+z$, they prove (2) by §2.

## 5. A sufficient question with a constant conversion

Fix $z>0$. Consider sequences of norm-one, odd, group-invariant real inputs on the stated dimensions. Require convergence in distribution to $X$, degree $|S|/L\to v$ uniformly on the Fourier support, support inside translates of one $O(L)$ coordinate set of pairwise overlap at most 13, and
$$
          \|\widehat b_N\|_\infty=e^{-t_N},\qquad
          -\ln|\widehat b_N(S)|=t_N+o(L)
$$
uniformly on that support. The constant in $O(L)$ may depend on the sequence. One can use a common size cap $L h(L)$ for any preassigned $h(L)\to\infty$ by starting each sequence sufficiently late.

Suppose there are fixed $K>0,\ T\ge0,\ 0\le\delta<\gamma$ such that every such sequence with $\liminf t_N/L>T$ satisfies $\limsup R_{K/t_N}(b_N)\le\delta$. Applying (1)–(2) to each seed with $w>T$ gives $\gamma(1-K(a+z)/w)_+\le\delta$. Thus the universal FEI constant in nats obeys
$$
       C\le \frac2z\left(\max\{T,K(a+z)/(1-\delta/\gamma)\}-3\right).
                                                                    \tag{6}
$$
Conversely if $C<\infty$, [DUAL (5)](../transport/DUAL.md) supplies such a $K$ for any fixed $0<\delta<\gamma$ by taking $T>0$ and $K>C/(4\delta)$. Thus the **existence** of the gap in this restricted question is equivalent to FEI. No such gap has been proved. The exact profile above identifies how large the residual can be for each seed, without estimating that seed's entropy ratio from above.
