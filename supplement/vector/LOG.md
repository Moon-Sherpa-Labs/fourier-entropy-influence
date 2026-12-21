# Equivalence of the cheapest coordinate and the aggregate cost

**Post-review theorem.** This is a reduction for all finite Boolean signs. It includes the logarithmic test left by [the lookup counterexample](OVERLAP.md). In the worst case, choosing the best coordinate cannot improve the universal constant for any one continuous local cost of the following form. The proof also lets us require nearly uniform and arbitrarily small influences.

## 1. Statement

For any continuous real function $g$ on $[0,1]$ and Fourier law $p=\widehat f^{\,2}$ put
$$
 A_i^g(f)=\sum_{T\not\ni i} w_T\,g(p_{T\cup\{i\}}/w_T),
 \qquad w_T=p_T+p_{T\cup\{i\}},
$$
omitting zero weights. Assume $g(0)=0$. Write $I_i=A_i^{u\mapsto u}$, $I=\sum_i I_i$. For nonconstant signs over arbitrary finite cubes,
$$
 \boxed{\displaystyle
 \sup_f\min_{i:I_i>0}\frac{A_i^g(f)}{I_i(f)}
 =\sup_f\frac{\sum_i A_i^g(f)}{I(f)}.}
 \tag{1}
$$
The equality holds in the extended sense. The left supremum does not change if one imposes $0<I_i<\eta$ for every coordinate and $\max I_i/\min I_i<1+\eta$ for any fixed $\eta>0$. A finite list of continuous costs can be equalized at once.

For $g=h_2$ the cost is $E_i=H(S_i\mid S_{-i})$. For $g(u)=-u\log_2 u$, it is exactly
$$
 L_i(f)=\sum_{T:\,p_{T\cup\{i\}}>0,\ i\notin T}p_{T\cup\{i\}}\log_2(1+p_T/p_{T\cup\{i\}}).
$$
For $g(u)=u^{3/4}(1-u)^{1/4}$ it is the rejected asymmetric cost. The first two functions have the same large-ratio logarithm and $0\le E_i-L_i\le I_i/\ln2$. If $C_L$ denotes either side of (1) for $L_i$, then
$$
 C_L\le C_*\le C_L+3/\ln2.
 \tag{2}
$$
Indeed $\sum_i E_i\le H(f)$ by the chain rule. The loss of entropy on restricting bit $i$ is at most $E_i+2 I_i/\ln2$ by the [restriction calculation](../upper/RELAXATION.md). Taking a cheapest coordinate and inducting on dimension gives (2). Constants have zero cost.

## 2. A mixing construction on the data bits themselves

Fix a nonconstant sign $f$ on $n$ bits. Fix $0<\lambda\le1$. Form a finite list of modes by taking the $n$ cyclic permutations of its input positions with probability $\lambda/n$ each, and the constant $+1$ with probability $1-\lambda$. Drop zero weights. Combine modes with identical Fourier probability laws, keeping just one representative sign for each distinct law. Call the resulting signs $f_j$, their laws $p_j$ and weights $\rho_j$. Thus, for each coordinate $i$ of the original cube,
$$
 \sum_j\rho_j A_i^g(f_j)=\frac{\lambda}{n}\sum_{a=1}^n A_a^g(f),
 \qquad
 \sum_j\rho_j I_i(f_j)=\lambda I(f)/n .
 \tag{3}
$$
This uses $g(0)=0$ for the constant mode.

Take $k$ independent $n$-bit blocks $x_1,\ldots,x_k$. Partition the real line into consecutive intervals $B_j$ of standard normal probabilities $\rho_j$. Choose the mode $j$ for which
$$
 Z_k=k^{-1/2}\sum_{d=1}^k(-1)^{x_{d,1}}\in B_j,
$$
assigning boundary points consistently. Define
$$
 G_j=\mathbf1_{\{Z_k\in B_j\}}\prod_{d=1}^k f_j(x_d),\qquad F_k=\sum_jG_j .
$$
This is a sign with no extra selector coordinates. By the central limit theorem $\|G_j\|_2^2\to\rho_j$. Dropping any one or two summands in $Z_k$ affects the interval choice with probability $o(1)$, uniformly in their locations. Indeed a change requires proximity at most $2/\sqrt k$ to one of finitely many boundaries and the limiting normal law has no atoms there. Only the selector is changed, and the scaling stays $k^{-1/2}$. Equivalently, use the maximum binomial atom bound $O(1/\sqrt k)$.

For any two functions of norm at most one,
$$
 \|\widehat u^{\,2}-\widehat v^{\,2}\|_1
 \le\|u-v\|_2\,\|u+v\|_2\le2\|u-v\|_2.
 \tag{4}
$$
Thus the squared Fourier measures of each $G_j$ and its modified version omitting one or two blocks from the selector are $o(1)$ apart in $\ell^1$. Here modification changes $G_j$ in $L^2$ by the square root of a probability tending to zero.

## 3. Why interference disappears

Write $M_j(T)=\widehat G_j(T)^2$ on tuples of $k$ frequency labels. These are positive measures of total mass tending to $\rho_j>0$. Under $M_j$ normalized to a probability the marginal on any one or two specified blocks tends uniformly to $p_j$ or $p_j\otimes p_j$. To see this, omit those blocks from the selector. The modified function factors exactly on them, so this follows by (4) and normalization. Consequently the empirical proportions of the finitely many frequency labels in the $k$ blocks converge in probability to $p_j$. For each label the mean converges by the one-block statement and the variance tends to zero by the two-block statement, separating the $O(k)$ diagonal terms from $k(k-1)$ off-diagonal terms.

The laws $p_j$ are distinct. Assign a tuple to the closest $p_j$ in empirical $\ell^1$ distance, with arbitrary tie breaking. Under each $M_j$ the wrongly assigned mass is $o(1)$. This remains true uniformly upon excluding any one specified block from the classifier, since the empirical vector changes by at most $2/k$. For a single mode take the assignment constant.

Fix a block $d$ and use this classifier on the remaining blocks. For each $j$ replace $G_j$ by the version omitting $d$ from the selector, then in Fourier space retain only tuples assigned to $j$. This changes its Fourier coefficient vector by $o(1)$ in $\ell^2$, uniformly in $d$. Indeed the first change is small by Parseval, and for the second, (4) shows that the discarded squared mass is $o(1)$. The retained arrays have disjoint supports. Their sum is $o(1)$ away from $\widehat F_k$ in $\ell^2$ since the mode count is fixed, so their squared sum is $o(1)$ away from $p_{F_k}$ in $\ell^1$ by Cauchy-Schwarz. The squared sum has precisely the form
$$
                    \sum_j p_j(T_d)\,R_{j,d}(T_{-d}),
 \tag{5}
$$
where $R_{j,d}$ are disjointly supported on the *other* blocks, of masses $\rho_j+o(1)$. Factorization follows because the modified selector and classification both ignore $d$. No identification of signs from squared spectra is required.

## 4. Transferring the coordinate costs

The functional $A_i^g$ extends homogeneously to measures of bounded total mass and is uniformly continuous in $\ell^1$ independently of the number of pairs. For a polynomial approximation $P$ of $g$ on $[0,1]$, the error is at most $\|g-P\|_\infty$ times total mass. For $P$ the map $(x,y)\mapsto(x+y)P(y/(x+y))$ extended by zero at the origin is Lipschitz on the nonnegative quadrant, by its bounded partial derivatives away from the origin and continuity along rays. Sum the Lipschitz estimate over pairs and then take arbitrarily accurate polynomial approximations. This proves the claimed continuity.

Within a block $d$ the pair cost for (5) is exactly $\sum_j\|R_{j,d}\|_1 A_i^g(f_j)$ since adjacent labels in that block use the same assignment. Equations (3)–(5) now show
$$
 A_{d,i}^g(F_k)\longrightarrow\frac{\lambda}{n}\sum_a A_a^g(f),
 \qquad I_{d,i}(F_k)\longrightarrow\frac{\lambda}{n}I(f)
$$
uniformly over all its coordinates. The latter limit is positive. Choose $\lambda$ small first and then $k$ large for the influence constraints. In particular the minimum ratio converges to the aggregate ratio of $f$. The other direction of (1) holds because the aggregate ratio is an influence-weighted mean, with zero contribution from irrelevant coordinates. This proves (1).

## 5. Implication and limitation

In this class of tests a counterexample with a large aggregate cost automatically gives examples where every possible coordinate choice incurs a large cost. This result concerns worst-case constants over all dimensions. It does not equate the best coordinate and the average on a given sign. It also leaves open the finite bound in (2). The next problem is to bound the genuine sum of logarithmic contributions without a pointwise superlogarithmic substitute.
