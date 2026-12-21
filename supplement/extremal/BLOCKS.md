# Bounds from restrictions to groups of input directions

This note gives an upper bound for signs that become affine on cosets of certain subspaces. It also bounds the influence that an exact maximizer can spend on low-ratio restrictions. The constants are independent of dimension when the stated parameters are bounded. The required parameters have no uniform bounds in this work.

## 1. The information in a restriction

Use $\mathbb F_2^n$, uniform inputs and a sign $f$. Write $S$ for its Fourier sample. Let $A$ be any linear subspace of input directions. Let $\pi_A S$ be the restriction of the character $S$ to $A$, i.e. the linear functional $a\mapsto S\cdot a$ there. For an input $x$ define the sign $f_{x,A}(a)=f(x+a)$ on $A$. Its squared spectrum $p_x$ is on the dual of $A$ and only depends on the coset. Denote the entropy of this law by $H(f_{x,A})$. It is unaffected by a change of basis on $A$. For general subspaces we do not identify its influence in an arbitrary basis with ambient coordinate influence.

By expanding $f$ in characters, the coefficient of $\beta\in A^*$ on this coset is $\sum_{s:\pi_A s=\beta}\widehat f(s)\chi_s(x)$. By Parseval in $x$, the law of $\pi_A S$ is the mean of $p_x$. Define the entropy difference
$$
 J_A=H(\pi_A S)-\mathbb E_x H(f_{x,A}).
$$
Take uniform $X$ and sample a label $Y$ with conditional law $p_X$. Then $J_A=I(X;Y)$ in bits, a nonnegative number. Set
$$
 d_i(x,A)=\min_{a_0\in A,\,\sigma\in\{-1,1\}}
    \Pr_{a\in A}\{f(x+a)\ne\sigma f(x+e_i+a_0+a)\}.
$$
The following estimate can be much smaller than charging for every coordinate flip outside a block.
$$
 \boxed{\quad 0\le J_A\le\frac{2}{\ln2}\sum_i\mathbb E_x d_i(x,A)
                \le\frac{2}{\ln2}\sum_{i:e_i\notin A} I_i(f).\quad} \tag{1}
$$
For a proof, the chain rule and independence of the input bits give $I(X;Y)\le\sum_i I(X_i;Y\mid X_{-i})$. The summand averages the entropy of mixing the neighbor laws $p,p'$ with equal weights minus their mean entropy. For a label with masses $u,v$ and $u+v>0$ its contribution to that difference in nats is
$$
 \frac{u+v}{2}\left[\ln2-h_2(u/(u+v))\ln2\right]
       \le \frac12(\sqrt u-\sqrt v)^2 .
$$
This is the [two-point logarithmic inequality](../smoothing/THINNING.md), obtained by integrating $\operatorname{atanh}z\le z/\sqrt{1-z^2}$ at $z=|u-v|/(u+v)$. It includes the endpoints and a zero pair contributes nothing. The square roots are absolute coefficient values. Their squared distance is at most that of the coefficient vectors after any translation and sign change of one of the two functions on $A$. By Parseval the latter squared distance is four times their disagreement probability. Minimize separately at each $x,i$. For $e_i\in A$ a translation makes the distance zero. Otherwise the unmodified comparison has mean $I_i$. This proves (1).

The factor $1/\ln2$ in this particular scalar estimate in bits cannot simply be dropped. For example at $u=3/4,v=1/4$, $1-h_2(3/4)>1-\sqrt3/2$. It suffices to use $h_2(3/4)=2-(3/4)\log_2 3<13/16+1/128<\sqrt3/2$, where $\log_2 3>19/12$ follows by integer powers. The sharper constant in the next section uses deterministic labels.

## 2. A linear bound from affine coset restrictions

Suppose every restriction to a coset of $A$ is a character times a constant sign. Then $p_x$ is a point mass at a label $\lambda_A(x)$. Define a local test
$$
 B_{i,A}(x)=\mathbf1\{\text{some }a\in A\text{ has }
 f(x)f(x+e_i)f(x+a)f(x+e_i+a)=-1\}.
$$
It equals the indicator that $\lambda_A(x)\ne\lambda_A(x+e_i)$. In the mutual information comparison above, the two conditional point masses contribute one bit if distinct and zero otherwise. Also the disagreement on a pair of cosets with distinct labels is exactly $1/2$ by orthogonality of different characters. Consequently
$$
 H(\pi_A S)\le\sum_i\Pr[B_{i,A}(X)=1]
  =2\sum_i\mathbb E\mathbf1_{\{f(X)\ne f(X+e_i)\}} B_{i,A}(X) .
 \tag{2}
$$
If $e_i\in A$ the test is zero.

Suppose such spaces $A_1,\ldots,A_r$ span the entire input space. The vector of projected labels determines $S$ because a linear functional is determined by its values on a spanning set. Entropy subadditivity and (2) imply
$$
 H(f)\le2\sum_i\mathbb E\left[
     \mathbf1_{\{f(X)\ne f(X+e_i)\}}\sum_{j=1}^r B_{i,A_j}(X)\right]
                       \le 2r I(f).                              \tag{3}
$$
This preserves **ambient** edge costs. A spanning family containing each standard direction in at least one member improves $2r$ to $2(r-1)$. In particular the latter applies to a partition into $r$ coordinate blocks with affine restrictions. At $r=1$ such a sign has entropy zero.

**Weighted coordinate version.** For coordinate subsets $A$ having the stated property let $w_A\ge0$ satisfy $\sum_{A\ni i}w_A\ge1$ for each coordinate. Replace the inner sum in (3) by $\sum_A w_A B_{i,A}(X)$. For this assertion one uses $H(S)\le\sum_A w_A H(S\cap A)$ by expanding in a fixed coordinate order and conditioning on fewer preceding bits on the right. No linear projection version of that weighted inequality is needed. In particular the coefficient can be $2(\sum_A w_A-1)$. One may instead use the actual weighted mean of the local tests at changing edges.

A coordinate block meets the hypothesis exactly when every two-dimensional face in two of its directions has product of its four signs equal to $+1$. Indeed this makes the sign ratio on any edge in the block independent of the other block bits. Multiplying those ratios reconstructs a character on each restriction. The converse follows by taking the four products. Thus a proper coloring of the graph joining two directions if any such face has product $-1$ gives a valid partition. The local test in (2) for such a block only needs to check its coordinate generators.

The constant two for two coordinate blocks is sharp. Take $f(x,y)=(-1)^{x\cdot y}$ with $r$ bits on each side. Every restriction fixing one side is a character on the other. The Walsh coefficients have magnitude $2^{-r}$ by summing over one side first, so $H=2r$ and $I=r$. The same example refutes a proposed recursion bounding $H-\mathbb E H(f_{x,A})-\mathbb E H(f_{x,A^c})$ by a constant times the probability that both frequency blocks are nonempty. The loss is $2r$ and the probability is $(1-2^{-r})^2$.

## 3. A necessary condition involving arbitrary restrictions of an exact maximizer

For a nonconstant sign with maximal $C=H/I$ up to its dimension and a partition into $r$ coordinate blocks, write $g_j=f_{X,A_j}$, using the original coordinate basis inside each block. Let
$$
                 M=\sum_j H(S\cap A_j)-H(S)\ge0 .
$$
The definition of $J$ and the identity $\sum_j\mathbb E I(g_j)=I$ give the exact formula below.
$$
              \sum_j\mathbb E[C I(g_j)-H(g_j)]+M=\sum_j J_{A_j}.
 \tag{4}
$$
Each bracket is nonnegative by maximality, including at constant restrictions. Thus for every $L<C$,
$$
 \begin{aligned}
 (C-L)\sum_j\mathbb E\left[I(g_j)\mathbf1_{\{H(g_j)\le L I(g_j)\}}\right]+M
  &\le \frac{2}{\ln2}\sum_{j,i}\mathbb E d_i(X,A_j)\\
  &\le \frac{2(r-1)}{\ln2} I .
 \end{aligned}                                                   \tag{5}
$$
A sufficient condition for FEI would be fixed finite $r,L$ and $\eta>0$ such that every exact maximizer with $C>L$ admits a partition into at most $r$ coordinate blocks on which the sum in (5) is at least $\eta I$. It would give $C\le L+2(r-1)/(\eta\ln2)$. The condition is unproved. It asks for a fraction of the influence, not just a fraction of all restrictions. Constant restrictions cannot supply this fraction.

There is a precise limitation to using affine restrictions alone in (5). On a point flip in dimension $n$, a restriction to $k\ge2$ free variables is either constant or a smaller point flip, the latter never affine because its output bias lies strictly between zero and one in absolute value. A singleton block contributes exactly $2/N$ in expected influence from affine restrictions, with $N=2^n$. Thus every partition into at most $r$ blocks captures at most $r/n$ of the influence this way. In dimensions where point flips are not maximizers this does not contradict a specialized statement for large $C$.

**Open step.** To use this route one needs a uniform source of low-ratio restrictions of positive total influence, or a way to exploit the term $M$ or the optimized costs in (5). Equation (4) identifies the entropy that was lost when the correlations of the blocks were dropped.
