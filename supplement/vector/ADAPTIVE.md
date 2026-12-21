# Local costs after arbitrary short restrictions

**Post-review theorem.** This strengthens [the coordinate averaging result](LOG.md). Even allowing a strategy to choose the next queried bit after inspecting all previous answers, it cannot in general improve the worst-case aggregate constant for short sequences. This is a limitation on an upper-bound strategy. It does not show the aggregate constant is infinite.

## 1. Quantifiers

Let $f$ be any nonconstant sign on $n\ge1$ bits and $0<\lambda\le1$. Let $g$ be any continuous real function on $[0,1]$ with $g(0)=0$ and define the adjacent-pair cost $A_i^g$ as in [LOG](LOG.md). Write $L=2^a$ with $a\to\infty$. There are signs $F_L$ on
$$
              N=n[nL^2+a(L^2+1)]
$$
bits such that for every integer sequence $b_L=o(L)$,
$$
 \begin{split}
 A_i^g(F_L|_\tau)&=\frac{\lambda}{n}\sum_{r=1}^n A_r^g(f)+o(1),\\
 I_i(F_L|_\tau)&=\frac{\lambda}{n}I(f)+o(1)
 \end{split}
 \tag{1}
$$
uniformly over **every** partial assignment $\tau$ fixing at most $b_L$ bits and every remaining bit $i$. The construction does not depend on $g$ or $b_L$. In particular any query bound $b(N)=o(\sqrt{N/\log N})$ works along these dimensions for fixed $n$. All estimates concern fixed $n,f,\lambda$ as $L$ grows.

The loss of Fourier entropy on restricting one bit and averaging over both answers is exactly $A_i^g$ for
$$
 g(u)=h_2(u)+1-h_2(1/2+\sqrt{u(1-u)}),
$$
as follows from the two restricted coefficients $a+b,a-b$ in [the earlier restriction calculation](../upper/RELAXATION.md). Therefore for **any** decision tree of depth at most $b_L$ making at least one query, querying only unfixed coordinates, the ratio
$$
 \frac{H(F_L)-\mathbb E H(F_L|_{\rm leaf})}
      {I(F_L)-\mathbb E I(F_L|_{\rm leaf})}
 =\frac{\sum_i[H(f)-\mathbb E H(f|i)]}{I(f)}+o(1).
 \tag{2}
$$
The expectation follows a uniform input, with any internal randomization independent of it. Indeed, the numerator and denominator telescope with node weights equal to reaching probabilities. Each node has approximately the same ratio by (1) and its influence decrement tends uniformly to the positive number $\lambda I(f)/n$. Thus the errors do not have to be multiplied by depth when comparing ratios. Taking the supremum over all input dimensions, the optimal worst-case constant for the best such tree is the supremum of the aggregate ratio on the right, provided the allowance $b(N)\ge1$ satisfies $b(N)=o(\sqrt{N/\log N})$ and the comparison ranges over trees with positive expected influence decrement. The upper bound uses a cheapest single query.

## 2. Coordinates and modes

Use two separate rectangular arrays of bits, each with $n$ rows numbered $0,\ldots,n-1$. The first has $K=nL^2$ columns and the second $K'=a(L^2+1)$. In any array of width $M$ define the blocks in mode $j\in\{0,\ldots,L-1\}$ by
$$
              B_r^j=\{(c,r+jc\bmod M):0\le c<n\},
              \qquad 0\le r<M .
$$
These blocks partition that array. Two distinct bits share a block for at most one mode. For different rows this follows since $|j-j'|\,|c-c'|<M$, and for equal rows it is immediate. Here and below take $L$ sufficiently large for the fixed $n$.

Select a mode using only row zero of the second array. Divide that row into $a$ disjoint sets of $L^2+1$ bits and take their majority bits as the binary digits of $j$. These are fair independent digits before conditioning. For the first $\lfloor\lambda L\rfloor$ modes the function on a data block is $f$ cyclically permuted by $j\bmod n$ positions. In all other modes that function is the constant $+1$.

We also need a way to separate different modes in Fourier space without reserving any coordinate permanently for the task. For $0\le u<v<L$ designate the bit at row zero and column
$$
                       n(uL+v)
$$
of the first array as the tag of the pair $\{u,v\}$. In modes $u$ and $v$ only, omit the whole data block containing that tag and replace its factor by the sign character of the tag in mode $u$, and by $+1$ in mode $v$. Different tags in a given mode occupy distinct blocks because each has row zero. All other blocks of both arrays use their prescribed data function. Let $h_j$ be the product of the factors in mode $j$, and set
$$
                        F_L=\sum_j \mathbf1_{\{\text{mode }j\}} h_j .
$$
Every input activates exactly one mode. The selector bits themselves belong to ordinary data blocks. A tag bit works as data in the other $L-2$ modes.

**Bounded number of exceptions per coordinate.** A coordinate $(c,t)$ of the first array is in a replaced block in at most three modes. There is no wrap in $n(uL+v)+cj$ when $j=u$ or $j=v$, since the maximum tag position is $n(L^2-L-1)$ and $cj<nL$. For $j=u$ a fixed $t=(nL+c)j+nv$ determines at most one $j$, since the ranges indexed by $j$ are disjoint. For $j=v$ we have $t=nLu+(n+c)j$. The range of $(n+c)j$ has length less than $2nL$, allowing at most two $u$, each with at most one $j$. The second array has no replacements.

## 3. Conditioning and the selector

After any assignment of $b=o(L)$ bits the conditional probability $\rho_j$ of each mode is $(1+o(1))/L$, uniformly. Here is a direct argument. If $d$ bits are fixed in a majority group, its probability of either answer differs from $1/2$ by at most $C d/L$. One can couple with independent fair values at the $d$ positions. The possible thresholds for the sum of the remaining fair bits differ by at most $d$, and the largest binomial atom is $O(1/L)$ for $L^2+1-d$ trials. The atom bound follows from the central binomial estimate in [FINITE](FINITE.md), also for odd counts by averaging. Independence of the remaining groups gives a product of factors $1+O(d/L)$ relative to $1/L$. As the sum of the $d$'s is at most $b$, the relative error tends uniformly to zero. This still holds if an additional block of at most $n$ bits is fixed.

Fix such a restriction and a remaining coordinate $i$. Call a mode good for this calculation if

1. it is not an endpoint of any pair whose tag is fixed or equals $i$,
2. the block containing $i$ is not replaced, and
3. this block contains no fixed coordinate.

At most $2(b+1)+3+b$ modes are excluded, by the pair and block counts. Thus the sum of excluded probabilities is $o(1)$. In the restricted sign discard the excluded summands. Their total squared norm is that probability, since the events selecting modes are disjoint. By Parseval and Cauchy-Schwarz the squared Fourier measures before and after this deletion differ by $o(1)$ in $\ell^1$.

For each good mode the factor from its tag against any other good mode is a fixed character at that position, with the opposite *frequency bit* to the other mode. The selector never reads this tag. The tag is neither fixed nor equal to $i$. Consequently even after erasing frequency bit $i$, the Fourier supports of the retained summands are pairwise disjoint. Their adjacent-pair costs at $i$ add exactly.

## 4. Factoring the block containing the queried coordinate

In a good mode write $U_j$ for the restricted selector indicator times the restricted product $h_j$. Its squared norm is $\rho_j$. To evaluate its own cost, replace the selector alone by the one obtained by fixing its inputs in the block of $i$ to zeros, leaving data inputs unchanged. Call this modified summand $V_j$. The block contains at most one selector bit, in row zero. Thus the two events for the given mode, as that bit varies, are nested by monotonicity of that majority digit in the desired direction. Their conditional probabilities with the bit fixed either way are both $(1+o(1))/L$ by §3. It follows that the probability the indicator changes is $o(1/L)$. If no selector bit is present it does not change at all. We have
$$
 \|U_j-V_j\|_2^2=o(1/L),\qquad
 \|\widehat U_j^{\,2}-\widehat V_j^{\,2}\|_1=o(1/L)
$$
uniformly, using $\|U_j\|_2+\|V_j\|_2=O(L^{-1/2})$. The modified functions for different modes need not have disjoint input supports. We compare their individual costs only after using disjoint Fourier pairs for the original retained summands.

Apply uniform continuity of the adjacent-pair functional on bounded-mass measures, proved in §4 of [LOG](LOG.md), to the two measures scaled by $L$. By homogeneity the difference of their costs is $o(1/L)$. In $V_j$ the complete block of $i$ factors off, hence its cost is $(1+o(1))/L$ times the corresponding one-block cost. The remaining factors have squared norm $(1+o(1))/L$ because their data signs have magnitude one. For a constant data mode the cost is zero by $g(0)=0$.

Summing over the good modes deletes only $o(L)$ terms of order $O(1/L)$ from the complete cyclic average. Applying continuity also to the original deletion proves (1). Taking $g(u)=u$ gives the influence statement. This proves the theorem.

## 5. Limits of this result

This rules out improving the sharp aggregate constant solely by short adaptive coordinate choices over arbitrary signs. It does not prevent proving a finite aggregate bound, a bound for actual maximizers, or an argument using larger restrictions, affine queries or a different quantity. The exponent in the depth allowance is only a feature of this construction.
