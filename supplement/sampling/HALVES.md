# Joint entropy on products of arbitrary finite spaces

Use nats throughout. For $r\ge1$, let $C_r$ be the largest ordinary Walsh entropy divided by total flip influence of any nonconstant sign on $r$ independent fair bits. Dummy bits are allowed. These finite numbers are nondecreasing. An absolute bound on them would solve the original question.

## 1. Statement

Take independent coordinates on arbitrary finite probability spaces, discarding zero-probability points, and a sign $f$. Let $E_j$ average coordinate $j$ and put
$$
 f_A=\prod_{j\in A}(1-E_j)\prod_{j\notin A}E_j f,\qquad
 p_A=\mathbb E f_A^2,\qquad v_j=\sum_{A\ni j}p_A,\qquad V=\sum_j v_j.
$$
These are the orthogonal components obtained by averaging or centering each coordinate. The projections commute, are pairwise orthogonal for distinct sets and sum to the identity. Thus $\sum p_A=1$ and $v_j=\mathbb E(f-E_j f)^2$. Here $V$ is expected set size, potentially much larger than the variance of $f$.

With $0\ln0=0$ write
$$
 \begin{split}
 \phi(z)&=-z^2\ln z^2,\qquad
 P=\sum_{A:p_A>0}\mathbb E f_A^2\ln(f_A^2/p_A),\\
 G&=\sum_A\mathbb E\phi(f_A)=H(A)-P,\qquad \Pr(A=a)=p_a .
 \end{split}
$$
In particular $P\ge0$ by convexity. Terms of $G$ can be negative. The subtracted quantity measures how nonuniform the squared components are in the input space. On a fair bit cube each $f_A$ is a constant times a character, so $P=0$ and $V=I$.

We prove the finite comparison
$$
 \boxed{\quad C_r\ \le\ \sup_{f:V>0} G/V\ \le\ C_r+\kappa,\qquad
 \kappa=\sum_{k=2}^\infty\frac{4+(k+3)\ln2}{2^k-2}<6.4 .\quad}       \tag{1}
$$
The supremum allows arbitrary finite input alphabets on $r$ independent coordinates. For the numerical upper bound use $\ln2<0.694$ from the exponential series at $0.694$ through degree five, and sum through $k=8$ bounding the rest by $(4+13\cdot0.694)/255$ by the geometric sum and its first moment. The lower bound uses just fair bits. Constants have $G=V=0$, as does the product of zero spaces. No estimate in (1) takes a supremum over $r$ on the right.

## 2. A scalar comparison that keeps the cancellations

First let all coordinates have $M$ equally likely symbols, with $M\ge4$ even. In one coordinate keep a uniform random subset of size $M/2$ and use its uniform law. Recompute the orthogonal decomposition after restricting the sign. For each pair of labels $T,T+j$ with $j\notin T$, fix the other input values $y$. The two old component values are $a=a(y)$ and $b(x)=b(x,y)$ with $\mathbb E_x b=0$. The new ones at a uniformly chosen retained symbol $U$ are exactly
$$
                    a+Z,\qquad b(U)-Z ,
$$
where $Z$ is the retained mean of $b$. Indeed projection in the other coordinates commutes with that restriction and the new averaging in $j$. Put $s=\mathbb E_x b^2$, $\alpha=1/(M-1)$ and $q=1-\alpha$. Then
$$
 \mathbb E Z=0,\quad \mathbb E Z^2=\alpha s,\quad
 \mathbb E[Z\mid U]=\alpha b(U),\quad
 \mathbb E[Z^2\mid U]=\alpha s,\quad Z^2\le s .                    \tag{2}
$$
The marginal $U$ is uniform. Given $U$, the other retained symbols form a uniform sample from its complement of size $M/2-1$. Their conditional mean is $-b(U)/(M-1)$, giving the third equality. The second follows by $\mathbb E Z^2=\mathbb E[Z b(U)]$. Complementary halves have opposite means. Exactly one of them contains a fixed symbol, so the distribution of $Z^2$ given $U$ equals its unconditional distribution. Finally the mean of the two within-half second moments is $s$, and both dominate $Z^2$.

The scalar bound we need is
$$
 \begin{split}
 \mathbb E[\phi(a+Z)+\phi(b(U)-Z)]\ \ge\
 \phi(a)+\mathbb E_x\phi(b(x))\\
 \hspace{5mm} -\alpha\left[(4+\ln8)s+s\ln(1+a^2/s)\right].        \tag{3}
 \end{split}
$$
At $s=0$ take the last term as zero and equality holds. Otherwise divide both $a,b$ by $\sqrt s$. The extra log of the scale cancels because both expected sums of squares are $a^2+s$ before scaling. It suffices to treat $s=1$.

On $[-R,R]$ for $R>0$,
$$
             \phi(u+w)\ge\phi(u)+w\phi'(u)-(3+\ln R^2)w^2
$$
if both endpoints lie in that interval. Adding $(3+\ln R^2)u^2$ gives a convex function since $\phi''(u)=-6-2\ln u^2$ away from zero and $\phi'$ is continuous with $\phi'(0)=0$. This includes crossings and exact zeros.

For the inactive term use $R=|a|+1$ and (2). Its expected loss is at most $\alpha[3+\ln2+\ln(1+a^2)]$. For the active term take $R=|b(U)|+1$. Its expected loss is bounded by
$$
 \begin{aligned}
 \mathbb E[Z\phi'(b(U))+(3+2\ln(1+|b(U)|))Z^2]
 &=\alpha[2\mathbb E\phi(b)-2+3+2\mathbb E\ln(1+|b|)]\\
 &\le\alpha[1+2\ln2].
 \end{aligned}
$$
Here $b\phi'(b)=2\phi(b)-2b^2$, $\mathbb E\phi(b)\le0$ by Jensen and $\mathbb E|b|\le1$. This proves (3). Replacing either centered value by its original value or deleting the logarithm of the ratio generally fails. See the [failure record](FAILURES.md).

## 3. Paying the ratio term only once

When halving coordinate $j$, the expected new masses at $T,T+j$ are $p_T+\alpha p_{T+j},q p_{T+j}$ by (2) and the pair transformation. Thus the mean new label law deletes $j$ with probability $\alpha$ if present, leaving all other coordinates unchanged. This is an identity for averaged masses. It does not assert that the new entropy is the entropy of the averaged law.

Average (3) over $y$ and sum over $T$. For each $T$, log-sum or Jensen with weights proportional to $s(y)$ gives
$$
 \mathbb E_y s\ln(1+a^2/s)\le
 p_{T+j}\ln((p_{T+j}+p_T)/p_{T+j}).
$$
Points with $s=0$ can be omitted on the left. Adding the nonnegative term with mass $p_T$ and summing bounds the total by $H(A_j\mid A_{-j})$, with bits indicating membership. This gives
$$
 \mathbb E G_{\rm new}\ge G-\alpha[(4+\ln8)v_j+H(A_j\mid A_{-j})].
                                                                    \tag{4}
$$
Earlier halvings of different coordinates cause no difficulty in (4). Their alphabets can have other sizes.

Now halve every coordinate once in order $1,\ldots,r$ using independent choices. At step $j$ condition on the earlier choices. Bound the current conditional entropy in (4) by conditioning on just $A_{j+1},\ldots,A_r$. The average of the current law on the suffix starting at $j$ equals its original law by the deletion identity. Forgetting the earlier choices increases the corresponding conditional entropy on average, and the mean of the current $v_j$ is the initial $v_j$. Summing and using the chain rule **in reverse order**, the total conditional-entropy cost before multiplication by $\alpha$ is at most the initial $H(A)$. For the resulting sign $f'$ we have
$$
 \mathbb E G(f')\ge G(f)-\alpha[H(A)+(4+\ln8)V],
 \qquad \mathbb E V(f')=qV.                                      \tag{5}
$$
The inequality $P\le V\ln M$ follows from $f_A^2\le M^{|A|}p_A$ because $f_A$ depends only on $A$. Hence (5) yields
$$
 \mathbb E G(f')\ge qG(f)-\alpha(4+\ln8+\ln M)V .                 \tag{6}
$$
The $P$ term enters with a cost here. The [failure record](FAILURES.md) explains a proposed improvement that is not used.

## 4. Iteration and arbitrary masses

For uniform $M=2^k$ symbols per coordinate, $k=1$ gives the fair-bit comparison with $C_r$. If $G\le D V$ on uniform $M/2$ spaces then $\mathbb E G(f')\le D q V$ in (6). Thus on uniform $M$ spaces the constant is at most
$$
              D+\frac{4+\ln8+\ln M}{M-2}.
$$
No division by the influence of any random restriction is involved. Iteration proves (1) for equal dyadic alphabet sizes.

A finite dyadic law is realized by duplicating symbols in a uniform alphabet. A common denominator works across coordinates. All components pull back exactly because each coordinate expectation does, and consequently $G,p_A,V$ are unchanged. Approximate any other positive finite laws by positive dyadic ones. The components and their masses are continuous finite expressions and $\phi$ is continuous at zero, so the undivided inequality passes to the limit.

The exact-thinning identity used at each step has retention $q=(M-2)/(M-1)$. Across dyadic steps from $M$ down to 2 the total retention is $M/[2(M-1)]$ by cancellation. It differs from the independent sampling calculation in [BLOCKS](BLOCKS.md). Only the latter samples with replacement.
