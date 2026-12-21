# A tail bound along a path of independent inputs

This gives a sufficient condition for [TAIL (3)](TAIL.md) which does not accumulate a loss with the depth. Independence is required **between successive new blocks**. No assumption of unbiased intermediate signs is made.

## 1. Path and test

Fix a relevant fair input bit $i$. Start with $G_0=X_i$ and suppose the sign has a presentation
$$
       G_j=H_j(G_{j-1},Y_j),\quad j=1,\ldots,d,\qquad f=G_d
$$
on disjoint blocks $X_i,Y_1,\ldots,Y_d$ of fair bits. Unused coordinates may be suppressed. Each $H_j$ is any sign of its arguments. The presentation may depend on $i$. Write
$$
 D_j(y)=\tfrac12[H_j(1,y)-H_j(-1,y)],\quad
 B_j(y)=\tfrac12[H_j(1,y)+H_j(-1,y)],\quad
 A_j=B_j+(\mathbb E G_{j-1})D_j.
$$
Thus $B_j,D_j$ are ternary with disjoint supports and $\mathbb E A_j=\mathbb E G_j$. Put $\pi_j=\mathbb E D_j^2$, $r_j=|\mathbb E D_j|\le\pi_j$. Every $\pi_j>0$ since $\mu_i=\prod_j\pi_j$ by the flip rule. Use Walsh coefficients $a_T=\widehat A_j(T)$, $b_T=\widehat D_j(T)$ on the new block. For each step define
$$
  W_j=\sup_{s\ge1}\frac{s}{\pi_j}
          \sum_{T\ne\emptyset:\ |a_T|>s|b_T|}b_T^2,\qquad
  L_j=\frac1{\pi_j}\sum_{T\ne\emptyset}|a_Tb_T|.
$$
Then $W_j\le L_j$. For $t\ge1$ the conditional ratio in TAIL satisfies
$$
       \boxed{\displaystyle t\Pr(Z>t\mid i)\le 5+\max_j W_j.}       \tag{1}
$$
The maximum may be taken zero along an empty path. In fact only one step's $W_j$ is used at each $t$.

## 2. Exact sampling

On a label containing $i$, the coefficient of $f$ is the product of $b_{T_j}$ over the path since $G_j=A_j+(G_{j-1}-\mathbb E G_{j-1})D_j$. Thus conditioned on $i$, draw independent $T_j$ from the laws $b_{T_j}^2/\pi_j$. Empty occurs with probability $\alpha_j=r_j^2/\pi_j\le r_j$. Write $P_j=\prod_{l\le j}\alpha_l$ and $R_j=\prod_{l\le j}r_l$, with both initial products one. If $T_j$ is the first nonempty label along the path, deleting $i$ replaces the prefix of the coefficient by $a_{T_j}$ and leaves the later factors unchanged, giving
$$
          Z=\frac{|a_{T_j}|}{R_{j-1}|b_{T_j}|}.
$$
All histories with a zero denominator have probability zero. If all labels are empty the ratio is $|\mathbb E f|/R_d$ on that event.

For each step the nonempty coefficients satisfy
$$
       \sum_{T\ne\emptyset} a_T^2\le 4(1-r_j).                     \tag{2}
$$
Indeed, writing $x=\mathbb E G_{j-1}$ and taking $\sigma$ as the sign of $\mathbb E D_j$ (either at zero), the variance of $A_j$ is at most $\mathbb E(A_j-x\sigma)^2$. On the complement of the pivot event the cost is at most $4(1-\pi_j)$ and on the event it is at most $4\Pr(D_j=-\sigma)=2(\pi_j-r_j)$. This proves (2).

## 3. Summing before and after the crossing

Let $j_*$ be the first step at which $tR_j<1$, if it exists. At any earlier step with $tR_j\ge1$ the contribution to $t\Pr(Z>t\mid i)$ from a first nonempty label there is at most
$$
  \frac{tP_{j-1}}{\pi_j(tR_{j-1})^2}\sum_{T\ne\emptyset}a_T^2
       \le4\left(\frac1{tR_j}-\frac1{tR_{j-1}}\right)
$$
by $P_{j-1}\le R_{j-1}$, $\pi_j\ge r_j$ and (2). The sum is at most four. If the threshold is never crossed the terminal all-empty event cannot have $Z>t$. At the crossing itself, $s=tR_{j_*-1}\ge1$ and the contribution is at most $(P_{j_*-1}/R_{j_*-1})W_{j_*}$. The total for all later events including the terminal case is at most $tP_{j_*}\le tR_{j_*}<1$. This proves (1) including a step with $r_j=0$. No summation of separate first-moment estimates over an unbounded path is involved.

## 4. Examples with uniform constants

* If $\sum_T |\widehat B_j(T)|\le L$ at each step, then $L_j\le1+L$. Indeed $|b_T|\le\pi_j$ by the mean absolute derivative and $\sum b_T^2=\pi_j$. This permits large new blocks and arbitrary dependence inside them. If $B_j$ depends on at most $k$ parity queries, its Walsh support has size at most $2^k$ by expansion and $L\le2^{k/2}$ by Parseval.
* Suppose $H_j$ depends on the new block through at most $k-1$ independent signs on disjoint subblocks. Omit constant signs. In their product basis let $\phi_l=(X_l-x_l)/\sqrt{1-x_l^2}$ be the standardized output in subblock $l$. For $T$ a set of subblocks let $\phi_T=\prod_{l\in T}\phi_l$. The sum of absolute products of the two fair-input coefficient vectors at fixed nonempty **occupied** subblocks $T$ is exactly $|\mathbb E A_j\phi_T|\,|\mathbb E D_j\phi_T|$. This follows by expanding the centered standardized signs on their fair inputs, since each has zero constant term and unit squared norm. Thus
$$
       L_j\le\sum_{T\ne\emptyset}\mathbb E|\phi_T|\ \|\phi_T\|_\infty
                       \le3^{k-1}-1 ,
$$
  because $|A_j|\le1$, $\mathbb E|D_j|=\pi_j$ and $\mathbb E|\phi_l|\|\phi_l\|_\infty=1+|x_l|\le2$. This proves the weak tail estimate with $K=4+3^{k-1}$ on all formulas with at most $k$ children per gate and no repeated input. Constants may be substituted. Restriction preserves this class, so [TAIL (3)](TAIL.md) applies at arbitrary depth.
* At a binary gate with just one sibling, there is a simpler estimate independent of its bias. The nonempty-label ratio there is either zero or at most two. Indeed both $A_j$ and $D_j$ on the sibling are affine. If the two values of $D_j$ coincide there is no stop. Otherwise the difference of the two values has magnitude at least one and that of the values of $A_j$ has magnitude at most two. Hence along an entirely binary path $Z\le2/R_{j-1}$ at each possible stop. For $t\ge2$, such a stop yielding $Z>t$ must have $R_{j-1}<2/t$. The probability of reaching the first such prefix, including a possible terminal event, is at most $2/t$. For $1\le t<2$ use the trivial bound one.

## 5. A single-coordinate obstruction

No version of (1) with an absolute constant for every coordinate of an arbitrary sign can hold. For even $k$ take $Y$ uniform on $k$ bits and $N=2^k$. Let $q(y)=(-1)^{\sum_{\ell=1}^{k/2}y_{2\ell-1}y_{2\ell}}$ in zero-one coordinates. It has all Walsh magnitudes $1/\sqrt N$ by multiplying the two-bit tables. Define $H(x,y)$ to be $x$ at $y=0$ and $q(y)$ otherwise. Along the distinguished direction $\pi=1/N$, $D=\mathbf1_{\{0\}}$, $A=q-\mathbf1_{\{0\}}$. All labels of $D$ have magnitude $1/N$ and every ratio in TAIL given that direction is at least $\sqrt N-1$. This refutes a uniform per-coordinate tail even with an arbitrarily small positive decay exponent. It does not refute an estimate averaged over directions. The other bits contribute order $k$ to the influence, since changing the gate on a fraction at most $1/N$ of inputs changes any directional influence by at most $2/N$ and each bit of $q$ has influence $1/2$.
