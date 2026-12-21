# Edge cost of a partition by first matching subcube

Write $X$ for a uniform point of a nonempty set $A$ of the binary cube, $b=\log_2(1/\Pr(A))$, $m=|\partial A|/|A|$ and $D=m-b$. All costs here are in bits or counts. Given a point $x\in A$ let $W(x)$ be the set of directions with the other endpoint still in $A$. Such a direction is called free at $x$. Thus $\mathbb E|W(X)|=H(X)-D$.

## 1. A charge to information

Let $J$ be any finite-valued random message about $X$. For each $j$ let $F_j$ be a set of positions at which $X$ is determined conditional on $J=j$. The sets can depend on $j$. Then
$$
                \boxed{\quad\mathbb E|F_J\cap W(X)|
                              \le D+I(X;J) .\quad}                 \tag{1}
$$
The coefficient of the information term cannot be lowered, even for a uniform full cube and the message consisting of one input bit.

**Proof.** Reveal the bits of $X$ in any fixed order. For one bit condition on a prefix with positive probability, name the less likely value one, and put $p=\Pr(X_i=1)\le1/2$, $s=\Pr(i\in W(X))$. All the following one-bit calculations condition on this prefix. The free endpoints occur in pairs within the prefix with equal probabilities. Thus $s\le2p$ and the probability of being free with value zero is $s/2$.

Let $I_i$ denote the information of $J$ about this bit under the conditional law. For $p>0$ it is at least the expected value of
$$
           \mathbf1_{\{i\in F_J\}}[-\log_2\Pr(X_i)]
$$
where the probability in brackets is evaluated at the actual bit under the prefix law. Indeed each indicated conditional law given $J$ is a point mass and the other divergences are nonnegative. A minority endpoint therefore pays at least one bit if selected. A selected majority endpoint pays $-\log_2(1-p)$. The unpaid part on free endpoints is bounded by
$$
 \begin{split}
 \Pr(i\in F_J\cap W(X))-I_i
 &\le p[1+\log_2(1-p)]\le h_2(p)-2p\le h_2(p)-s .
 \end{split}
$$
The middle inequality follows by adding $-p\log_2(p(1-p))\ge 2p$ and $-(1-p)\log_2(1-p)\ge p$, the latter by concavity between $0$ and $1/2$. At $p=0$ no endpoint is free. Average over prefixes and sum, using the entropy and information chain rules. This yields (1).

## 2. Internal cut edges

Suppose an ordered list of coordinate subcubes covers $A$ and $J$ is the first index whose subcube contains $X$. Discard unused indices, retaining the order. Let $B_j$ be the resulting disjoint pieces and take the defining sets $F_j$ of fixed coordinates. For $c$ the number of undirected edges of $A$ between distinct pieces,
$$
                         c/|A|\le D+H(J).                          \tag{2}
$$
In fact each cut edge has an earlier endpoint whose pattern fails at the later one. The differing bit is fixed in that earlier pattern, so each such edge has at least one counted incidence in (1). There is no issue of duplicate charging because an endpoint and direction identify the edge. The first-match hypothesis matters. An arbitrary parity partition of the full $n$-cube has $D=0$, $H(J)=1$ and $c/|A|=n/2$, violating (2) for $n>2$.

The code in [PATTERNS](PATTERNS.md) is a first-match list. For the small-deficit case place the chosen subcube first and follow with the list for the complement inside $A$. Unused entries can be dropped since $A$ is finite. This property would not follow from stopping on an input-dependent admissibility test beyond subcube membership.

## 3. Costs in the projected pieces

Take that code, with $H(J)+\mathbb E|k_J-b|\le93D$, $k_j=|F_j|$. Drop the $k_j$ prescribed coordinates from each piece and call the resulting set $A_j'$ on the remaining cube. Put $b_j',m_j',D_j'$ for its parameters. With $p_j=\Pr(J=j)$,
$$
 \begin{split}
 b'_j&=b+\log_2(1/p_j)-k_j,\qquad D_j'=m_j'-b_j',\\
 \mathbb E m_J'&=m+2c/|A|-\mathbb E k_J,\qquad
 \mathbb E D_J'=D+2c/|A|-H(J).
 \end{split}                                                       \tag{3}
$$
Indeed each original boundary edge contributes once to the sum of the boundaries of the pieces in the full cube. Each internal cut edge adds two. Dropping the fixed coordinates then subtracts $k_j$ missing neighbors per vertex of piece $j$. These counts concern indicator sets. For a Boolean sign, internal edges of a sign class contribute zero and each sign change counts at both endpoints in the flip probabilities.

After dropping the prescribed positions we obtain
$$
     \mathbb E b_J'\le93D,\quad
     \mathbb E D_J'\le 3D+H(J)\le96D,\quad
     \mathbb E m_J'\le189D .                                       \tag{4}
$$
Thus the mixture of the actual remaining piece spectra has expected degree at most $189D/2$. The distinct [interference-preserving coupling](RESIDUAL.md) has expected remaining degree at most $252D$ with the same piece probabilities. Both conclusions are available for the very same partition.

## 4. Limit of this step

There is no demonstrated contraction in (3). For instance on the full cube split by one bit we have $c/|A|=1/2$ and $H(J)=1$. On a cube with one point deleted, choose the singleton patterns in any order. If $n=3$, this gives $2c/|A|=18/7<\log_2 7=H(J)$, but it spends a large number of bits on the index. For an increase in deficit, on the full three-cube take the pattern $000$ and then the entire cube. Here $2c/|A|=3/4>h_2(1/8)=H(J)$. The latter is an example for first-match lists in general, outside the budget of (1) of [RESIDUAL](RESIDUAL.md) when $D=0$. A positive-deficit example within that budget is obtained by taking its Cartesian product with the two-bit three-point set and ignoring the extra bits in the patterns. The information and cut per point are unchanged, the ambient $b$ and $D$ become $\log_2(4/3)$ and $2/3-\log_2(4/3)$, and the budget holds with slack. The average piece deficit increases by exactly $3/4-h_2(1/8)$. This refutes automatic contraction even for lists satisfying the size and information budget. Nor does an entropy estimate for the actual piece spectra hold automatically after the change of conditional laws in [RESIDUAL](RESIDUAL.md).
