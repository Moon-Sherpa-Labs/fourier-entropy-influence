# Equality and stability for the mixed-square bound

Use the definitions of [SQUARES](SQUARES.md), in bits. Write $\epsilon=B-E(f)\ge0$. A matching $M$ of row and column directions consists of pairs $(i,j)$ with no endpoint repeated. Set
$$
 W_M(x,y)=(-1)^{\sum_{(i,j)\in M}x_i y_j}.
$$
**Claim.** There is a matching $M$ such that
$$
 \begin{split}
   \sum_{ij}|b_{ij}-\mathbf1_{\{(i,j)\in M\}}| &= B(f W_M)\le26\epsilon,\\
   \big||M|-B(f)\big|&\le26\epsilon,\qquad
   \big||M|-E(f)\big|\le27\epsilon .
 \end{split}                                                       \tag{1}
$$
There are signs $r(x),s(y)$ with
$$
       \Pr[f(x,y)\ne r(x)s(y) W_M(x,y)]\le \tfrac{13}2\epsilon .     \tag{2}
$$
In particular equality $E(f)=B$ holds exactly for these products up to row and column signs. In (2) the right side is informative only at small **absolute** gap. The first line of (1) also measures error relative to $B$ when the gap is small compared with $B$.

## 1. A scalar estimate

For a sign $u$ with negative probability $p$ and flip influences $v_j$ put $I_u=\sum_j v_j$ and $h=h_2(p)$. We use
$$
                    \sum_j v_j(1-v_j)\le6(I_u-h).                  \tag{3}
$$
Negate the sign if necessary so that $0\le p\le1/2$. The case $p=0$ is immediate. The edge bound $I_u\ge2p\log_2(1/p)$ follows directly by taking a uniform point in the negative set. The conditional entropy of any one bit given all the others is one on internal fibers and zero on boundary fibers. The sum of these conditional entropies is $n-I_u/(2p)$ because each undirected boundary edge has exactly one endpoint in the set. The sum is at most the joint entropy $n+\log_2 p$ by the chain rule. This proves the edge bound independently of any search.

If $p\le1/5$, then $h\le p(\log_2(1/p)+1/\ln2)\le(5/6) I_u$ since $\ln5>3/2$. For instance $e<11/4$ follows by summing its series through order three and bounding the tail by a geometric series, and $(11/4)^3<25$. This proves (3) on that range.

On $[1/5,1/2]$ the function $2p\log_2(1/p)-h$ is concave by its second derivative. It vanishes at $1/2$ and at $1/5$ equals $(8-3\log_2 5)/5>1/5$ since $5^3<2^7$. Thus it is at least $(1-2p)/3$. Write $m=1-2p\le3/5$. Then $m^2\le(9/5)(I_u-h)$. Let $a_j=\widehat u(\{j\})$. The half-difference formula gives $|a_j|\le v_j$. By Parseval,
$$
 \sum_j v_j(1-v_j)\le I_u-\sum_j a_j^2
     \le 2(I_u-\operatorname{Var} u)
     \le 2[(I_u-h)+m^2]\le6(I_u-h).
$$
The middle inequality is coefficientwise on levels $k\ge2$ since $k\le 2(k-1)$. This includes all ties and one-bit signs.

## 2. The two sides force nearly fixed pairings

For each $(i,j)$, the variance of the mixed-square indicator $Z_{ij}$ is at most
$\mathbb E_x\operatorname{Var}_y Z_{ij}+\mathbb E_y\operatorname{Var}_x Z_{ij}$. This follows from the variance formula and Jensen, or by counting every nonconstant Walsh coefficient at least once. For fixed $x,i$, the quantities $\mathbb E_y Z_{ij}$ are exactly the directional influences of the sign $f(x,y)f(x+e_i,y)$ on $y$. Apply (3) and sum, then do the same on the other side. Equation (3) of SQUARES gives
$$
 \begin{aligned}
 \sum_{ij} b_{ij}(1-b_{ij})
 &\le 6\left[B-\sum_i\mathbb E_x h_2(p_i(x))\right]
       +6\left[B-\sum_j\mathbb E_y h_2(q_j(y))\right]\\
 &\le 12\epsilon .
 \end{aligned}                                                     \tag{4}
$$
Also
$$
      \sum_i(\sum_j b_{ij}-1)_+\le\epsilon,\qquad
      \sum_j(\sum_i b_{ij}-1)_+\le\epsilon .                       \tag{5}
$$
For example $\mathbb E_x h_2(p_i(x))$ is at most one and at most $\sum_j b_{ij}$ separately. Thus the excess in each row is at most the corresponding entropy deficit. The column statement follows by transposing.

## 3. Rounding to a matching

Reduce nonnegative entries in each row until its sum is at most one, removing exactly the excess if present. Then do so in each column. Column sums could only have decreased in the first operation. By (5) the result $A$ has entries $0\le A_{ij}\le b_{ij}$ with total decrease at most $2\epsilon$.

Any such matrix with row and column sums at most one can be rounded to a matching without decreasing the linear objective $\sum_{ij}(2 b_{ij}-1)A_{ij}$. For completeness take the bipartite graph of strictly fractional entries. If it has a cycle, alternate plus and minus perturbations around a simple cycle. Choose the sign of the perturbation that does not decrease the objective. If there is no cycle, take a path between leaves of a component containing at least one edge, using alternating changes along it. Each leaf has just one nonzero entry because an integral one would exhaust its capacity. Interior vertices have unchanged sums. In both cases increase the step until an entry reaches zero or one. At least one fractional entry is lost, and the procedure terminates at a zero-one matrix. This also works when an entire side is empty.

For the resulting matching, (4) yields
$$
 \begin{aligned}
 \sum_{ij}|b_{ij}-\mathbf1_{\{(i,j)\in M\}}|
 &=\sum_{ij} b_{ij}-\sum_{(i,j)\in M}(2b_{ij}-1)\\
 &\le\sum_{ij}[b_{ij}-(2b_{ij}-1)A_{ij}]\\
 &\le 2\sum_{ij} b_{ij}(1-b_{ij})+\sum_{ij}(b_{ij}-A_{ij})
 \le26\epsilon .
 \end{aligned}
$$
Multiplying by $W_M$ reverses the parity of exactly the square types in $M$. Thus the first line of (1) holds. The cardinality comparisons follow from the triangle inequality.

## 4. Recovering the row and column signs

For any sign $h$ take independent uniform $x,x',y,y'$. The product of its four values on the rectangle they specify is the product of elementary mixed squares along a coordinate path from $x$ to $x'$ and one from $y$ to $y'$. Use fixed coordinate orders, flipping only unequal bits. Interior edge factors cancel. A given pair of directions appears with probability $1/4$ and, conditional on appearing, its square has the uniform distribution among parallel faces. Thus the probability of a negative rectangle is at most $B(h)/4$ by the union bound. Choose $x',y'$ with conditional probability at most this mean and set
$r(x)=h(x,y')$, $s(y)=h(x',y)h(x',y')$. For $h=fW_M$ this proves (2).

If the gap is zero, the probability in (2) is zero, hence the two signs agree everywhere on the finite cube. Conversely a matched bilinear phase has exactly $|M|$ odd square types, and the normalized matrix has $2^{|M|}$ equal nonzero singular values by orthogonality on the matched coordinates. Each squared value is $2^{-|M|}$. Separate row and column signs leave the square products and singular values unchanged. This proves both directions including the rank-one case.

The estimate concerns proximity to equality in the mixed-square bound. A high ratio $H(g)/I(g)$ need not force proximity to this equality for the lift $f(x,y)=g(x+y)$. The following [application to translates](TRANSLATES.md) makes the loss more explicit.
