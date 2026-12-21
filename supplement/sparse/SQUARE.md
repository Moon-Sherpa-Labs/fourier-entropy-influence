# Grouping the signed terms of the ordinary polynomial square

Take a Boolean sign with real Walsh polynomial $P$, $p_s=a_s^2$, $\mu_i=\Pr(i\in S)$, $I=\sum_i\mu_i$, $H$ in nats. The ordinary square retains exponents two even though $P(X)^2=1$ on the input cube. Write $z_D=\prod_{j\in D}z_j$ and $z^{\oplus i}$ for a change of sign in position $i$. Set
$$
             Q_i(z)=\tfrac12[P(z)^2-P(z^{\oplus i})^2].
$$
It has exactly the terms of the square with odd exponent at $i$.

## 1. A sufficient condition using signed groups

For each $i$ separately choose a finite identity of ordinary polynomials
$$
          Q_i(z)=\sum_\ell c_{i\ell}\,z_{D_{i\ell}}R_{i\ell}(z),
                  \qquad i\in D_{i\ell}.                           \tag{1}
$$
Each $R$ must be independent of the variables of its displayed $D$, have individual degrees at most two, be nonnegative on **all real inputs**, and have mean one on uniform fair signs. Examples are $z_B^2$ for $B$ disjoint from $D$, or the square of a normalized polynomial on the other variables. Use no terms at $Q_i=0$. For $\rho=4/5$, $A(d)=(1-\rho^d)/(d(1-\rho))$, put
$$
    B_{ir}=\sum_\ell |c_{i\ell}|\, A(|D_{i\ell}|)\rho^{r|D_{i\ell}|},
       \qquad r=0,1,\ldots .
$$
Then
$$
 \boxed{\qquad H\le 2\ln2\sum_i\sum_{r\ge0}\min(4\mu_i,B_{ir})
             \le 10\ln2\sum_{i,\ell}|c_{i\ell}|/|D_{i\ell}| .\qquad}       \tag{2}
$$
For example, for any nonnegative integer costs $k_i$ the first right side is at most
$$
  2\ln2\left[4\sum_i k_i\mu_i+
         5\sum_{i,\ell}|c_{i\ell}|\,\rho^{k_i|D_{i\ell}|}/|D_{i\ell}|\right].
                                                                    \tag{3}
$$
Both inequalities allow choosing a different expansion (1) on each cycle before applying the first upper bound, provided the geometric summation in the second bound or (3) uses a fixed expansion on the part summed. In particular (3) gives a dimension-free bound when both sums in brackets are controlled by a fixed multiple of $I$.

For the proof, use the binary experiment of [BINARY](BINARY.md) in independent uniformly random permutations of the sites, one whole permutation per cycle. First fix the permutations. At any step testing $i$ write the real posterior table $F(x)=a+b$ with $a$ omitting the site and $b$ including it. In the notation of BINARY, $w d^2=4a^2b^2/(a^2+b^2)\le4b^2$. Thus $\langle d^2\rangle$ at this step is at most $4\mu_i$ by averaging the posterior probabilities. Also $w|d|=|2ab|$.

Suppose $n_j$ reports have already been made at site $j$. Under the reference measure where each past report came from an **absent** bit, let $L_j$ be the likelihood ratio of the reports there under presence versus absence. The $L_j$ are independent, $\mathbb E L_j=1$, $\mathbb E\sqrt{L_j}=\rho^{n_j}$ by the one-report calculation $\sqrt{(1/5)(4/5)}+\sqrt{(4/5)(1/5)}=4/5$. With independent fair $X$, put $Z_j=X_j\sqrt{L_j}$. The posterior polynomial has the same values as $P(Z)$ divided by its conditional spatial norm. The square of that norm is the density of past reports relative to the reference measure. The normalization thus cancels from $\langle |d|\rangle$, giving
$$
     \langle d^2\rangle\le\langle |d|\rangle
        =\mathbb E |Q_i(Z)|\le
                  \sum_\ell |c_{i\ell}|\rho^{\sum_{j\in D_{i\ell}} n_j}.
$$
Indeed the mean of $R(Z)$ is one by independence and agreement of the moments of orders zero, one and two with the fair signs. Nonnegativity and independence of the variables in $D$ give the last step. On cycle $r$ counting from zero the sum of $n_j$ on a fixed $D$ containing $i$ is $r|D|$ plus a uniform integer between zero and $|D|-1$ by the position of $i$ among those sites. Average the two bounds individually and take their minimum. BINARY §3 and nonnegative summation give (2). Splitting at $k_i$ proves (3).

If $P$ is multiplied by a normalized sign on disjoint variables, an expansion for each existing site transfers by multiplying every $R$ by the other square. Thus costs add for products by using both sets of expansions. No interaction between disjoint factors has to be paid.

## 2. A directly computable version

In the full ordinary square the coefficient at $z_D z_B^2$ for disjoint $D,B$ is
$$
           c_D(B)=\sum_{U\subseteq D}
                     a_{B\cup U}a_{B\cup(D\setminus U)} .
$$
Use (1) with the monomials for $D$ containing the given site. In (3) with all $k_i=k$ this gives
$$
            H\le 8(\ln2)k I+10(\ln2)
                      \sum_{D\ne\emptyset}\rho^{k|D|}\sum_B |c_D(B)|.
                                                                    \tag{4}
$$
The coefficients are added **with their signs** at each fixed $D,B$ before taking absolute values. For every nonempty $D$ the further sum $\sum_B c_D(B)$ vanishes by $P^2=1$ on signs. With unequal observed radii that last cancellation can fail. In a square with one negative input at all plus, $a=(1,-1,-1,-1)/2$, $c_{\{1,2\}}(\emptyset)=0$ although all four summands have nonzero magnitude. Each singleton has two coefficients of opposite signs and absolute value $1/2$. For $m$ disjoint copies the sum in (4) is $(1+2\rho^k)^m-1$ by multiplication, which grows exponentially at any fixed $k$. Using the grouped expansions from §1 instead gives total untruncated sum $\sum |c_{i\ell}|/|D_{i\ell}|=2m=2I$.

## 3. An obstruction even to optimizing the groups

For **every** permitted expansion, including ones depending on the cycle, one has
$$
 B_{ir}\ge 2\rho^r\sum_{B:\,i\notin B}|a_B a_{B+i}|.                \tag{5}
$$
Indeed only $D_{i\ell}=\{i\}$ can contribute to the monomials with precisely one odd exponent. All coefficients of the even monomials in any allowed $R$ are nonnegative and sum to one. To see this, average over independent input signs with absolute values $\sqrt{x_j}$ to get a polynomial separately affine in the nonnegative $x_j$, nonnegative throughout the orthant. Set coordinates outside a specified $B$ to zero and coordinates in $B$ equal to $t$. The leading coefficient at $t^{|B|}$ must be nonnegative, including the constant case. Evaluation at all ones gives the sum. Now apply the triangle inequality to the singleton coefficients $2a_Ba_{B+i}$ to obtain (5).

In fact the costs in (2) divided by $I$ can grow without bound on **balanced monotone signs**, even with the minimum at every step. Take the [four-bit gate and its disjoint iterates](../neighbors/GATE.md) of depth $l$. For each leaf $i$ with path positions $j_1,\ldots,j_l$ we have
$$
 \frac{\sum_B |a_B a_{B+i}|}{\mu_i}=\sum_{s=1}^l b_{j_s},\qquad
             (b_1,b_2,b_3,b_4)=(1/2,1,1/2,1) .                    \tag{6}
$$
The sum is over $B$ omitting $i$. To verify (6), sample a label conditional on containing that leaf and delete the leaf. The expectation of the absolute coefficient ratio after deletion is the left side, omitting zero-mass starting labels. At a gate on the path the label of occupied children $U$ has law $p_U/\mu_j(g)$ on sets containing the specified child $j$. These choices are independent along the path by balance and disjointness, as seen by multiplying the child coefficients. If $U=\{j\}$ the deletion propagates with multiplier $1/|\widehat g(j)|$ and probability $|\widehat g(j)|^2/\mu_j(g)$, whose product is one since $|\widehat g(j)|=\mu_j(g)$. Otherwise the expected contribution including the stopping probability is
$\sum_{U\ni j}|\widehat g(U)\widehat g(U-j)|/\mu_j(g)=b_j$ by the gate table and zero mean. Propagating beyond the root contributes zero. Iteration proves (6).

Thus $B_{ir}\ge l\rho^r\mu_i$ for every site. For $l\ge4$ the minimum in (2) equals $4\mu_i$ at least through cycle $\lfloor\ln(l/4)/\ln(5/4)\rfloor$, while $H=6(\ln2)(I-1)$ on this family. The per-cycle cost bound loses an unbounded factor even for the best grouping allowed here. This disproves its use as a universal estimate. It leaves open a bound that keeps the input-dependent denominator in $wd^2$ and the cancellations among fractions of different sizes in the posterior.
