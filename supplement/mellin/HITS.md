# A sufficient condition using the probability of hitting a set

Use natural logs, $h$ for binary entropy and $L=\ln2$. Let $S$ be **any** random subset of a finite coordinate set. Write
$$
  \mu_i=\Pr(i\in S),\quad I=\sum_i\mu_i,\quad
  V(A)=\Pr(S\cap A\ne\emptyset),\quad v=\Pr(S\ne\emptyset).
$$
Suppose $b_i\ge\mu_i$ are finite, $B=\sum b_i$, and $K\ge1$ satisfies
$$
        V(A)\le K\Big(\sum_{i\in A} b_i^2\Big)^{1/2}
                            \qquad\text{for every }A.                \tag{1}
$$
Then
$$
 \boxed{\displaystyle H(S)\le h(v)+[4+\ln9+3\ln K]B .}            \tag{2}
$$
For the squared Walsh law of a sign on fair bits, $h(v)\le2L I$, so in this case
$$
            H(S)\le [4+\ln36+3\ln K]B.                             \tag{3}
$$
In particular even a large multiplicative loss in (1) costs only its logarithm in (2). The requirement for all $A$ matters. The proof uses just some tails and the average of random subsets inside groups. These give weaker sufficient hypotheses as spelled out below.

## 1. Describing the groups touched

Remove coordinates with $b_i=0$, which are absent almost surely. When $B=0$ the result holds directly. Group the others by the dyadic intervals $[a,2a)$, $a$ a power of two. List the nonempty groups as $B_1,\ldots,B_r$ in decreasing order of their left endpoints $a_j$. Let
$$
 d_j=|S\cap B_j|,\quad d=|S|,\quad
 R=\max(\{j:d_j>0\}\cup\{0\}),\quad U_j=\bigcup_{l\ge j}B_l.
$$
The last occupied rank satisfies
$$
 \mathbb E R=\sum_j V(U_j)\le K\sum_j\sum_{i\in U_j}
                   \frac{b_i^2}{\|b_{U_j}\|_2}
                         \le 3KB.                                 \tag{4}
$$
In fact, for $i\in B_l$ divide its charge by $K b_i$. The summand for $j=l$ is at most one. For $j<l$ use $\|b_{U_j}\|_2\ge a_j\ge2^{l-j}a_l$ and $b_i<2a_l$. The sum of these earlier charges is at most two. Skipped scales only improve the bound.

On the nonempty event, list each group index $j$ exactly $d_j$ times, in nondecreasing order. Specify the positive length $d$ with probabilities $2^{-d}$. Specify each successive difference starting at zero by probabilities $(1-z)z^u$ for $u\ge0$, where $0<z<1$. Their sum as integers is $R$. Finally, independently within each group choose a uniform subset of the given size. Invalid lists can be discarded, so the assigned masses
$$
            2^{-d}(1-z)^d z^R\prod_j\binom{|B_j|}{d_j}^{-1}
$$
sum to at most one on nonempty labels. Relative entropy against this normalized reference law, with the nonempty flag handled separately, gives
$$
 H(S)\le h(v)+ I\ln\frac{2}{1-z}+\mathbb E R\ln(1/z)
                  +\sum_j\mathbb E\ln\binom{|B_j|}{d_j}.            \tag{5}
$$
The case $v=0$ is immediate. Take $z=3K/(1+3K)$ and use (4), $\ln(1+x)\le x$ and $I\le B$. The two terms after $h(v)$ cost at most $[1+\ln(8K)]B$.

## 2. Choosing positions in a group

Fix a group of size $m\ge1$, write $D$ for its random count, $b_*$ for the sum of its budgets, and retain each of its coordinates independently with probability $t$ to get a random set $A_t$ independent of $S$. Put $c=3K/(2\sqrt2)\ge1$. Then
$$
 \mathbb E[1-(1-t)^D]=\mathbb E_{A_t}V(A_t)
             \le b_*\min\{t,c\sqrt{t/m}\}.                         \tag{6}
$$
For the first bound use the union bound. For the second use (1), concavity of square root, and
$\sum b_i^2\le9b_*^2/(8m)$ inside this group. Indeed, $(b_i-a)(2a-b_i)\ge0$ gives a mean square at most $3au-2a^2$ with $u=b_*/m$, and $9u^2/8-3au+2a^2=(3u-4a)^2/8$.

For every integer $0\le k\le m$, with zero contribution at $k=0$,
$$
        k\ln(m/k)\le\int_{1/m}^1
                       [1-(1-t)^k]\,\frac{dt}{t^2}.               \tag{7}
$$
For $k>0$ integrate the two-term inclusion-exclusion lower bound $kt-\binom k2t^2$ up to $1/k$. This gives $k\ln(m/k)-(k-1)(1-k/m)/2$. The remaining interval contributes at least $(k-1)/2$ since $1-(1-1/k)^k\ge1-e^{-1}>1/2$. This includes $k=1$ and $k=m$.

By (6) and (7), changing variables to $s=mt$,
$$
  \mathbb E[D\ln(m/D)]
  \le b_*\int_1^\infty \min\{s,c\sqrt s\}\,\frac{ds}{s^2}
  =(2+2\ln c)b_* .
$$
The integral splits at $s=c^2$. Using $\ln\binom mk\le k+k\ln(m/k)$ (from $\ln k!\ge k\ln k-k$), the position term in (5) costs at most $[3+2\ln c]B$. Adding the two costs proves (2). In particular (4) and (6) alone suffice in place of (1).

## 3. The nonempty flag for signs

In sign coordinates $X_i\in\{-1,1\}$ independent uniform, $\widehat f(S)=\mathbb E f(X)\prod_{i\in S}X_i$. For a sign $f$, the masses $\widehat f(S)^2$ sum to one, $\mu_i$ is the probability of a change under flipping coordinate $i$ by the half-difference identity, and $v=\operatorname{Var}f$. Thus $I\ge v$. A changing undirected edge contributes twice to the ordered count and an internal edge contributes zero.

Here is the [flag estimate](../sampling/ENVELOPE.md) directly. Write $p\le1/2$ for the minority density. Omit constants. For $p\ge1/4$ use $v\ge3/4$ and $h(v)\le L$. Otherwise $3p\le v=4p(1-p)\le4p$, so $h(v)\le v\ln(e/v)\le4p\ln(1/p)$. For $X$ uniform on the minority set, $nL+\ln p=H(X)\ge\sum_i H(X_i\mid X_{-i})$. The conditional law on a nonempty fiber is either fair or deterministic. The sum is $(n-I/(2p))L$ by counting boundary edges once from inside. Thus $h(v)\le2LI$, proving (3). The flag for an arbitrary law cannot be dropped, as a rare singleton on just one coordinate shows.
