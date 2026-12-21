# Uniform control through a tree of independent inputs

**Written proof for review.** Use expectation-normalized Walsh coefficients on fair sign inputs. Write $p_S=\widehat f(S)^2$, $d=|S|$, $V=1-(\mathbb E f)^2$, and $I=\sum d p_S$ as in [the flip normalization](../extremal/NORMALIZATION.md). Logs in this directory are natural except where indicated. All sums with negative powers of probabilities omit zero probabilities.

Consider finite formulas with independent fair leaves. Every input coordinate occurs at most once. Each internal gate is an arbitrary Boolean sign of at most $k$ child signs. Internal means can be arbitrarily biased. Fixed signs may be used. The number of levels, balance, tree shape and number of leaves are unrestricted. The disjointness of child inputs is essential.

## 1. Results

For each fixed $k\ge2$ there is an explicit constant $C_k$ **at most polynomial in $k$** such that every such formula satisfies
$$
 \boxed{\displaystyle
       \sum_{S\ne\emptyset} d p_S^{\,1-1/(2d)}\le C_k I.}             \tag{1}
$$
This is the full degree weight at the parameter one half. For arbitrary signs the corresponding bound is false, as [odd majority shows](../selection/ENDPOINT.md). That example uses unbounded arity. In the present class (1) gives $H(f)\le 2\ln(C_k) I/\ln2$ in bits. To see this, apply Jensen under the probabilities $d p_S/I$ and handle the missing empty label by taking independent products and dividing by their number. These products remain in the class using binary multiplication. The omitted single-label entropy is at most $1/e$ in nats, independent of the number of copies. Constants are immediate.

We will prove the stronger estimate with an exponential weight, for explicit $1<s<2$ and $0<z<1$,
$$
 F(f)=\sum_{d>0}p_S^{s/2}z^{d-1}\le V,\qquad
 G(f)=\sum_{d>0} d p_S^{s/2}z^{d-1}\le I.                           \tag{2}
$$
One choice is
$$
                 s=2-\frac{1}{16384\ln(64k)},\qquad z=1/64.
$$
The separate [binary analysis](BINARY.md) gives substantially stronger values, a sharp threshold for existence of a positive $z$ in (2) at fixed $s$, and a counterexample at the threshold. The cost of repeatedly using a worst-case split factor in [the earlier argument](../selection/SPLIT.md) is absent here. Instead the argument uses independence of sibling subtrees. The same constant (1) has not been established for arbitrarily overlapping inputs.

## 2. A gate test

Let a gate $g$ be evaluated at independent child outputs with means $x_i$, variances $v_i=1-x_i^2>0$. Substitute constants and remove deterministic inputs first. For each subset $U$ of the gate inputs write $v_U=\prod_{i\in U}v_i$, and set
$$
 \partial_U g(y)=2^{-|U|}\sum_{a\in\{-1,1\}^U} g(a,y)\prod_{i\in U}a_i,
 \qquad b_U=\mathbb E_y\partial_U g(y).
$$
The expectation is over the other inputs at their actual biases. In particular $b_\emptyset=\mathbb E g$. The multiaffine expansion of $g$ is $\sum_U b_U\prod_{i\in U}(X_i-x_i)$, by expanding each monomial about $x$. It follows that the squared orthonormal coefficients are $w_U=v_U b_U^2$. Put $V_g=1-b_\emptyset^2$, $\pi_i=\mathbb E(\partial_i g)^2$. Since $\partial_i g$ takes values in $\{0,\pm1\}$, $\pi_i$ is its mean absolute value and is the probability that changing that input changes the gate. For every nonempty $U$,
$$
 \sum_{A\supseteq U} w_A=v_U\mathbb E(\partial_U g)^2,\qquad
 \sum_{A\ni i} w_A=v_i\pi_i.                                      \tag{3}
$$
These follow by applying $\partial_U$ to the multiaffine expansion and using orthogonality on the remaining inputs.

The following two tests suffice for (2). More generally, for some $\alpha\ge1$ they imply $F(f)\le V^\alpha$ and $G(f)\le I$.
$$
 \begin{aligned}
 &\sum_{U\ne\emptyset} z^{|U|-1} |b_U|^s v_U^\alpha
                                     \le V_g^\alpha,               \tag{4}\\
 &\sum_{U\ni i} z^{|U|-1}|b_U|^s v_{U\setminus\{i\}}^\alpha
                                     \le\pi_i \quad\text{for each }i.  \tag{5}
 \end{aligned}
$$
On an independent fair leaf $F=G=V=I=1$. At a gate with child functions $f_i$, a nonempty Fourier label specifies the set $U$ of occupied child blocks, and within each one a nonempty label. Its coefficient is $b_U$ times the product of the selected child coefficients. No other term can contribute since each centered child has zero mean. The exact recurrences are
$$
 \begin{aligned}
 F(f)&=\sum_{U\ne\emptyset} |b_U|^s z^{|U|-1}\prod_{i\in U}F(f_i),\\
 G(f)&=\sum_i G(f_i)\sum_{U\ni i}|b_U|^s z^{|U|-1}
                                          \prod_{j\in U\setminus i}F(f_j),\\
 I(f)&=\sum_i I(f_i)\pi_i .
 \end{aligned}
$$
The final line also follows directly by testing a leaf flip. This proves the induction using (4) and (5). No division by the variance of a deterministic child is involved.

## 3. A bound for the linear terms

This part is independent of any arity. For $h_i=|b_{\{i\}}|$, abbreviate $b_i=b_{\{i\}}$ and put
$$
       R=\sum_{|U|\ge2}w_U=\mathbb E(g-\ell)^2,\qquad
       \ell=b_\emptyset+\sum_i b_i(X_i-x_i).
$$
We claim
$$
       \sum_i v_i h_i^2(1-h_i)\le512R,\qquad
       v_i h_i(1-h_i)\le R \quad\text{for each }i.                  \tag{6}
$$
The second inequality follows from (3) since $\pi_i\ge h_i$. For the first, split at $h_i=4/5$.

**Smaller coefficients.** The complex random variable $e^{\mathrm i\pi g}$ is the constant $-1$. Lipschitz continuity, the least-square property of the mean and independence give
$$
 1-\prod_i(1-v_i\sin^2(\pi b_i))=
 \operatorname{Var}(e^{\mathrm i\pi\ell})
 \le \mathbb E |e^{\mathrm i\pi\ell}+1|^2\le\pi^2 R .
$$
When $\pi^2 R<1/2$, take logarithms and use $-\ln(1-x)\le 2x$ for $x\le1/2$ to see that $\sum_i v_i\sin^2(\pi b_i)\le2\pi^2 R$. As $\sin(\pi h)\ge2\min(h,1-h)\ge h/2$ for $0\le h\le4/5$, this part of the left side of (6) is at most $8\pi^2 R<80R$ when $R>0$. If $\pi^2 R\ge1/2$, use $\sum v_i h_i^2\le1$ instead. At $R=0$ the non-strict estimate holds.

**Larger coefficients.** Let $J$ consist of the indices with $h_i>4/5$. For each $i\in J$, choose the less likely input value, arbitrarily at a tie, and denote its probability by $p_i'$ and its odds by $r_i=p_i'/(1-p_i')$. Write $N$ for the number of these chosen values seen. Since $2p_i'\le v_i$ and $\sum v_i h_i^2\le1$,
$$
           \sum_{J}p_i'\le25/32,\qquad \sum_{J}r_i\le25/16<2 .
$$
The probability of no such value is at least $1/4$, since $\ln(1-p)\ge-2p\ln2$ on $[0,1/2]$.

For every pair $i,j$ of distinct indices in $J$, fix the other coordinates in $J$ at their common values and fix any remaining inputs. On the resulting two-dimensional face $\ell$ has range $2(h_i+h_j)>16/5$ while the gate has range at most two. Thus at some vertex $|g-\ell|\ge3/5$. Call this error event $E$. Let $P_D$ be the probability of $E$ with the set of chosen rare coordinates exactly $D\subseteq J$. For each pair,
$$
 p_i'p_j'\prod_{l\in J\setminus\{i,j\}}(1-p_l')
 \le P_{\{i,j\}}+r_j P_{\{i\}}+r_i P_{\{j\}}+r_i r_j P_\emptyset .
$$
Indeed each of the four vertices on the face, when weighted by its indicated factor, has the same weight as the double-rare one. Sum over unordered pairs. Each type of probability on the right receives total coefficient at most two, since $\sum r_i<2$ and $\sum_{i<j}r_i r_j\le(\sum r_i)^2/2$. Consequently
$$
     \sum_{i<j,\ i,j\in J}p_i'p_j'\le8\Pr(E)
                      \le(200/9)R \le 23R.                         \tag{7}
$$
If there are fewer than two large coefficients this holds directly.

Let $E'=\{|g-\ell|\ge4/5\}$. On a fiber in direction $i\in J$ where $\partial_i g\ne\operatorname{sgn} b_i$, at least one endpoint belongs to $E'$, since the half-difference of $g-\ell$ has magnitude at least $h_i$. Also $1-h_i\le2\Pr(\partial_i g\ne\operatorname{sgn} b_i)$. Multiplying the endpoint union bound by $p_i'$ and summing gives
$$
 \begin{aligned}
 \sum_{i\in J}p_i'\Pr(\partial_i g\ne\operatorname{sgn} b_i)
 &\le\mathbb E[N\mathbf1_{E'}]+\sum_{i\in J}r_i\Pr(E')\\
 &\le3\Pr(E')+2\sum_{i<j,\ i,j\in J}p_i'p_j'
 \le(75/16+46)R .
 \end{aligned}
$$
Here $N\le1+N(N-1)$ and we used independence. As $v_i\le4p_i'$, the large-coefficient contribution to (6) is at most $8(75/16+46)R$. Together with $80R$ this is less than $512R$ for $R>0$.

## 4. Checking arbitrary gates of arity at most $k$

Use $\alpha=1$, $\delta=2-s=1/(16384\ln(64k))$, $z=1/64$. We first bound the increase in the singleton terms of (4). For $h_i<(64k)^{-2}$, use $\delta<1/2$ and (6) to get
$$
       v_i(h_i^{2-\delta}-h_i^2)\le v_i h_i/(64k)\le 2R/(64k).
$$
For the remaining $h_i$,
$$
 h_i^{-\delta}-1\le 2\delta\ln(1/h_i)
     \le 6\delta\ln(64k)(1-h_i).
$$
We used $\delta\ln(1/h_i)\le2/16384$, and
$\ln(1/h)/(1-h)\le1+\ln(1/h)$ for $0<h<1$ by $\ln(1/h)\le(1-h)/h$. The endpoint $h=1$ is immediate. Summing and applying (6) shows the total increase is at most $(1/32+3072/16384)R=7R/32$.

For $|U|=j\ge1$, the values of $\partial_U g$ are multiples of $2^{1-j}$, which implies $|b_U|\le2^{j-1}\mathbb E(\partial_U g)^2$. At $j\ge2$, summing (3) yields
$$
  \sum_{|U|=j} v_U |b_U|\le 2^{j-1}\sum_{|A|\ge j}\binom{|A|}j w_A
                      \le (2k)^j R .
$$
The sum of $v_U b_U^2$ at that level is at most $R$. Hölder between these two sums gives
$$
                 \sum_{|U|=j} v_U|b_U|^{2-\delta}
                     \le R(2k)^{j\delta}\le 2^j R.
$$
Thus all the higher terms of (4) together cost at most $4zR/(1-2z)=2R/31$. The original singleton sum is $V_g-R$. This proves (4).

For (5), put $R_i=\pi_i-h_i^2$. For terms $U$ containing $i$ with $|U|=j+1\ge2$, the same argument uses
$$
 \sum_{U\ni i,\ |U|=j+1} v_{U\setminus i}|b_U|
   \le 2^j\sum_{A\ni i,\ |A|\ge2}\binom{|A|-1}j\, w_A/v_i
   \le (2k)^j R_i .
$$
Their squared sum with the same weights is at most $R_i$. Hence all higher terms of (5) together cost at most $2zR_i/(1-2z)=R_i/31$. Finally
$h_i^{2-\delta}\le h_i^2+\delta h_i(1-h_i)\le h_i^2+\delta R_i$
by concavity of $h^{1-\delta}$ and its tangent at one. This proves (5) and the induction, including $R=0$ or $R_i=0$.

## 5. From the weighted sums to the full moment

This step only needs $G\le I$ on the original sign. At $d\ge D=\lceil 1/\delta\rceil$ put $t=1/(d\delta)\le1$. Then
$$
 d p_S^{1-1/(2d)}
 = (d p_S)^{1-t}(d p_S^{1-\delta/2}z^{d-1})^t z^{-t(d-1)}
 \le z^{-1/\delta}\big[d p_S+d p_S^{1-\delta/2} z^{d-1}\big].
$$
At the finitely many smaller degrees use the [level estimate](../selection/ENDPOINT.md), whose proof uses only sign inputs and hypercontractivity. One can take
$$
 C_k=2z^{-1/\delta}+\sum_{d=1}^{D-1} d\,L_d,\qquad
 L_1=1,\quad L_d=4+60[15^{8(d-1)}+2(d-1)3^{d-1}15^{4(d-1)}]^{1/5}
             \quad(d\ge2).
$$
The sum has at most $O(\ln k)$ terms of at most exponential growth in $d$, so this is polynomial in $k$. The constants are large. This argument implies (1) for any tree meeting the tests for some common $s,z,\alpha$ using the corresponding $\delta,z$ in this formula.

A shorter consequence of $F\le V$ alone is the bound $H(f)\le [(2/\delta)\ln(1/z)+1] I/\ln2$. Indeed $e^x\ge1+x$ in $F$ gives $\delta\sum_{d>0}p_S\ln(1/p_S)/2\le \ln(1/z)(I-V)$ and $p_\emptyset\ln(1/p_\emptyset)\le V$. This implication does not need (1). The exponential tail under the influence-weighted law in (1) is a stronger type of statement.
