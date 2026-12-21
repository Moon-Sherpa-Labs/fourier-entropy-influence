# Capturing the surprise of the occupied sites

Use natural logarithms, $L=\ln 2$ and the Walsh probabilities $p_s$ of a Boolean sign. In this note write $s_i$ for membership bits of $s$. Put $I=\mathbb E|S|$ and $v=\Pr(S\ne\emptyset)$. The following bound depends on how the **conditional probabilities of occupancy** can be specified. It also handles tree graphs of arbitrarily large maximum degree.

## 1. An atom and any projection containing it

For any binary linear map $T$ of rank $k$ on the label cube, any positive atom $s$, and $w=\Pr(TS=Ts)$,
$$
          \boxed{\quad \sqrt{p_s}\le 2^{(k-1)_+} w .\quad}        \tag{1}
$$
Indeed, average $f(x+y)(-1)^{s\cdot y}$ over $y$ in the binary row space of $T$. This function $g(x)$ has exactly the Fourier coefficients of $f$ in the affine class $Ts$, all others zero, by character orthogonality. It takes values in $2^{-(k-1)_+}\mathbb Z$. Consequently
$$
 |\widehat f(s)|=|\widehat g(s)|\le\mathbb E|g|
              \le 2^{(k-1)_+}\mathbb E g^2 =2^{(k-1)_+}w .
$$
This includes the zero map, redundant rows and an affine offset in the measurement since the offset cancels in the equality. In particular the largest conditional probability in this class is at most $2^{2(k-1)_+}w$. There is no requirement that the same measurements be used for different $s$.

## 2. Conditional probabilities specified by few preceding bits

Fix an order and put $q_i(u)=\Pr(S_i=1\mid S_{<i}=u)$ on positive prefixes. Suppose $q_i$ depends only on sites in $P_i\subseteq\{1,\ldots,i-1\}$ on those prefixes. This includes arbitrary deterministic responses. Define
$$
        F(s)=\bigcup_{i\in s}(\{i\}\cup P_i).
$$
**Theorem.** With $\mu_i=\Pr(i\in S)$,
$$
 \begin{split}
 H(S)&\le 2I+2L(\mathbb E|F(S)|-v)\\
     &\le 2I+2L\left(\sum_i(1+|P_i|)\mu_i-v\right).               \tag{2}
 \end{split}
$$
In particular $|P_i|\le d$ suffices for $H\le[2+2(1+d)L]I$. The actual union can be much smaller than the sum when many occupied sites reuse a common collection of parents.

**Proof.** Fix $s$ of positive mass. A fresh label matching it on $F(s)$ must also match each occupied bit's parents. Expose a fresh prefix in order, requiring agreement on the specified sites up to each step. At an occupied site the conditional probability of extension is exactly $q_i(s_{<i})$, since every admissible positive past has the same parents there. At an absent site the extension probability is at most one, whether or not it was specified. Thus
$$
      \Pr(S_{F(s)}=s_{F(s)})\le\prod_{i\in s} q_i(s_{<i}).
$$
Use (1) with the coordinate projection and take negative logarithms. This gives
$$
 \sum_{i\in s}-\ln q_i(s_{<i})\le
                 \tfrac12\ln(1/p_s)+L(|F(s)|-1)_+ .              \tag{3}
$$
In the entropy chain rule the missing terms are the costs of zeros. Their sum in expectation is $\sum_i\mathbb E\eta(1-q_i)\le\sum_i\mathbb E q_i=I$, with the usual zero convention. Average (3), use $F(\emptyset)=\emptyset$ and rearrange. This also covers constants. The proof uses prefix agreement only on a fixed list of sites for each $s$. It does not assume that $F(S)$ itself is free to encode.

**Consequence for graphs.** In [the Markov hypothesis](GRAPH.md), eliminate sites successively, connecting all their still-present neighbors into a clique on removal. If no removal has more than $d$ remaining neighbors then (2) applies in reverse order. To verify this, the marginal after a removal has the global property for the filled graph. For a separating partition the remaining neighbors can meet at most one of the two separated sides, since they form a clique. Place the removed vertex on that side, or either side if neither is met, apply the old property and marginalize it. At the time of each removal its conditional law given all other remaining sites depends only on the remaining neighbors. This proves the claim, including for zero masses. Thus graphs of treewidth at most $d$ satisfy this bound by the elimination characterization, or one may take the displayed removal criterion as the hypothesis. In particular removing leaves in a forest gives
$$
                         H\le(2+4\ln2)I .
$$
Arbitrarily large grids of bounded degree may instead use [GRAPH](GRAPH.md) without a uniform width assumption.

## 3. Extensions and the missing estimate

For each positive $s$ select **any** subset $J(s)\subseteq s$ and any set of tested sites $F(s)\supseteq J(s)$. For $i\in J(s)$ let $b_i(s)$ be the largest $q_i(u)$ over positive pasts agreeing with $s$ on $F(s)\cap[1,i-1]$. Then
$$
 \begin{split}
 H(S)&\le 2I+2L\,\mathbb E(|F(S)|-1)_++2\mathbb E R(S),\\
 R(s)&=\sum_{i\in s\setminus J(s)}\ln(1/q_i(s_{<i}))
        +\sum_{i\in J(s)}\ln\frac{b_i(s)}{q_i(s_{<i})}.             \tag{4}
 \end{split}
$$
The same extension argument gives (3) for the selected bits with $b_i(s)$ in place of $q_i$ since their extension probabilities are at most these maxima. Add the omitted costs and the differences at selected bits before averaging. Maxima may also be replaced by the actual probability of occupancy conditional on the tested earlier coordinates, which can improve the bound, even giving signed differences. The fixed sets may additionally include linear queries in the preceding bits. In that version require all tested occupied bits as coordinate queries, enforce each linear query as soon as its final input is exposed, use the earlier queries to define the $b_i$, and charge the rank in (1).

This allows a variable choice of preceding sites, and only an upper comparison in the histories for which the site is occupied is needed. For instance, a fixed collection of control sites can be tested once along with $s$. If the remaining bits are independent given the controls, the occupied controls themselves can use all preceding controls, and (2) gives $H\le 2I+2L[I+(m-1)v]$ for $m$ controls, with $F(\emptyset)$ empty. The same reasoning allows the later order within a control branch to depend on its fixed value. The entropy chain rule still holds by first revealing the controls and then using an order fixed for that outcome.

For unrestricted signs we have no proof that the expected test cost plus $\mathbb E R$ is $O(I)$ or below a fixed fraction less than $1/2$ of $H$ plus $O(I)$. With $F(s)=s$ and the actual extension probabilities, this meets the [containment obstruction](../smoothing/CONTAINMENT.md). [The uniform lower bound on all atom probabilities](FLAT.md) gives an obstruction even with arbitrary affine queries.
