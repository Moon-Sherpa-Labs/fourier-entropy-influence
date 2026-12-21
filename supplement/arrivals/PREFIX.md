# A sign bound from partial Walsh coefficients

The conclusion here is dimension-free when the stated weighted count is bounded. No uniform control of that count is assumed for arbitrary signs. All logs in information quantities are natural.

## 1. Statement and examples of scope

Choose any fixed ordering, writing $[i]$ for its first $i$ bits. For $A\subseteq[i]$ put
$$
 g_{i,A}(y)=\mathbb E_{x_{[i]}} f(x_{[i]},y)\chi_A(x_{[i]}),
 \qquad p_S=\widehat f(S)^2 .
$$
For each $i$ and $A\subseteq[i-1]$ define
$$
 M_i(A)=|\{g_{i,A}(y):y\in\{\pm1\}^{n-i}\}|,\quad
 V_i(A)=\Pr(S\cap[i]=A\cup\{i\}),\quad
 W=\sum_{i,A}V_i(A)M_i(A).
$$
Count distinct real values, including zero if present. The coefficient in the count omits $i$, while the probability includes it. Under the marked Walsh law giving mass $p_S/I$ to each $(S,i)$ with $i\in S$, $W/I$ is exactly the expected count $M_i(S\cap[i-1])$ for $I>0$.

For every sign and every order,
$$
 \boxed{\quad H(f)\le 164(\ln2)\,W+
             (3+4\ln33+8\ln2+4/e)\, I(f).\quad}                 \tag{1}
$$
The constant on $I$ is less than 25. In particular this gives an explicit constant $25+164(\ln2)M$ whenever $W\le M I$. No restriction on the number of occupied coordinates, the number of sign changes or the least positive probability is required.

For a deterministic computation reading the bits once in a fixed order with at most $w$ possible states after each prefix, the count is at most $2^w$. Indeed every remaining input $y$ determines the final sign for each of the states, hence one of at most $2^w$ sign columns. The signed linear combination of that column giving $g_{i,A}$ is fixed by the prefix and $A$. Thus this class has $H\le(25+164(\ln2)2^w)I$, including arbitrary lengths with the same state bound. For example, the disjunction of conjunctions on disjoint blocks, with arbitrary block lengths, uses at most three states in block order. One records previous success, failure within the current block or uninterrupted success so far within it. Block boundaries are known to the program. The estimate is coarse even for this example.

## 2. The runs of absent outcomes

Use full tests $c=1$ in [the adaptive identity](ADAPTIVE.md), in the given order. Before testing $i$ the table on a history $A\subseteq[i-1]$ of observed members is $g_{i-1,A}=a+x_i b$ with
$$
 a=g_{i,A},\qquad b=g_{i,A\cup\{i\}},\qquad \mathbb E b^2=V_i(A).
$$
This follows by integrating out the prefix, or by the two Walsh projections. Zero history mass gives zero cost. By (4) of that note,
$$
 H\le3I+\sum_{i,A}\mathbb E b^2\ln(1+a^2/b^2).                   \tag{2}
$$
Use continuous zero summands. This inequality involves all signs and cancellations of the partial coefficients.

Group terms by a **fixed** $A\subseteq[n]$. Write $h=\max A$ with $h=0$ for the empty set. The run begins just after the report at $h$ or at the root. For $i>h$ its next test follows only absences since the last report. Put
$$
 g=g_{h,A},\qquad m_A=\mathbb E g^2=\Pr(S\cap[h]=A),\qquad
 V_A=\sum_{i>h}V_i(A)=m_A-p_A .
$$
The events defining the sum are disjoint according to the first member of $S$ after $h$. Thus $\sum_A V_A=I$ and $\sum_{A\ne\varnothing}m_A=I$ by counting each successive member once. In particular these masses are **unconditional**.

On the uniform suffix input, reveal sites in reverse order from $n$ through $h+1$. The martingale of conditional expectations of $g$ starts at $\widehat f(A)$ and ends at $g$. Just before revealing $i$, the value is $a=g_{i,A}$ with exactly $M_i(A)$ possible values. Its increment is $x_i b$. Apply [SKIPPING (3)](SKIPPING.md) to get
$$
          \sum_{i>h}2^{-41M_i(A)}
                 \mathbb E |a|^{1/2}|b|^{3/2}\le32m_A .           \tag{3}
$$
This second reveal is an ordinary input martingale for each fixed run. Its input is uniform, without conditioning the suffix on a hidden label.

## 3. Paying for small jumps

For $b\ne0$ use $1+r^4\le(1+r)^4$ at $r=\sqrt{|a/b|}$. Thus
$$
 \ln(1+a^2/b^2)\le164(\ln2) M_i(A)
                  +4\ln(1+2^{-41M_i(A)}\sqrt{|a/b|}).
$$
Use concavity of the logarithm under the weights $b^2/V_A$ with the sum over $i>h$ and the uniform suffix expectations. The second terms after multiplication by $b^2$ cost together at most $4V_A\ln(1+32m_A/V_A)$ by (3). This is zero when $V_A=0$. Since $0<V_A\le m_A$ otherwise, the expression is at most
$$
             4(\ln33)V_A +4V_A\ln(m_A/V_A).
$$
For nonempty $A$, the last terms sum to at most $4I/e$ by $\eta(x)\le1/e$. At the root $m_\varnothing=1$, $V_\varnothing=\operatorname{Var} f=4\mu(1-\mu)$ with $\mu$ the smaller sign probability. For $0<\mu\le1/2$,
$$
 V_\varnothing\ln(1/V_\varnothing)
       \le4\mu\ln(1/\mu)\le2(\ln2)I .
$$
For completeness, the final inequality follows from edge isoperimetry. A set of $k$ vertices has at most $k\log_2 k/2$ internal undirected edges. Induct by cutting the cube into halves with counts $a\le b$, using at most $a$ cross edges. The needed inequality is $h_2(a/k)\ge2a/k$ by concavity of binary entropy in bits between zero and one half. Empty halves use $0\log 0=0$. So the boundary has at least $k\log_2(2^n/k)$ edges. Each contributes two to the sum of sensitivities, giving $I\ge2\mu\log_2(1/\mu)$. This also fixes the normalization of the root estimate. Constant signs and the empty cube give zero directly.

Sum these bounds in (2) to prove (1). The concentration of the weights in $W$ is relevant. A large count on a zero-energy history costs nothing.

## 4. A limitation of counting values

Let $n=2k+1$ and use strict majority. For any order, take $i$ near the middle and $A=\varnothing$. As the number of ones in the remaining $n-i$ inputs varies, the required prefix count for a majority moves in single steps. Each step across a possible binomial mass strictly changes the average. In particular for $k+1\le i\le\lfloor3n/4\rfloor$ all $n-i+1$ values are distinct. Every $V_i(\varnothing)$ includes the singleton mass
$$
      p_{\{i\}}=\left(2^{-2k}\binom{2k}{k}\right)^2
                 = (I/n)^2 ,
$$
since the two sections differ precisely on a tie of the other inputs and their difference has fixed sign. Thus for odd $n\ge 9$, $W/I\ge I/32$ by using at least $n/8$ such sites with counts at least $n/4$. This diverges. For instance the central mass is at least $1/(2\sqrt k)$ by induction from $k=1$ and $(2k+1)/(2k+2)\ge\sqrt{k/(k+1)}$. The ratio $H/I$ on these signs is bounded by [the symmetric theorem](../curvature/AUDIT.md). Hence bounded average count is a **sufficient condition** which cannot by itself deliver the full conjecture. The general problem needs an estimate that allows many distinct values.


## 5. A refinement using the sign at the original input

For fixed $i$ and suffix $y$ write
$$
 \delta_i(y)=\mathbb E_{[i-1]}|D_i f|=\sum_{A\subseteq[i-1]}b_A^2 ,
 \qquad a_A=g_{i,A}(y),\quad b_A=g_{i,A\cup\{i\}}(y).
$$
The equality uses that $D_i f$ takes values $0,\pm1$. Moreover $|b_A|\le\delta_i(y)$ by the triangle inequality. In particular
$$
 b_A^2\ln(1+a_A^2/b_A^2)\le |a_A b_A|\le |a_A|\delta_i(y).
$$
Here $\ln(1+t^2)\le t$ for $t\ge0$ by differentiating. One can therefore bound the **whole first run** by $I$ with no width assumption, since $|a_\varnothing|\le1$. In particular
$$
     H\le (4+4\ln33+4/e) I
        +164(\ln2)\sum_i\sum_{\varnothing\ne A\subseteq[i-1]}V_i(A) M_i(A).
                                                                    \tag{4}
$$
The coefficient on $I$ is less than 20. A more flexible form replaces the right side by
$$
 (4+4\ln33+4/e)I+
 \sum_i\mathbb E_y\sum_{\varnothing\ne A\subseteq[i-1]}
        \min\big\{|a_A|\delta_i(y),\,164(\ln2)M_i(A)b_A^2\big\}.     \tag{5}
$$
Indeed the logarithmic **remainder** after the count in §3 is nonnegative and its total on nonempty runs was already bounded by $(4\ln33+4/e)I$. Add it also when choosing the first option. No conditioning of the martingale in (3) is involved. This refinement does not require the root isoperimetric estimate.

Even deleting the empty run does not give a uniform upper bound on the count in (4) for majority. For $k+1\le i\le\lfloor3n/4\rfloor$ take $A$ consisting of two earlier sites. The mass $V_i(A)$ includes the individual label $A\cup\{i\}$. Its coefficient is the Walsh coefficient of the tie indicator on $2k$ bits at a pair of sites, namely $-\binom{2k}{k}2^{-2k}/(2k-1)$. Indeed on a tie the square of the sum of the $2k$ signs is zero and all pair expectations coincide. The partial coefficient $g_{i,A}$ is half the difference of two adjacent binomial masses on $i-2$ bits, obtained by averaging the two marked inputs first. In the next paragraph we quantify how many distinct values this guarantees.

Write $j=k-r$ when the suffix has $r$ positive signs, so the signed second difference is
$\frac12[p_{j-1}-p_j]$ for $p_j=2^{-(i-2)}\binom{i-2}{j}$ (the expression uses a majority taking value $+1$ above $k$). Take $\lceil2n/3\rceil\le i\le\lfloor3n/4\rfloor$ and $0\le r\le\lfloor n/32\rfloor$. For all sufficiently large $n$, $j\le i-2$ and $j>(i-2)/2+n/16$. On that interval $p_{j-1}-p_j$ is strictly decreasing in $j$ for large $n$. In fact with $m=i-2$, the second difference $p_{j-1}-2p_j+p_{j+1}$ has the sign of $(2j-m)^2-(m+2)$ by the binomial ratios. Consequently $M_i(A)\ge n/32$. There are order $n$ sites and order $n^2$ pairs per such site. Their contribution to the nonempty sum in (4) is at least a positive absolute constant times $n$, since each mass is at least a constant times $n^{-3}$. This is unbounded relative to $I=n\binom{2k}{k}2^{-2k}=O(\sqrt n)$, using the elementary upper bound $\binom{2k}{k}2^{-2k}\le1/\sqrt{k+1}$ by induction. This last obstruction concerns (4), without asserting a lower bound for the minimum in (5).


## 6. Reverse the program order to get linear dependence

There is a much better choice than the forward order in §1. Let the deterministic program read its bits as $1,\ldots,n$, with $w_j$ reachable states after reading $j$ bits. Apply (4) with the **opposite** order $n,\ldots,1$. At the test corresponding to original bit $j$, the averaging in $g_{i,A}$ now covers precisely the original bits $j,\ldots,n$. The remaining assignment to $1,\ldots,j-1$ selects a starting state before bit $j$. For each of at most $w_{j-1}$ states there is just one function of the averaged bits, hence one possible value of its coefficient at $A$. Thus
$$
 \boxed{\displaystyle H(f)\le 20I(f)+164(\ln2)
                   \sum_{j=1}^n w_{j-1}
                         \Pr(j\in S,\ S\cap\{j+1,\ldots,n\}\ne\varnothing)
              \le 20I(f)+164(\ln2)\sum_{j=1}^n w_{j-1}I_j(f).}   \tag{6}
$$
In particular $H(f)\le(20+164(\ln2)w)I(f)$ when all these state counts are at most $w$. The constants are in nats. It suffices to count distinct residual functions after each prefix, since equal functions can be identified. Only the weighted bound on layer sizes is needed for the second estimate. Using arbitrary program orders for the different paths of a general decision tree would require another proof.

One can alternatively charge only $\min\{164(\ln2)w_{j-1},\,\ln(1/I_j)\}$ up to a linear error at each site in the last sum. Indeed before any width estimate the entire starting cost at site $j$ in (2) is at most $I_j\ln(1/I_j)$ by Jensen on $b_A^2/(a_A^2+b_A^2)$ under the weights $a_A^2+b_A^2$, which sum to one after suffix averaging. Use this direct bound on whichever sites it improves, and use (4) on the others. The positive logarithmic remainders are still bounded globally. Zero influence costs zero.
