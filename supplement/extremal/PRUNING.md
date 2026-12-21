# Minority sets, internal edges and the finite search rule

**Proof before the certified search.** This note states the precise assumptions, all equality cases and coverage argument for the small-cube calculation. Initial exploratory runs printed counts for a proposed screen. They did not establish the screen, compare the proposed survivors with the discarded tables, or certify a maximum. The calculation governed by this note must start afresh, retaining ties. This is a finite-dimensional test of the [relocation inequalities](RELOCATION.md).

## 1. Definitions and exact identities

Use a uniform $n$-bit cube, $N=2^n$, real **sign** values $f\in\{-1,1\}$, expectation-normalized Walsh coefficients, and entropy in bits. For $n=0$ there are two constants and no nonconstant ratio. For $n\ge1$ ignore the two constants only in ratio comparisons. They satisfy $H=I=0$. Reversing all output signs preserves both quantities. Choose the minority output set $A$ of size $1\le k\le N/2$. At a tie either output set works. To list one representative per pair at a tie we may require that the last vertex is outside $A$, keeping track of its complement separately.

Write $e(A)$ for the number of **unordered internal** edges of $A$, and $b(A)$ for the number of unordered edges from $A$ to its complement. Summing the degrees in $A$ counts each internal edge twice and each boundary edge once. In the sum of flip probabilities each boundary edge has two orientations. Thus
$$
 b(A)=n k-2e(A),\qquad I(f)=2b(A)/N .
 \tag{1}
$$
An equivalent formula is $I=\sum_S|S|\widehat f(S)^2$, by Parseval applied to each signed half-difference. Every nonempty proper $A$ has positive boundary by connectedness. The two identities hold for every $A$.

The squared mass away from the empty frequency is
$$
 \epsilon=1-(1-2k/N)^2=4k(N-k)/N^2>0 .
 \tag{2}
$$
This uses the sign normalization and Parseval. In particular $1\le I/\epsilon\le n$, with respective equalities precisely when all nonempty spectral mass is at degree one or at degree $n$. A nonconstant sign supported on levels zero and one is a signed dictator. Indeed the square of its affine expansion is one, forcing all products of distinct nonzero coefficients to vanish. At the other endpoint the analogous calculation with the constant and full parity shows that the sign is full parity up to sign. The two cases coincide for $n=1$.

## 2. The sharp internal-edge bound

For $k\ge0$ let $P(k)=\sum_{t=0}^{k-1}\operatorname{popcount}(t)$, the sum of the numbers of ones in the binary expansions. For $0\le k\le 2^n$,
$$
                 e(A)\le P(k),\qquad
                 I(f)\ge(2/N)(nk-2P(k)).                        \tag{3}
$$
The first $k$ vertices in binary integer order realize equality. Each vertex $t<k$ has exactly $\operatorname{popcount}(t)$ neighbors with smaller index, all in the set.

Here is the upper bound and the full equality test. Split at a fixed coordinate, identify the two halves with the same smaller cube and call the two sections $U,V$ of sizes $a\le b$, interchanging them if necessary. Then
$$
      e(A)=e(U)+e(V)+|U\cap V|,\qquad |U\cap V|\le a .
$$
The last bound is an equality exactly when $U\subseteq V$. To justify dimension induction we need
$$
                      P(a+b)-P(a)-P(b)\ge a \quad(a\le b).
$$
Write $\Delta(a,b)$ for the left side, symmetric in its inputs. Splitting into even and odd integers gives $P(2x)=2P(x)+x$ and $P(2x+1)=P(x)+P(x+1)+x$. The assertion follows by strong induction on $a+b$, with zero inputs immediate. For positive $a,b$ these identities give the four cases
$$
 \begin{array}{ll}
 \Delta(2x,2y)=2\Delta(x,y),&
 \Delta(2x,2y+1)=\Delta(x,y)+\Delta(x,y+1),\\
 \Delta(2x+1,2y)=\Delta(x,y)+\Delta(x+1,y),&
 \Delta(2x+1,2y+1)=\Delta(x,y+1)+\Delta(x+1,y)+1.
 \end{array}
$$
The lower bounds are $2x,2x,2x+1,2x+1$ respectively. In the third case $x<y$, and in the fourth $x\le y$. Zero arguments need no recursive call. This proves (3) by splitting the cube, starting with dimension zero.

**Equality in (3)** is characterized recursively, without any uniqueness assumption about binary initial segments. For a fixed split, both sections must attain their own bounds, the smaller section must be contained in the larger, and $P(a)+P(b)+a=P(k)$. These conditions are also sufficient since all three potential losses are nonnegative. At equal sizes containment requires identical sections. At dimension zero both possible sets attain their bounds. The test works with any fixed split and includes the empty and full sets.

For comparison, the weaker bound $I\ge 2(k/N)\log_2(N/k)$ follows from $e(A)\le k\log_2(k)/2$. To prove the latter by induction, use the same split and $k h_2(a/k)\ge2a$ for $k>0$. Here $h_2$ is binary entropy with zero conventions. Strict concavity shows equality only for $a=0$ or $a=k/2$ in this step. Together with containment and equality on the nonempty sections, this says that the nonempty equality sets for the weaker bound are exactly coordinate subcubes, including the whole cube. This weaker statement is not used to discard any additional masks.

## 3. The entropy upper bound at a given edge count

Let $S$ have probabilities $\widehat f(S)^2$ and let $X$ have its conditional law given $S\ne\emptyset$. In particular the $n$ bits of $X$ are membership indicators and they cannot all vanish. Write $p_i=\Pr(i\in X)$, so that $\sum_i p_i=I/\epsilon$. The chain rule, subadditivity and concavity give
$$
 \begin{aligned}
 H(f)&=h_2(\epsilon)+\epsilon H(X)\\
     &\le h_2(\epsilon)+\epsilon\sum_{i=1}^n h_2(p_i)\\
     &\le h_2(\epsilon)+n\epsilon h_2(I/(n\epsilon))
                         =:U_n(k,I).                             \tag{4}
 \end{aligned}
$$
Equality in the first inequality requires and suffices that the membership bits be mutually independent. Equality in the second requires and suffices that all $p_i$ coincide, including deterministic endpoints. If both hold then $(1-p_1)^n=0$, so every bit is one. Conversely the deterministic full label attains both equalities. By §1 the only nonconstant signs attaining (4) are full parity and its negative. One must condition on **nonempty** mass to get this equality test.

For fixed $n,k$ with $1\le k\le N/2$ the ratio $U_n(k,I)/I$ decreases strictly on $0<I\le n\epsilon$. Indeed for $0<I<n\epsilon$,
$$
 I^2\frac{d}{dI}\big(U_n(k,I)/I\big)
             =n\epsilon\log_2(1-I/(n\epsilon))-h_2(\epsilon)<0 .
$$
Continuity covers the upper endpoint. Hence (1)–(4) imply both the exact-edge and size-only tests
$$
 \frac{H(f)}{I(f)}
 \le \frac{U_n(k,\,2(nk-2e(A))/N)}{2(nk-2e(A))/N}
 \le \frac{U_n(k,\,2(nk-2P(k))/N)}{2(nk-2P(k))/N}.
 \tag{5}
$$
The second inequality is an equality exactly when $e(A)=P(k)$. A simultaneous equality needs full parity and $P(N/2)=0$, which for $n\ge1$ occurs only at $n=1$. These are upper bounds on a ratio, not monotonicity claims about entropy itself.

## 4. Exact comparator and rule for discarding tables

The sign equal to $-1$ at exactly one vertex has constant coefficient $1-2/N$, every other coefficient of magnitude $2/N$ and influence $2n/N$. Thus with $\epsilon_0=4(N-1)/N^2$ it provides the explicit benchmark
$$
             R_n=\frac{h_2(\epsilon_0)+\epsilon_0\log_2(N-1)}{2n/N}.
$$
For $n=1$ this is zero. The calculation seeks **all ties and all improvements**. A size and edge class is discarded only if (5) at its actual edge count gives a value **strictly below** $R_n$. Equality with the benchmark, even in a loose upper bound, stays in the search. These statements do not assume the benchmark is optimal.

For exact arithmetic put $p=4k(N-k)$, $J=2N(nk-2e)$ and $L(t,z)=t\log_2 t-z\log_2 z-(t-z)\log_2(t-z)$ for $0\le z\le t$. Terms at zero are zero. Then
$$
 N^2 U_n(k,I)=L(N^2,p)+L(np,J),\quad
 N^2 H_{\rm point}=L(N^2,4(N-1))+4(N-1)\log_2(N-1).
$$
Multiplying the first by $2Nn$ and the second by $J$ gives the two quantities to compare. A signed sum of integer multiples of logarithms of positive integers has the sign of the difference of the products formed from its positive and negative exponents. Common positive divisors of all exponents may be canceled. This gives an integer test with exact ties. For every $0\le e\le P(k)$ used by the search, $0<J\le np$ by (3) and $k\le N/2$. Strict decrease in §3 shows that once a deficit $r=P(k)-e$ fails, every larger deficit fails too. A complete discarded range can therefore be recorded by its first failing deficit. If there is no failure, that range is empty.

## 5. Generating every surviving mask once

Use bit $t$ of a nonnegative integer mask for vertex $t$, in increasing binary order. Let $\mathcal A(n,k,r)$ denote exactly the masks of size $k$ with $P(k)-e(A)=r$. If $r<0$ or $r>P(k)$ the class is empty. In dimension zero the empty set and singleton are the only masks, both at deficit zero. For $k>N/2$, complementing converts to size $N-k$ with the **same deficit**. This follows because boundary size is complement-invariant, and by (1) and (3) the minimum boundary for the two sizes is the same. Complement back after generation.

For $k\le N/2$ and a split as in §2 choose every size pair $a\le b$ with $a+b=k$ that fits in the halves. Put
$$
                  L=r-P(k)+P(a)+P(b)+a .
$$
For deficits $i,j$ of the two sections the exact equation is
$$
                        i+j+(a-|U\cap V|)=L .
$$
Skip negative budgets. Generate the two smaller families for all nonnegative $i,j$ with $i+j\le L$ and require intersection size $a-(L-i-j)$. For $a<b$ include both placements of the smaller section. For $a=b$ iterate ordered pairs, with no additional swap. Each mask determines its ordered sections and deficits uniquely. Conversely every accepted pair has the requested deficit. This proves coverage and uniqueness recursively. The code can also compute $P(k)$ by maximizing $P(a)+P(b)+a$ at smaller dimensions, equivalent to §2 because the upper bound is attained.

The rule can be checked independently by going through all truth tables, counting edges directly and computing the Walsh spectra without using (5) to omit any. A dimension where only the screened enumeration can be completed must be identified separately. Counts, equality checks, discarded classes and discrepancies belong in the accompanying records. The proof above concerns finite search coverage and supplies no universal FEI constant.
