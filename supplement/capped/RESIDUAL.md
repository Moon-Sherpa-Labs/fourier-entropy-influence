# One coupling for the piece probabilities, missed positions and excess surprise

Work with a nonempty set $A$ on a fair cube. As in [PATTERNS](PATTERNS.md), $X$ is uniform on $A$, $\mu=\Pr(A)=2^{-b}$, $p_s=\widehat{\mathbf1_A}(s)^2/\mu$, $S\sim p$, $D=2\mathbb E|S|-b$ and $B=H(S)-b$. Entropies and information use bits. Surprises $L,x$ below use nats.

## 1. The same pieces suffice

Take **any** partition $B_j$ of $A$ with pattern subcubes $C_j\supset B_j$ specifying the positions $F_j$, $k_j=|F_j|$. Use $p_j^*=\Pr_X(B_j)$ and let $J$ have this marginal, dropping unused indices. Suppose
$$
                     H(J)+\mathbb E|k_J-b|\le93D .                 \tag{1}
$$
One such partition always exists by [PATTERNS (2)](PATTERNS.md). Take **any** coupling of $J,S$ satisfying
$$
           \sum_j p_j^* \mathrm{KL}_2(P_{S\mid j}\Vert q_j)\le H(J),             \tag{2}
$$
where $q_j$ is the normalized squared spectrum of $\mathbf1_{B_j}$. Existence follows by applying [the orthogonal sum lemma](../lattice/COUPLING.md) to the Walsh vectors of the disjoint normalized indicators. The full label marginal is exactly $p$. The index has the input piece probabilities, with no claim that the coupled label is a Fourier sample at a particular input point.

Put $U=S\cap F_J$ and $R=S\setminus F_J$. Then
$$
 \boxed{\qquad \mathbb E|R|\le252D,\qquad
                |H(R\mid J)-B|\le93D .\qquad}                     \tag{3}
$$
In fact the conditional reference law $q_j$ factors as uniform on subsets of $F_j$ times a law on the remaining positions since all points of $B_j$ agree on $F_j$. Thus
$$
         0\le A_0=\mathbb E k_J-H(U\mid R,J)\le H(J)
$$
by the divergence chain rule in (2). The entropy identity
$H(S)=\mathbb E k_J-A_0+H(R\mid J)+I(S;J)$ gives the second claim in (3).

For the first claim, adjoin a predictor $K$ from [MASKS (1)](../lattice/MASKS.md) using its conditional law given $S$, independently of $J$ given $S$. We have
$$
      I(S;K)\le2D,\qquad \mathbb E|K|\le b+7D,\qquad
                           \mathbb E|S\setminus K|\le11D .
$$
Since $I(S;K\mid J)=I(S;K)-I(J;K)$, we obtain
$$
         A_1=\mathbb E k_J-H(U\mid R,J,K)
              =A_0+I(U;K\mid R,J)\le H(J)+2D .
$$
To upper bound the last conditional entropy, code the bits in $F_J\cap K$ with fair probabilities and the bits in $F_J\setminus K$ with independent inclusion probability $1/4$. Nonnegativity of the conditional divergence gives
$$
 \log_2(3/2)\mathbb E|F_J\setminus K|
          \le A_1+\log_2(3)\mathbb E|U\setminus K|
          \le H(J)+24D .
$$
Indeed the cost per biased position is $\log_2(4/3)$ plus $\log_2 3$ on an inclusion. Since $\log_2(3/2)>1/2$, we get
$$
 \begin{split}
 \mathbb E|R|
 &\le \mathbb E|S\setminus K|+\mathbb E|K|-\mathbb E k_J
                                      +\mathbb E|F_J\setminus K|\\
 &\le 66D+\mathbb E|k_J-b|+2H(J)\le252D .
 \end{split}
$$
This argument brings in the predictor without altering the joint law of the label and piece. It does not require conditioning the predictor on a spatial point in the piece.

## 2. Comparison for nonlinear penalties

Set $l=\ln2$, $L=\ln(1/p_S)-bl$ and $x=\ln(1/P_{R\mid J}(R\mid J))$. For every penalty of [COMPARISON §1](COMPARISON.md),
$$
         |\mathbb E\phi(x)-\mathbb E\phi(L)|\le558lD .              \tag{4}
$$
For clarity, on the joint support put
$$
        i=\ln\frac{P_{S\mid J}(S\mid J)}{p_S},\qquad
        v=k_J l+\ln P_{U\mid R,J}(U\mid R,J).
$$
The exact factorization of the conditional probability gives
$L=x+(k_J-b)l+i-v$. The mean of $i$ is nonnegative and $i\le-\ln p_J^*$ by Bayes, so $\mathbb E|i|\le2lH(J)$. Conditional on $R,J$, the mean of $v$ is a divergence from uniform, nonnegative with total mean $l A_0$. Also $\mathbb E(e^{-v}\mid R,J)\le1$ since only the occupied subsets of $F_J$ contribute.

Extend $\phi$ to negative arguments by the line through zero with slope $\phi'(0)$. For real $v$,
$$
 |\phi(x-v)-\phi(x)+\phi'(x)v|
 \le\min(v^2/2,|v|)\le3(v-1+e^{-v}) .
$$
The first bound follows from the slope range and Lipschitz property. For $v\le0$ use $e^{-v}\ge1-v+v^2/2$. For $0\le v\le1$ the alternating Taylor estimate gives $v-1+e^{-v}\ge v^2/3$. For $v\ge1$ the ratio $(v-1+e^{-v})/v$ is increasing from $1/e>1/3$. Hence the expected remainder is at most $3l A_0$. Since $\phi'(x)$ is known given $R,J$, the linear term has expectation between zero and $l A_0$ before its minus sign. This use of conditional means avoids an estimate on $\mathbb E|v|$ that would cost more at small deficit. It gives
$$
  |\mathbb E\phi(L)-\mathbb E\phi(x)|
     \le l(\mathbb E|k_J-b|+2H(J)+4 A_0)\le558lD .
$$
This also holds if some conditional laws have zeros.

## 3. The target that remains

Using the smoothed cap and inverse functions in [SURPRISE](SURPRISE.md), with $2r\ln r=T+1$ and $a\ge0$, yields simultaneously for this coupling
$$
 \begin{split}
 \mathbb E\min(x,T)&\le D(15.5+558l+\ln r),\\
 \mathbb E Y_a(x)&\le D\left(1+\frac{15.5+558l}{a+1}\right).
 \end{split}
$$
For a linear penalty $H(R\mid J)=\mathbb E x/l$. A dimension-free linear bound on this last entropy by a constant times $D$ for at least one such coupling for each set is equivalent to FEI. Indeed (3) would give $B=O(D)$ and then $(H(S)+b)/(\mathbb E|S|)=2(B+2b)/(D+b)$ is bounded for proper sets. Conversely FEI bounds this latter ratio by [INDICATORS (1)](../vector/INDICATORS.md), hence bounds $U$ in [COMPARISON](COMPARISON.md) for indicators and the identity penalty. The same comparison gives $B=O(D)$, implying the stated residual bound for every coupling satisfying (1) and (2). This identifies the gap. An estimate on expected size or a sublinear penalty does not establish it.
