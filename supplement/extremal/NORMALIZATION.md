# Correction and independent influence check

**Correction to the progress report.** The wording “It counts each internal edge once and each boundary edge twice in total influence” was incorrect. Only the auxiliary integer $e(A)$ counts an internal edge once. Internal edges contribute **zero** to influence. Counting internal edges in addition to both orientations of boundary edges would give a wrong answer. Section 1 of the saved [pruning derivation](PRUNING.md) and the search formulas used the boundary-only expression before this correction. Their numerical checks are separate from this identity.

## 1. Graph and normalization

The simple undirected graph $Q_n$ has vertices $\{0,1\}^n$. An edge is an unordered pair $\{x,x\oplus e_i\}$ of Hamming distance one. Here $e_i$ is a coordinate vector. Put $N=2^n$, $X$ uniform on the vertices and $f:Q_n\to\{-1,1\}$. Fix a sign class $A$, usually the smaller one. Either works at a tie. Write $k=|A|$, $e=e(A)$ for the number of edges with **both** endpoints in $A$ and $b=|\partial A|$ for the number with **exactly one** endpoint there.

| Edge type | Contribution to $e$ | Contribution to the degree sum $nk$ on $A$ | Contribution to the unnormalized flip count $N I(f)$ |
|---|---:|---:|---:|
| Both endpoints in $A$ | 1 | 2 | 0 |
| One endpoint in $A$ | 0 | 1 | 2 |
| Both endpoints outside $A$ | 0 | 0 | 0 |

Specifically $nk=2e+b$. The flip influence $I_i(f)=\Pr[f(X)\ne f(X\oplus e_i)]$ equals twice the number of boundary edges in direction $i$ divided by $N$. Summing over $i$, with **no division by $n$**, gives
$$
 \boxed{ I(f)=\frac1N\sum_x\sum_{i=1}^n
        \mathbf1_{\{f(x)\ne f(x\oplus e_i)\}}
        =\frac{2b}{N}=\frac{nk-2e}{2^{n-1}} . }
$$
This uses the uniform probability measure and sign convention. It even holds when $A$ is the larger sign class. For a constant choose the empty minority set. At dimension zero all edge and nonempty frequency sums vanish.

For $\chi_S(x)=(-1)^{\sum_{i\in S}x_i}$ and $\widehat f(S)=N^{-1}\sum_x f(x)\chi_S(x)$, the half-difference $(f(x)-f(x\oplus e_i))/2$ has square the disagreement indicator. Its Fourier expansion retains exactly the terms containing $i$. Thus Parseval gives
$$
                 I_i(f)=\sum_{S\ni i}\widehat f(S)^2,\qquad
                 I(f)=\sum_S |S|\widehat f(S)^2 .
$$
For the **indicator** $\mathbf1_A$ the sum of these weighted squared coefficients is instead $b/(2N)$, one quarter of the sign influence. The number of edges $e$, the degree sum, the indicator energy, and the sign influence are four different quantities.

## 2. Direct and Fourier examples

Use $f=1-2\mathbf1_A$ up to an overall sign. For $S\ne\emptyset$,
$\widehat f(S)=-(2/N)\sum_{a\in A}\chi_S(a)$, and $\widehat f(\emptyset)=1-2k/N$. Overall inversion changes only the coefficient signs.

* **Both constants.** No edge changes sign and the only coefficient is $\pm1$ at $\emptyset$. Both calculations give zero.
* **One vertex $a$, $n\ge1$.** Each of the $n$ directions has one boundary edge and two changed endpoints, giving $I_i=2/N$ and $I=2n/N$. All nonempty coefficients have magnitude $2/N$. Each $i$ lies in $N/2$ labels, so the squared sum in that direction is $(N/2)4/N^2=2/N$.
* **Adjacent vertices $a,a\oplus e_j$, $n\ge2$.** The one internal edge is in direction $j$ and never changes sign. The other $n-1$ directions each have two boundary edges. Hence $I_j=0$, $I_i=4/N$ for $i\ne j$, and $I=4(n-1)/N$. For a nonempty label the coefficient is $-(2/N)\chi_S(a)(1+(-1)^{\mathbf1_{\{j\in S\}}})$. All labels containing $j$ vanish. For $i\ne j$ exactly $N/4$ labels contain $i$ and omit $j$, each of squared magnitude $16/N^2$. This again gives $4/N$ in that direction. At $n=2$ either tied class works. At $n=1$ the two vertices fill the entire graph and the sign is a constant.
* **Full parity and its negative, $n\ge1$.** Either sign class has $N/2$ vertices, zero internal edges and boundary size $nN/2$. Every flip changes the sign. The only nonzero coefficient is $\pm1$ on $[n]$. Each calculation gives $I_i=1$ and $I=n$. At $n=0$ parity is constant.

For the adjacent pair on three bits, $k=2,e=1,b=4$, so $I=8/8=1$. The erroneous count $(e+2b)/N$ would give $9/8$. This is a direct discrepancy witness, independent of any upper bound or search. The [separate angular calculation](../reconciliation/TRACE.md) divides the spectral mixing weight $3/4$ by the angle in units of $\pi$, namely $2/3$. That valid multiplier is dimensionless and does not count edges.

## 3. Where the scaling enters the code

The screen uses $N^2 I=2N(nk-2e)$ and $N^2 I_{\rm point}=2Nn$. These integers match the unnormalized character numerators used for entropy comparisons. The direct enumeration counts edges leaving the minority set by their two opposite signs, once per undirected edge, and uses $2N$ times that boundary count. In a signed Walsh table with integer coefficients $a_S=N\widehat f(S)$ the corresponding check is $\sum_S |S|a_S^2=2Nb$. None of the three calculations uses a formula adding $e$ to $2b$.

The standalone [normalization checker](normalization.py) imports no pruning, transform or search routine. It counts undirected edges, counts oriented disagreements independently and sums all characters directly for each test case. The [record](records/normalization.txt) includes the adjacent-pair discrepancy. The [audit ledger](DISCREPANCIES.md) separates the reporting error from any arithmetic or search issue.
