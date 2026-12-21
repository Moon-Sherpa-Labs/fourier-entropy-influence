# Two calculations that produce 9/8

**Finding.** The three-bit influence value $9/8$ is false. The factor $9/8$ in the angular comparison is correct. It compares two different suprema. It is obtained by embedding **any** nonconstant sign as two vectors at angle $2\pi/3$. No particular input set, count of internal edges, pruning rule or finite search is used. The first occurrence is a failed test of an input edge convention. The second is an entropy comparison after changing the output geometry.

## Input graph and the failed count

The vertices of $Q_n$ are binary strings with the uniform law, $N=2^n$. Each edge is an unordered pair differing in one coordinate. For a sign $f$ put $A=\{x:f(x)=-1\}$ after a possible sign reversal. Choose a smaller sign class, either in a tie. Set $k=|A|$, $e=$ number of edges with both endpoints in $A$, $b=$ number with exactly one. Then
$$
 nk=2e+b,\qquad I(f)=\frac1N\sum_{x,i}\mathbf1_{f(x)\ne f(x\oplus e_i)}
       =\frac{2b}{N}=\frac{nk-2e}{2^{n-1}}=\sum_S |S|\widehat f(S)^2 .
$$
The last equality is Parseval for the signed half-difference. The coefficients are averages against $\chi_S(x)=(-1)^{S\cdot x}$. Each internal edge contributes once to the auxiliary $e$, twice to the degree sum on $A$, and zero to the flip count. Each boundary edge contributes at both endpoints to the flip count. No division by $n$ is involved.

The [recorded error](../extremal/DISCREPANCIES.md) was the statement “It counts each internal edge once and each boundary edge twice in total influence.” Interpreted literally for the chosen class it produces $I_{\rm bad}=(e+2b)/N=I+e/N$. It agrees with the truth exactly when $e=0$. Constants with empty minority, a one-point set and either parity class all miss the error. An adjacent pair detects it. See [all four calculations](../extremal/NORMALIZATION.md).

Take $A=\{000,001\}$ with the last position the low bit. The sole internal edge is $000$–$001$. The four crossing edges are $000$–$010$, $000$–$100$, $001$–$011$ and $001$–$101$. The other seven edges are outside $A$. Thus $k=2$, $e=1$, $b=3\cdot2-2=4$, and
$$
 (I_0,I_1,I_2)=(0,4/8,4/8),\qquad I=1,\qquad
 I_{\rm bad}=(1+2\cdot4)/8=9/8.
$$
In integer mask order the Walsh numerators $8\widehat f$ equal $(4,0,-4,0,-4,0,-4,0)$. Therefore $p=\widehat f^{\,2}$ is uniform on $\{0,2,4,6\}$, so $H(p)=2$ bits and $I=(0+1+1+2)/4=1$. The sign ratio is $2$, whereas the erroneous denominator would return $16/9$.

## The angular comparison

Let $C_*$ denote the supremum of $H(p_f)/I(f)$ over nonconstant signs across all finite cubes. Let $C_J$ denote the supremum of $H(q_1)/J$ over unit-vector fields with positive angular cost, where
$$
 q_l(S)=\|\mathbb E_x\chi_S(x)u(x)^{\otimes l}\|^2,\qquad
 J=\frac1\pi\sum_i\mathbb E_x \arccos\langle u(x),u(x\oplus e_i)\rangle .
$$
Take orthonormal $e_0,e_1$ in the **output** space and set
$u(x)=\cos(\theta/2)e_0+\sin(\theta/2) f(x)e_1$. Equal signs have angle zero, opposite signs angle $\theta$ for $0\le\theta\le\pi$. Orthogonality gives
$$
 J=(\theta/\pi) I(f),\quad
 q_1=(1-\alpha)\delta_0+\alpha p_f,\quad
 \alpha=\sin^2(\theta/2).
$$
At $\theta=2\pi/3$, the two vectors are $(1/2,\pm\sqrt3/2)$ with inner product $-1/2$. Thus $\alpha=3/4$ and $J=2I/3$. Entropy concavity and $H(\delta_0)=0$ give
$$
 \frac{H(q_1)}{J}\ \ge\
 \frac{3/4}{2/3}\frac{H(p_f)}{I(f)}
 =\frac98\frac{H(p_f)}{I(f)} .
$$
For each nonconstant sign concavity here is strict because $p_f\ne\delta_0$. The non-strict comparison of suprema $C_J\ge(9/8)C_*$ holds in the extended sense. $C_J>C_*$ follows if $C_*<\infty$, using $C_*>0$. The statement neither bounds $C_*$ from above nor asserts that $9/8$ is the optimal multiplier. The [fixed-angle refinement](ANGLES.md) explains the dependence on the angle.

For the same adjacent pair, $q_1$ has masses $(7,3,3,3)/16$ on the four occupied labels. Its entropy in bits is $4-(7\log_2 7+9\log_2 3)/16$. Here $J=2/3$, the **quadratic** cost $\sum|S|q_1(S)=3/4$, the **chord** cost $V=\sqrt3/2$, and the **binary partition** cost for orthogonal labels is $I(Q)=1/2$. The actual first-power ratio is $(3/2)H(q_1)>9/4$. The number $9/8$ is a multiplier on the Boolean ratio in the displayed lower bound. Substituting the false influence into $J$ would give $3/4$ and lose the multiplier relative to the true Boolean ratio. A two-bit point has $e=0$, $I=1$, and gives exactly the same angular comparison. A constant has $J=I=0$ and is omitted from both ratios.

## Exact finite checks

[The saved run](trace.txt) uses direct integer character sums, complete ordered-pair kernels, rational costs and integer powers for the strict entropy comparison on all 65,814 signs through four bits. The kernel is $1$ or $-1/2$. For its third tensor power the calculation also checks $q_3=(7\delta_0+9p_f)/16$. For integer masses $w$ summing to $t$, $2^{tH(w/t)}=t^t/\prod_{w_j>0}w_j^{w_j}$. Consequently the entropy test with denominators $4N^2$ and $N^2$ compares the first power expression with the cube of the second.

On three bits the spurious formula fails on 188 of 256 signs. All 11 observed bins agree with the two saved direct streams and the stored minority masks after restoring complements. In particular all 12 adjacent pairs and their 12 negatives were kept. All 214 discarded signs and both constants were included in this check. No mask was excluded by a pruning inequality. The three-bit checks determine what was recorded, independently of any proposed upper bound. The new calculation did not rerun the large five- or six-bit scans. No unbounded-dimensional assertion follows from the finite run.

## What would have changed

[The separate counterfactual comparison](COUNTERFACTUAL.md) shows that using the bad expression would have discarded all 24 adjacent-pair signs at three bits. The stored screen kept them. It also gives a four-bit example where the substituted expression falls strictly below the actual Boolean ratio. The [mask ledger](three-bit.csv) preserves both decisions on all three-bit inputs.
