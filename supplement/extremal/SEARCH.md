# Small-cube search, coverage and retained records

Read [the edge correction](NORMALIZATION.md), [the derivation and equality cases](PRUNING.md) and [the discrepancy ledger](DISCREPANCIES.md) first. These implementations serve as computational cross-checks. There is no independent human or proof-assistant certification of this calculation.

## Results

The comparison target is the ratio of a sign differing at one vertex from a constant. In the finite ranges evaluated, all the signs tying or beating this ratio were exactly those point flips and their global negatives. For $n=1$ the two descriptions duplicate one another. At $n=0$ there is no ratio. The resulting finite maximum in dimension $1\le n\le6$ is
$$
 \frac{h_2(4(N-1)/N^2)+(4(N-1)/N^2)\log_2(N-1)}{2n/N},
 \qquad N=2^n .
$$
This is a finite computational result with the coverage distinctions below. The displayed decimals have no role in selecting a winner.

| $n$ | All truth tables | Kept nonconstant signs | Discarded by the bound | Maximizing signs | Maximum in bits, rounded |
|---:|---:|---:|---:|---:|---:|
| 0 | 2 | 0 | 0 | — | — |
| 1 | 4 | 2 | 0 | 2 | 0 |
| 2 | 16 | 12 | 2 | 8 | 2 |
| 3 | 256 | 40 | 214 | 16 | 2.9558895823 |
| 4 | 65,536 | 144 | 65,390 | 32 | 3.4024755512 |
| 5 | 4,294,967,296 | 4,624 | 4,294,962,670 | 64 | 3.6237403997 |
| 6 | 18,446,744,073,709,551,616 | 2,633,124 | 18,446,744,073,706,918,490 | 128 | 3.7397640179 |

The remaining two tables at every dimension are the constants. The ratios in this range increase with $n$. This last comparison can also be made by exact products of integer powers. There is no inference about the maximizers in higher dimensions. In particular a point flip always has ratio at most four. Indeed $-(1-\epsilon)\log_2(1-\epsilon)\le\epsilon/\ln 2$ and its other coefficients give $(2n-2)\epsilon$ bits, with $\epsilon=4(N-1)/N^2$. This is below the [known general lower bounds](https://teorth.github.io/optimizationproblems/constants/71a.html). A proof that relies on point flips remaining optimal in every dimension would fail.

## Which tables were actually checked

**Dimensions zero through five.** Both direct C++ sweeps visit every truth table, with no size or edge exclusion when computing the score. For $n\ge1$, split a table into its ordered low and high halves. Each half has $2^{n-1}$ entries. Run over every ordered pair of half tables, exactly once. For a fixed frequency on the other bits, let $a$ and $b$ be the two integer half-table character sums. The two full sums are $a+b$ and $a-b$. This computes the entire Walsh score by small lookups. The cut is obtained by counting unequal values on each undirected edge inside each half and adding the Hamming distance of the halves. Both signs of the table are visited. The zero-dimensional branch records the two constants directly.

The [strengthened program](direct.cpp) additionally checks the squared norm and weighted squared norm of the Walsh numerators on every table. Its three nonnegative integer sums fit in a 64-bit word. For $n\le5$, $\sum a_S^2=N^2\le1024$ and $\sum |S|a_S^2\le nN^2\le5120$ by Parseval, so the two low 13-bit fields cannot carry. The scaled entropy sum in the high field is below $2^{28}$ even using the per-term check in the code. Both endpoints of a cut edge contribute to influence. The [baseline](baseline/direct-before.cpp) has separate edge counts and score lookups. Its saved records and the strengthened output agree.

In addition to scoring every table the direct program writes counts for each size and boundary pair, two witness masks in each pair, and each minority mask with internal-edge deficit zero or one. The verifier checks that this latter range contains every possible survivor through five dimensions. The list is selected independently of the entropy cutoff. Filtering it by the ledger gives precisely the original sorted lists. Direct counts of discarded tables also match in every size class.

**Dimension six.** There was no unpruned sweep of $2^{64}$ tables. The result in this dimension uses [the proven screen](PRUNING.md) and the following cross-checks.

1. Recursive generation from the deficit identity gave 1,316,568 minority masks, including both members of each balanced complementary pair. Global negatives at strictly smaller sizes account for the remaining kept signs.
2. [The other implementation](six.cpp) scanned all $2^{32}$ five-bit masks to compute half sizes and internal-edge counts directly by bit operations. It kept the half bins capable of contributing. If the total size is $k=i+j$, the halves have $a,b$ internal edges and the required minimum is $m_k$, then $a+b+\min(i,j)\ge m_k$ is necessary. In particular $a\ge m_k-P(j)-\min(i,j)$, and symmetrically for $b$. No participating bin can be omitted by that preliminary test. Each ordered pair of remaining bins that passes the necessary test is joined by checking the exact overlap of the masks. The result is unique by ordered splitting into halves. Its sorted list agreed **byte for byte** with the first implementation. The two implementations share the edge threshold, which was checked separately.
3. Without using that threshold to omit scores, the same program also added vertices in increasing order for every minority set of sizes one through six. This gave $\sum_{j=1}^6\binom{64}j=83,278,000$ direct cases. The signs for their complements have identical squared spectra and cuts. The 49,456 retained masks in this range were exactly the ones from the ordered-pair enumeration. All remaining six-bit coverage relies on the screening proof.
4. Every retained table was scored with integer Walsh numerators and the denominator bounds below by two implementations. The C++ program checks the norm and energy against the graph count. The [Python verifier](verify.py) recomputes the transform from the saved masks with NumPy integer arrays and checks all dispositions by the resulting energy.

## Certified comparisons in the finite code

Let $a_S=N\widehat f(S)$ and $w=a_S^2$. For $w>0$ the [direct runner](run_direct.py) computes
$$
  l(w)=\lfloor 4096\log_2(N^2/w)\rfloor
$$
by taking the integer bit length of $\lfloor(N^2)^{4096}/w^{4096}\rfloor$ minus one and checking both bounding powers. Put $L=\sum_{w>0}w l(w)$. Then $L\le4096N^2 H<L+N^2$. The omitted mass at zero contributes exactly zero. For $J=N^2 I$ and point quantities $L_0,J_0$ a strict inequality $(L+N^2)J_0<L_0J$ certifies a smaller ratio. The largest possible products here fit in unsigned 64-bit arithmetic even in dimension six. All other cases go to a separate exact comparison. The two-point dimension $n=1$ has $L_0=0$ and retains the nonconstant ties.

The second scorer uses analogous $65536$-scale bounds from rational series, checking the error interval of each coefficient price. For any unresolved comparison, $N^2H$ is the sum $N^2\log_2(N^2)-\sum_{w>0}w\log_2 w$. Cross-multiply by $J$ before comparing. The [verifier](verify.py) encloses each logarithm by scaling its argument to $x\in[1,2]$, using $z=(x-1)/(x+1)$ and the first 25 terms of twice the positive series for $\operatorname{atanh}z$. The remaining tail is bounded by $2z^{51}/(51(1-z^2))$ because $0\le z\le1/3$. Divide by an outward enclosure for $\ln 2$. All interval operations use rational or integer arithmetic. If zero remains in a difference interval, prime exponents of the positive integer arguments are combined to verify exact equality. The code fails on a nonzero unresolved difference. No unverified logarithmic equality is accepted.

The [screen](screen.py) used integer-power comparisons. The verifier independently expanded the cap and point benchmark for **every** $0\le e\le P(k)$ at every $1\le k\le N/2$, $1\le n\le6$. Of the 1,395 bins, including unattainable ones, exactly two gave equality of the upper bound with the benchmark. Both were kept.

## Lossless record of decisions

* [classes.csv](records/classes.csv) gives all 63 nonconstant size classes. Every minority mask with $0\le e\le$ the recorded maximum discarded value is discarded, and the rest through the sharp maximum are kept. A maximum of $-1$ means none are discarded. An empty comparison field means that the associated range is empty. A size class counts signs with factor two except at a tie.
* [observed.csv](records/observed.csv) adds actual counts, cut sizes and the first and last mask in every occupied size and edge bin through five bits. [index.json](records/index.json) lists complete counts and the uncompressed mask digests. The discarded signs are preserved by an exact membership rule and as the complement of the kept nonconstant list. There is no text dump of $2^{64}$ masks.
* The kept files use unsigned little-endian masks in increasing order. The width is $\max(1,N/8)$ bytes, rounded up. Bit $t$ is one when the sign at vertex $t$ is negative. For a strictly larger negative class, complement the whole mask to look up its smaller class. Both orientations are stored when balanced. [point-ties.json](records/point-ties.json) includes every actual maximizing sign and its negative.
* [verification.txt](records/verification.txt) and [six-cross.txt](records/six-cross.txt) contain coverage and comparisons. The compressed direct streams include the independent near-threshold and edge lists. [The discrepancy ledger](DISCREPANCIES.md) preserves the reporting error and the unrelated failed interference checks.

For example, the following local command classifies the adjacent pair at vertices zero and one in dimension three. The command reads no private data or network resource.

~~~sh
python3 -B disposition.py inspect 3 0x3
~~~
