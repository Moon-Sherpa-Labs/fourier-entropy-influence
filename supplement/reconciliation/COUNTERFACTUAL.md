# What the mistaken denominator would have changed

The [trace](TRACE.md) distinguishes the correct angular comparison from the failed count on the input graph. Here we test the arithmetic consequence of inserting $I'=(e+2b)/N$ in both occurrences of the sign influence in the earlier screen. We run this deliberately invalid calculation only as a negative control. **No historical decision is changed.**

## The valid inequality and its domain

For a nonconstant sign choose a minority class of size $k$, $1\le k\le N/2$, and let $e,b$ be its undirected internal and crossing counts. Put $I=2b/N$, $\epsilon=4k(N-k)/N^2$ and
$$
       U(k,t)=h_2(\epsilon)+n\epsilon h_2(t/(n\epsilon)).
$$
The probability of a nonempty spectral label is $\epsilon$. Conditional on that event the sum of membership probabilities is $I/\epsilon$. The chain rule, subadditivity and concavity of binary entropy therefore give $H/I\le U(k,I)/I$ in bits. The input must be the true first moment. See [the original proof and equality cases](../extremal/PRUNING.md). For $0<t<n\epsilon$ the derivative of $U(k,t)/t$, multiplied by $t^2$, is $n\epsilon\log_2(1-t/(n\epsilon))-h_2(\epsilon)<0$. Both $I$ and $I'=I+e/N$ are in the domain since $I'\le2nk/N\le n\epsilon$. Inserting $I'$ can therefore lower the computed cap. Strict decrease does **not** preserve its validity as an upper bound after this substitution.

## Three bits, with exact comparison

For an adjacent pair $I=1$, $I'=9/8$, $\epsilon=3/4$. The one-point benchmark has $I_0=3/4$ and spectrum $(9,1,1,1,1,1,1,1)/16$. The historical rule keeps ties. We have
$$
 \frac{U(2,9/8)}{9/8}
 =\frac89\left[h_2(3/4)+\frac94\right]
 < \frac{4-(9/16)\log_2 9}{3/4}
 < h_2(3/4)+\frac94 h_2(4/9)=U(2,1).
$$
The three values are approximately $2.721136$, $2.955890$ and $3.041199$. For an exact check put $F(w)=(\sum w)^{\sum w}/\prod_{w_i>0}w_i^{w_i}$ for integer weights. Write
$$
 P=F(36,4,4,4,4,4,4,4),\quad
 R=F(16,48)F(64,80),\qquad R'=F(16,48)F(72,72).
$$
The base-two logarithms are 64 times the benchmark entropy, true cap and corrupted cap respectively. The strict comparisons are $(R')^2<P^3$ and $P^4<R^3$. [The checker](shadow_checks.py) evaluates both by exact rational arithmetic. It then compares both decisions for every sign on three bits. All 24 adjacent-pair signs would change from keep to discard, and only those 24. The actual ratio is $2$, so this example distinguishes search decisions, without witnessing a failed upper bound by itself.

## An actual upper-bound failure at four bits

Let $f(x)=(-1)^{x_1x_2+x_3x_4}$ in binary notation. Its Walsh magnitudes are all $1/4$ by the two-bit product, so $H=4$, $I=2$ and $H/I=2$. Directly each bit has influence $1/2$ because changing it flips the sign precisely when its paired bit is one. The minority set has size six, boundary sixteen and four internal edges. Thus $I'=36/16=9/4$, $\epsilon=15/16$ and
$$
 \frac{U(6,I')}{I'}\le\frac49\left(h_2(1/16)+\frac{15}4\right)
                   <\frac{17}9<2 .
$$
The entropy bound $h_2(1/16)<1/2$ follows from $15^{15}>2^{56}$. This disproves the proposed use of the incorrect denominator without relying on enumeration. The counterexample concerns an auxiliary estimate. It has a small Boolean ratio.

## Results and preservation

The [direct comparison](invalid_checks.py) visits all nonconstant signs through dimension four and compares actual ratios to both estimates by integer powers. The valid cap has zero violations. The false one has zero through three bits and [10,368 violations on four bits](violations.csv). All failing masks, sizes and oriented counts are stored. An early exploratory diagnostic overflow occurred when converting a large rational to floating point after a strict comparison had succeeded. The final [record](invalid.txt) uses no floating point.

The [counterfactual check](shadow_checks.py) and [output](shadow.txt) compare with the preserved decisions. [Every three-bit mask](three-bit.csv) is included, including constants and discarded tables. [The retained classes](shadow.csv) give the signs of both comparisons for each represented triple $(n,k,e)$, including ties. Truth-table bit $x$ marks $f(x)=-1$. The old minority-mask streams and their digests remain in [the search archive](../extremal/records/index.json). Restoring complements only once recovers the retained signs.

| Bits | Recorded kept signs | Of those, lost using the false count | Would remain |
|---:|---:|---:|---:|
| 0 | 0 | 0 | 0 |
| 1 | 2 | 0 | 2 |
| 2 | 12 | 4 | 8 |
| 3 | 40 | 24 | 16 |
| 4 | 144 | 112 | 32 |
| 5 | 4,624 | 4,400 | 224 |
| 6 | 2,633,124 | 2,632,132 | 992 |

Through four bits every sign was checked directly. At five and six bits the new counts concern the stored retained masks and their complements. The five-bit counts were also compared to the stored complete direct bin counts. By monotonicity a previously discarded class cannot become a survivor under the substitution. No new sweep of all five- or six-bit signs was performed. The original [six-bit limitations](../extremal/SEARCH.md) still apply. None of these numbers was used to establish the validity of the screen or the angular factor.
