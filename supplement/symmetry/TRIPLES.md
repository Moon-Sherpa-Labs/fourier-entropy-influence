# Reduction to odd signs invariant on ordered triples

This is an exact asymptotic reduction for the FEI constant. It does not bound that constant. We use entropy in nats throughout. Write $I(f)=\sum_i\Pr[f(x)\ne f(x^{(i)})]$, $p_S=\widehat f(S)^2$ in the fair Walsh basis and $H(f)=\sum p_S\ln(1/p_S)$. The [edge normalization](../extremal/NORMALIZATION.md) applies. Write $C=\sup_f H(f)/I(f)$ over nonconstant signs of arbitrary finite dimension, possibly infinite.

## 1. Statements

Fix a nonconstant sign $f$ of $n$ inputs, with influence $I>0$ and entropy $H$. For each fixed $z>0$ there are signs $B_N$ of $N=2^d+1$ bits, as $d\to\infty$, with all the following properties.

* $B_N(-x)=-B_N(x)$, and $B_N$ is invariant under the projective linear group of [SELECTOR](SELECTOR.md), transitive on ordered triples of distinct coordinates. In particular these signs are exactly balanced. Their Fourier laws have no even degrees. For each fixed degree of positive probability, the conditional inclusion probabilities of any one, two or three distinct directions are exactly the corresponding probabilities under a uniform set of that degree.
* With $a=3/\ln2$ they satisfy
$$
          \frac{I(B_N)}{\ln N}\to z+a,\qquad
          I_i(B_N)=I(B_N)/N \quad\text{for every }i.                 \tag{1}
$$
* If $S$ is sampled from their squared spectrum and $P_S=\widehat B_N(S)^2$, for every $\delta>0$,
$$
   \Pr\big[-\ln P_S<(zH/I+6-\delta)\ln N\big]\longrightarrow0.
                                                                    \tag{2}
$$
   In particular $\liminf H(B_N)/I(B_N)\ge (zH/I+6)/(z+a)$. The leading lower bound is on the surprise of typical labels and is not just an entropy contribution from a vanishing part of the spectrum.

Consequently a uniform bound $H(B)/I(B)\le L$ on such odd invariant signs in any fixed neighborhood of $I(B)/\ln N=z+a$, for all sufficiently large $N=2^d+1$, would give
$$
                   C\le\frac{(z+a)L-6}{z}.                         \tag{3}
$$
Even an upper bound on a fixed positive lower quantile of the surprise divided by $\ln N$ on these signs suffices by (2). For example if sets of at most $N^K$ Fourier labels carry at least a fixed positive mass for each such sign, then $zC+6\le K$. To see it, choose any seed with $zH/I+6>K$, take $\delta$ smaller than this gap, and split the proposed list at the threshold in (2). The atypical part has vanishing total probability and the rest costs at most $N^{K-zH/I-6+\delta}\to0$. The existence of a uniform polynomial-size list in this class has not been proved.

There is also an exact reduction preserving the ratio and concentration of degree and surprise when $I(B_N)/\ln N$ may diverge arbitrarily slowly. This is proved in [the companion note](CONCENTRATION.md).

## 2. Construction and overlap estimates

Put $m=\lfloor z\ln N/I\rfloor$. For sufficiently large $N$ it is positive. Use the group $G$, the number $M=2N(N-1)(N-2)$ of signed indices $j=(g,\sigma)$ and the word length $L_0=\lceil7\log_2 N\rceil$ of SELECTOR. Choose an ordered template of length $L_0+mn=O_{f,z}(\ln N)$ with overlap at most $R=13$ between distinct group images. The proof in SELECTOR §2 applies unchanged since the length remains $O(\ln N)$. Use the first $L_0$ positions of an image for the word $W_j$ and the remaining positions, denoted $U_j$, for $m$ successive data blocks $U_{j,b}$ each of length $n$. Put
$$
             F_j(x)=\sigma\prod_{b=1}^m f(\sigma x_{U_{j,b}}).
$$
Both orientations of a given image use the same ordered positions. When the lexicographically largest word has a unique index $j$, set $B_N=F_j$. Otherwise take the majority of all $N$ inputs. Reindexing proves invariance and negating all inputs exchanges the orientations and negates the chosen product. This proves the symmetry assertions, including the uniform one-, two- and three-position inclusion probabilities by counting ordered tuples after conditioning on the size. Specifically the probability for $l\le3$ fixed distinct positions at degree $k$ is $(k)_l/(N)_l$.

For fixed $u>2$ take a prefix length $k$ with $\lambda=M2^{-k}\in[u,2u]$ and use the prefix events $A_j$, count $D$ and tie event $\mathcal T$ of SELECTOR. A candidate is an index with its first $k$ bits positive. Call a near candidate one with at most one negative bit in that prefix, including candidates. The following facts use the limit $N\to\infty$ for **fixed** $f,z,u$.

1. The probability of fewer than two candidates is $O(1/u)+o(1)$ by (5) of SELECTOR and Chebyshev. Also $\Pr(\mathcal T)=O(1/N)$.
2. The probability that some candidate and a different near candidate have intersecting **full** templates is $o(1)$. Indeed opposite orientations of the same image cannot meet these two conditions at $k\ge3$. Only a fraction $O((\ln N)^2/N)$ of all ordered pairs have intersecting full templates by transitivity. For distinct images, the joint event has probability at most $(k+1)2^{R-2k}$ by fixing the exceptional bit or having none. Summing yields $o(1)$.
3. On a unique win the sensitivity $s_j(x)$ of the product $F_j$ on its data is typically $mI+o(m)$. More precisely at every fixed $\eta>0$ the probability of a unique win with $|s_j-mI|>\eta m$ tends to zero. Apart from $D=0$ the winner is one of the candidates. For each $j$ the event $A_j$ is independent of $s_j$, since its own data bits are disjoint from the word. A union bound therefore costs at most $2u$ times the weak-law error for a sum of $m$ independent copies of the single-seed sensitivity. The limsup of the remaining probability is at most $1/u$ by SELECTOR (6). Send $u\to\infty$ after $N\to\infty$. This argument also holds in mean after dividing by $m$ since $0\le s_j/m\le n$.

## 3. The first two products

On the event $\mathcal E$ that there are at least two candidates, no ties of words and no intersection in point 2 above, denote the top and second indices by $J_1,J_2$. We prove
$$
    \mathbb E[\mathbf1_{\mathcal E} F_{J_1} F_{J_2}]=o(1)
                  \quad\text{for each fixed }u.                    \tag{4}
$$
It is important that selection could in principle observe the data of either product through other words.

First use the event of at least two candidates and take the first two in lexicographic order, breaking any ties with a fixed ordering of the indices for this calculation. Replacing $\mathcal E$ by this event costs $o(1)$ at fixed $u$. Pairs of candidates with intersecting templates have total probability $o(1)$ by point 2. Fix an ordered pair $j,l$ with disjoint templates. To test that these are the top two candidates, temporarily omit from the comparison all **other** indices whose words touch $U_j\cup U_l$. Denote the resulting event of these two winning in order, both candidates, by $B_{jl}$. This event is independent of their two lists of data blocks and has probability at most $2^{-2k}$. Both products use disjoint data, so
$$
         |\mathbb E[\mathbf1_{B_{jl}}F_jF_l]|
                   \le 2^{-2k}|\mathbb E f|^{2m}.
$$
Its sum over ordered pairs tends to zero since $|\mathbb E f|<1$ and $\lambda$ stays bounded.

A change in the test requires a third candidate among the omitted indices. The sum of the error probabilities over all pairs is $o(1)$. Among ordered triples only a fraction $O((\ln N)^2/N)$ can have the third template intersecting one of the first two. Three candidates must have distinct group members, and their joint probability is at most $2^{3R-3k}$. Multiplying by $M^3$ and the fraction proves the estimate. This proves (4) without postulating independence given a win.

## 4. Influence of the selector and the products

For a unique winner define $\ell(x)$ to be the smallest prefix length that strictly separates its word from every other one. Use $\ell=0$ on ties. At fixed $u$,
$$
                     \mathbb E(\ell-k)_+=O((\ln N)/u)+O_u(1)+o(\ln N).
                                                                    \tag{5}
$$
Indeed on $D=0$ use $L_0$ and SELECTOR (6). Otherwise $\ell>k+j$ implies two candidates agree through position $k+j$. For each ordered pair of distinct images the first $k$ bits of the first word must be positive, and after exposing that word at least $k+j-R$ bits of the second word have specified values. Thus the probability after summing over pairs is at most $2^R\lambda^2 2^{-j}$. Sum the geometric bound, including $j=0$.

Call an edge stable if its endpoints have the same unique winner. The stable-edge contribution to $I(B_N)$ is $mI+o(\ln N)$. Indeed it is at most the mean of $s_j$ at unique winners. At each endpoint in $\mathcal E$ every flip in the winning data is stable. Such a flip does not change the winner's own word, cannot change the word of another candidate, and cannot create a candidate since any entering index was a near candidate intersecting the winner's template. Thus the lower estimate loses at most $mn\Pr(\mathcal E^c)=O_{f,z}((\ln N)/u)+o(\ln N)$ relative to that mean. Use point 3 and finally let $u\to\infty$.

At a vertex in $\mathcal E$ flip any of the first $k$ bits of its winning word. This removes the winner from the candidates, leaves the other candidates and all their words unchanged, and creates no new candidate. The runner-up wins and its product is unchanged by the flip. Each such unordered edge is counted exactly once by this procedure because the flipped position is outside the new winner's template. Consequently the oriented contribution of these changing edges, divided by $2^N$, is
$$
 2k\Pr(\mathcal E,\ F_{J_1}\ne F_{J_2})
       = k[\Pr(\mathcal E)-\mathbb E\mathbf1_{\mathcal E}F_{J_1}F_{J_2}].
$$
This is $k+O(k/u)+o(k)$ by (4).

Other unstable edges contribute at most
$$
   2N\Pr(\mathcal T)+2L_0\Pr(\mathcal E^c)+2\mathbb E(\ell-k)_+ .
$$
To see it, a change between unique winners must flip a position in the separating prefix at one endpoint. If both prefixes were unchanged, compare through the shorter prefix, which gave strict separation at its own endpoint. The two winners could not reverse their order. Charge to that endpoint. A charge to a first-$k$ position at a good endpoint was already counted, leaving only the displayed terms, including all edges touching ties. This upper bound is $O((\ln N)/u)+o_u(\ln N)$ by (5). Sending $u$ to infinity after $N$ and using $k/\ln N\to3/\ln2$ proves (1).

## 5. Where the entropy comes from

Fix $u>2$ and truncation order $l$ in SELECTOR §5. In the expansion of its multipliers $a_j$, keep only sets of competitors whose word supports do not touch $U_j$. Call the new multipliers $a'_j$. This condition is deterministic given the indices. A discarded product can be nonzero only if some candidate and another candidate have intersecting templates. Its total error in absolute value at any input is bounded by $D\sum_{i=0}^l\binom Di$. Thus the discarded sum times the original signs tends to zero in $L^2$ by Cauchy–Schwarz, the bounded moments of $D$ and point 2. The new multipliers are independent of their own data. They satisfy
$$
         a'_j=0\text{ off }A_j,\quad
         |a'_j|\le \mathbf1_{A_j}(l+1)(1+D)^l,\qquad
                   \|\widehat {a'_j}\|_\infty\le C_{u,l}/M .        \tag{6}
$$
For the last estimate $\mathbb E[\mathbf1_{A_j}(1+D)^l]$ is the same for all indices by the action of $G$ and global sign change on the candidate counts. Sum over $j$ and use (5) of SELECTOR.

In $F_j$ retain only labels of degree at least $mI/2$ and squared mass at most $e^{-m(H-\eta)}$, where $\eta>0$ is fixed. Call this projection $Q_j$. Its error in squared norm tends uniformly to zero by the weak law for products applied to spectral degree and surprise, with no change from the input or output signs. We claim
$$
                   \left\|\sum_j a'_j(F_j-Q_j)\right\|_2=o(1).     \tag{7}
$$
This does not follow by naïve summation of vanishing errors over $M$ choices. Pointwise Cauchy–Schwarz on the at most $D$ nonzero entries bounds the square by
$$
           (l+1)^2\sum_j \mathbf1_{A_j}(1+D)^{2l+1}|F_j-Q_j|^2 .
$$
For each fixed $j$ and integer $b\ge0$ we have the uniform conditional bound
$$
       \mathbb E[\mathbf1_{A_j}(1+D)^b\mid x_{U_j}]\le C_{u,b}/M .
$$
Expand into tuples containing $j$ and $p\le b$ other distinct indices, grouping repetitions. Opposite orientations cannot both be candidates. For each tuple the prefix constraints off $U_j$ involve at least $(p+1)k-R\binom{p+1}{2}-pR$ distinct bits, since $j$ has no prefix bit on its own data and each competitor can have at most $R$ there. Thus its conditional probability is at most a fixed multiple of $2^{-(p+1)k}$. There are $O_b(M^p)$ tuples. This proves the conditional bound. Since $F_j-Q_j$ depends only on $U_j$, summation now proves (7).

Define $B'=\sum_j a'_j Q_j$. For any prescribed positive accuracy one may choose $u$, then $l$ large enough that $\limsup_N\|B_N-B'\|_2$ is below that accuracy. This follows from SELECTOR (8), the discarding estimate and (7). Moreover, for large $N$ each coefficient of $B'$ can come from **at most one group image**. In a nonzero term from $j$ the label uses at least $mI/2$ positions of $U_j$, since $a'_j$ has no dependence on $U_j$. The whole label lies in the union of the template of $j$ and at most $l$ competitor words. For any different group image it contains at most $(l+1)R$ positions in that image's data, including when the other image is itself a competitor since the competitor uses only its word. This is smaller than $mI/2$ for large $N$. The two opposite orientations on the **same** image can both contribute, so the precise conclusion is uniqueness of the group image with at most two signed indices. Using the product formula on disjoint input sets and (6) gives
$$
             \|\widehat{B'}\|_\infty
                 \le 2 C_{u,l} M^{-1} e^{-m(H-\eta)/2}.             \tag{8}
$$
Now take the labels in (2). There are at most $N^{zH/I+6-\delta}$ of them since their masses sum to at most one. Their squared mass in $B'$ tends to zero by (8) on taking $\eta>0$ small enough that $z\eta/I<\delta$. The $L^2$ triangle inequality and Parseval, followed by taking the approximation accuracy arbitrarily small, prove (2). For nonnegative surprise, (2) gives the lower bound on mean entropy by first fixing $\delta$ and then letting it decrease to zero. This proves the assertions in §1.
