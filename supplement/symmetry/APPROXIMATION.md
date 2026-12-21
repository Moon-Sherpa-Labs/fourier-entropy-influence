# A quantitative polynomial approximation to the selected product

This note proves the error and energy estimates used in [CONCENTRATION](CONCENTRATION.md) and [SPECTRUM](SPECTRUM.md). It also explains a comparison with independent words used in [the degree law](GEOMETRIC.md). For this refinement choose $L_0=\lceil14\log_2 N\rceil$ rather than the shorter length in [TRIPLES](TRIPLES.md). The proof of TRIPLES still applies since the length is $O(\ln N)$ and the tie bound improves. We take the selector, orientations, data functions $F_j$ and event of some tied full words $\mathcal T$ as there. Put $L=\ln N$. The estimates below are for sufficiently large $N$.

For the general approximation the words have the overlap property (1) of SELECTOR with $R=13$. The data list may overlap a word. Its union with the word has size at most $b=mn+L_0$. For the stronger version with disjoint tuples, when $mn$ is polylogarithmic, use the same bound $R$ for the whole templates and choose data positions disjoint from the word of their own image. This is possible since $b^8/N\to0$ in the random-set proof. We will indicate where the stronger assumption is used. Throughout $N$ is taken large for a fixed seed.

## 1. Prefix and degree of truncation

Take
$$
 u=200\ln L,\quad k=\lfloor\log_2(M/u)\rfloor,\quad
 r=\lceil200\log_2 L\rceil,\quad l=2\lceil 50u\rceil .
$$
Then $\lambda=M2^{-k}\in[u,2u)$, $k+r\le L_0$, $k/\ln N\to a=3/\ln2$, and $l,r=O(\ln L)$. Count all positive-prefix candidates by $D$ as before. A near candidate has at most one negative prefix bit. Let $D_1$ count near candidates including candidates. For each index $j$ let $d_j$ count other candidates strictly ahead of it using only the first $k+r$ positions. On tuples all of whose entries are candidates this comparison uses only the $r$ suffix bits. Define
$$
   Y=\sum_j F_j\mathbf1_{A_j}\sum_{i=0}^{l}(-1)^i\binom{d_j}{i}.    \tag{1}
$$
In the version with disjoint tuples, expand the binomial term over sets of $i$ competitors and omit every term where some two full templates intersect. Indices with opposite orientations on a single image have incompatible positive prefixes and contribute zero. Use $Y$ also for the version after omission when specified.

## 2. Uniform count bounds for the growing truncation

For integers $1\le p\le 10(l+2)$ the proof of SELECTOR (5) gives
$$
   |\mathbb E (D)_p-\lambda^p|
       \le \lambda^p O\big(p^2 k^2/N\big)(1+2^{R\binom p2})
       \le N^{-1+o(1)}.                                            \tag{2}
$$
Indeed at most $O(p^2 k^2/N)$ of all ordered choices intersect, including repetitions, whereas the tuples with distinct images have at most $R\binom p2$ repeated bit positions. This is uniform because $p=O(\ln\ln N)$ and $\lambda=O(\ln\ln N)$. For $D_1$ a direct bound for each fixed $p$ is
$$
          \mathbb E(D_1)_p\le[(k+1)\lambda]^p 2^{R\binom p2}.
$$
There are at most $(k+1)^p$ possible defective patterns and opposite orientations are incompatible for $k>2$. In particular $\mathbb E D_1^2=O((k+1)^2\lambda^2)$.

The expectation of a polynomial of degree $\le 10(l+2)$ whose monomial coefficients have absolute sum $N^{o(1)}$ differs from its expectation under a Poisson variable of mean $\lambda$ by $N^{-1+o(1)}$. To see this, the expansion of a power $x^j$ in falling factorials has nonnegative coefficients counting partitions of a $j$-set, with sum at most $\max(1,j^j)$. Apply (2) term by term. All polynomials used below meet these bounds. In particular $\mathbb E(1+D)^{8(l+2)}=N^{o(1)}$ by the same falling factorial expansion. For fixed $j$, $\mathbb E(1+D)^j=O_j((1+\lambda)^j)$.

Since $l$ is even, the alternating partial sum of $\binom Di$ through $i=l$ majorizes $\mathbf1_{\{D=0\}}$ by Pascal's identity. Comparing with the Poisson factorial moments and using the exponential Taylor remainder gives
$$
   \Pr(D=0)\le e^{-\lambda}+\lambda^{l+1}/(l+1)!+N^{-1+o(1)}
                                                         =O(L^{-200}).
$$
Here $j!\ge(j/e)^j$ by integrating $\ln x$ and $e\lambda/(l+1)<0.06$. Also
$$
                    \mathbb E D^4\binom Dl^4=O(L^{-150}).
$$
Indeed compare this polynomial to the Poisson expectation and bound that by
$\sum_{j\ge l} j^4(32eu/j)^j$, since $\binom jl\le 2^j$ and $\lambda\le2u$. The ratio $32eu/l$ is below $0.88$, and $l\ge20000\ln L$. The fourth-power polynomial has degree $4(l+1)$ and coefficient absolute sum $N^{o(1)}$ by expanding the products defining the binomial.

## 3. Approximation in norm and edge energy

Put $E=B_N-Y$. When $D=0$ the first term in the error bound is one. When there are candidates, a tie for top place in truncated comparisons can matter only if some two candidates agree on their suffix. This event $\mathcal B$ has probability at most $2^R\lambda^2 2^{-r}$ by exposing the first word and imposing the other candidate's prefix and suffix. As in SELECTOR (8),
$$
      |E|\le\mathbf1_{\{D=0\}}+(1+D)\mathbf1_{\mathcal B}
                 +D\binom Dl+(1+D)^{l+2}\mathbf1_{\mathcal C}.
$$
The final term is only needed for the omitted tuples. Here $\mathcal C$ is the event of two candidates with intersecting full templates. Under the stronger assumption $\Pr(\mathcal C)\le O(b^2/N)2^R\lambda^2=N^{-1+o(1)}$. To bound the sum of omitted absolute coefficients use $D\sum_{i\le l}\binom Di\le(1+D)^{l+2}$, for instance by encoding subsets by lists of length $l$ padded with a null symbol. By §2 and Cauchy–Schwarz on the exceptional events,
$$
          \mathbb E|E|^4=o(L^{-80}),\qquad
          \mathbb E E^2=o(L^{-40}).                                \tag{3}
$$
No boundedness of $Y$ independent of the candidate count was assumed.

For the edge energy $\mathcal D(E)=\sum_i\mathbb E |D_i E|^2$, with $D_i$ the half-difference, we claim
$$
                         \mathcal D(E)=o(b L^{-20})+o(L^{-20}).      \tag{4}
$$
First remove all edges incident to $\mathcal T$. Its probability is $O(N^{-8})$ by the longer words. Since flipping a bit preserves uniform measure, Cauchy–Schwarz bounds their cost by $O(N\sqrt{\Pr(\mathcal T)\mathbb E|E|^4})$. At the remaining edges with at least one endpoint having a candidate, a change in $E$ requires that the flipped position lie in the union of the full templates of the near candidates **at each endpoint**. Indeed a candidate present before or after the flip is near at both endpoints. If a candidate enters or leaves, its own prefix is touched. If the candidate set stays nonempty and unchanged, the winning product and all terms of $Y$ are computed on those templates alone. Thus the contribution is at most a constant times
$$
            b\,\mathbb E[D_1 |E|^2]\le
            b\sqrt{\mathbb E D_1^2\,\mathbb E|E|^4}=o(b L^{-20}),
$$
using $(v-w)^2\le2v^2+2w^2$. At edges with $D=0$ at both endpoints, $E=B_N$ there. A sign change requires a flip in the template of one of the two winners, either because the winner changes or because its product changes. Charge at most $b$ edges per vertex with no candidates. Their total cost is at most $2b\Pr(D=0)$. This proves (4).

The degree of $Y$ is at most $mn+(l+1)(k+r)$, and its support size is at most
$$
             (l+1)M^{l+1}2^{mn+(l+1)(k+r)} .
$$
Each expanded term uses only that many input bits in the exponent. The support count is by union and can overcount. None of these estimates invokes a small-cube search.

## 4. Where a comparison with independent words is sound

Assume the stronger template hypothesis. Let $X,X'$ be uniform inputs coupled with coordinate correlation $\rho\in[0,1]$ independently across positions. Compare $\mathbb E B_N(X)B_N(X')$ with the following ideal experiment. Give each **signed** index its own disjoint uniform word and data list and a noisy copy with the same coordinate correlation. Select the largest word and evaluate its product with the specified orientation. On a tie use any bounded sign. Under this independent experiment all prefix moment and norm estimates above apply with zero overlap between different indices, no deletion of tuples required. Each word may be multiplied by its orientation without changing its joint laws at the two inputs.

We claim that the two correlations differ by $o(1)$ uniformly for $\rho\in[0,1]$. Replace the true and ideal functions by their polynomials (1), valid by (3), Cauchy–Schwarz and the norm bound $\|Y\|_2\le1+o(1)$. In products of two expanded terms consider the union of their distinct signed indices. If the distinct signed indices in this union have disjoint full templates, their expectations are identical. This includes any signed index appearing in both terms, which uses its noisy pair. The contribution of all other terms is $o(1)$ in each experiment, as follows.

With $p$ distinct signed indices across the two terms there are at most $N^{o(1)}M^p$ ordered choices, since $p\le2(l+1)$ and the patterns of roles and identifications cost at most $\exp(O((l+1)\ln(l+2)))$. The fraction of tuples of distinct signed indices with conflicting templates is $O(p^2 b^2/N)$ by transitivity, including opposite orientations. Each expectation in magnitude is at most
$$
                         2^{-pk+O(Rp^2)} .
$$
Indeed require a positive prefix for each distinct index at one time at which it appears. Remove positions shared by distinct group images, losing at most $O(Rp^2)$ constraints. On remaining positions the two time samples are independent across positions. Opposite orientations of the same image at one time are impossible, while at different times the two specified opposite bits have probability $(1-\rho)/4\le1/4$ per position. A single constraint costs $1/2$. The ideal experiment has the simpler upper bound $2^{-pk}$. These bounds also cover a term omitted on the real side. Summing over $p$, use $(M2^{-k})^p=\lambda^p=N^{o(1)}$ to get total $N^{-1+o(1)}$. This proves the comparison. It does not assert mutual independence of the original words.
