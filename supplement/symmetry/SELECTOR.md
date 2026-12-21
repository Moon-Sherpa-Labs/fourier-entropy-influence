# An exactly balanced selector with symmetry on ordered triples

Use $N=2^d+1$, with $d$ tending to infinity. All inputs are independent fair signs. The group below is transitive on ordered triples of distinct coordinates. It has order $N(N-1)(N-2)$, so the word “symmetric” here does not mean invariance under every permutation. We construct selectors with few changes on cube edges and quantify the errors from matching and tying words. All logarithms are natural except $\log_2$.

## 1. The group

Use the projective line over the field of $q=2^d$ elements. To recall existence, take a splitting field of $X^q-X$ in characteristic two by successively adjoining roots of irreducible factors. The derivative is $-1$, so the $q$ roots are distinct. They form a field by the $q$th power identities for sums, products and nonzero inverses. The projective line consists of the one-dimensional subspaces of this field's two-dimensional vector space. It has $N=q+1$ points.

Let $G$ be the permutations induced by invertible linear maps on these lines, with scalar multiples identified. Given any ordered triple of distinct lines, select representatives of the first two as a basis. A representative of the third has both basis coordinates nonzero, so rescale the two basis elements to make it their sum. The resulting basis is unique up to simultaneous scalar multiplication. Mapping such bases to each other therefore maps any ordered triple to any other by one unique group member. In particular $|G|=N(N-1)(N-2)$ and a nonidentity permutation fixes at most two points.

## 2. A short ordered set with small overlaps

Put $L=\lceil 7\log_2 N\rceil$. For all sufficiently large $N$ there is a tuple $T=(t_1,\ldots,t_L)$ of distinct coordinates such that
$$
          |gT\cap hT|\le R=13\qquad(g\ne h\in G),                  \tag{1}
$$
where the intersection uses the underlying sets. Choose the underlying set uniformly. For any fixed $\rho\ne1$ with $|T\cap\rho T|\ge14$, at least twelve nonloop arrows $i\to\rho(i)$ have both endpoints in $T$. Each chosen arrow rules out at most three arrows including itself when insisting on disjoint endpoints, because the relation is a permutation. Thus four vertex-disjoint arrows exist. There are at most $N^4$ ordered choices and the probability of containing their eight endpoints is at most $(L/N)^8$. A union bound over fewer than $N^3$ permutations gives failure probability at most $L^8/N\to0$. Apply this with $\rho=g^{-1}h$. Any ordering of a successful set suffices. The proof is asymptotic and makes no claim about small $N$.

## 3. The signed words and an edge bound

Write $\mathcal J=G\times\{+1,-1\}$ and $M=2|G|$. Form the length-$L$ words
$$
        W_{(g,\sigma)}(x)=\big(\sigma x_{g(t_1)},\ldots,
                                              \sigma x_{g(t_L)}\big).
$$
Compare lexicographically with $+1$ larger. Under a permutation by $h\in G$ the indices are merely reindexed by left multiplication on the group factor. Under global negation the two signs on every index exchange roles. Denote by $Z$ the second component $\sigma$ of the unique maximum, using the majority of all $N$ inputs if the maximum is tied. It is a sign invariant under $G$, is odd under $x\mapsto-x$, and is exactly balanced since $N$ is odd.

Let $\mathcal T$ be the event of some pair of equal words. Opposite orientations of the same group member cannot agree. For distinct group members condition on the first word. At least $L-R$ entries of the second are fresh independent bits, so
$$
                \Pr(\mathcal T)\le M^2 2^{R-L}=O(1/N).             \tag{2}
$$
Call a cube edge unstable if either endpoint has a tied maximum or the two unique maxima have different indices. Its total oriented count divided by $2^N$ is at most
$$
                       2L+2N\Pr(\mathcal T).                       \tag{3}
$$
Indeed when both winners are unique and different, at least one winning word was changed by the flip. Otherwise their strict relative order could not reverse. Charge the unordered edge to an endpoint whose winning word uses the flipped coordinate. At most $L$ such charges occur per vertex. Edges incident to ties can be charged to their tied endpoint, at most $N$ per such vertex. Doubling the unordered count proves (3), also an upper bound on $I(Z)$. This uses [the edge convention](../extremal/NORMALIZATION.md).

## 4. Counts of successful prefixes

For $1\le k\le L$ let $A_j$ be the event that the first $k$ entries of $W_j$ are all positive, let $D=\sum_{j\in\mathcal J}\mathbf1_{A_j}$ and $\lambda=M2^{-k}$. The subcube $A_j$ has probability $2^{-k}$. From (1),
$$
    \mathbb E D=\lambda,\qquad
    \mathbb E D(D-1)\le 2^R\lambda^2.                               \tag{4}
$$
For each fixed integer $a\ge1$, as $N\to\infty$,
$$
                  \mathbb E(D)_a=(1+o(1))\lambda^a,\qquad
             (D)_a=D(D-1)\cdots(D-a+1).                           \tag{5}
$$
To prove this consider ordered tuples of distinct signed indices. For a random pair of independently uniform indices the chance of intersecting prefix supports is at most $k^2/N$, by transitivity. Thus all but an $o(1)$ fraction of the $M^a$ tuples have disjoint prefix supports and contribute $2^{-ka}$ apiece. Among the remaining tuples counted in the factorial moment, opposite signs of the same group member give probability zero. With distinct group members, the number of distinct constrained bits is at least $ka-R\binom a2$. Hence even these tuples cost at most a constant depending on $a$ times $2^{-ka}$ apiece. This yields (5) uniformly in $k\le L$ for fixed $a$. The constants are not asserted uniform when $a$ grows.

If $\lambda$ stays in a fixed bounded interval, (5) implies that every fixed polynomial in $D$ has expectation within $o(1)$ of its expectation under a Poisson variable of mean $\lambda$. Expand in falling factorials and use the defining Poisson series. In particular when $\lambda\in[u,2u]$ for fixed $u>0$, Chebyshev gives
$$
                 \Pr(D=0)\le 1/u+o(1).                             \tag{6}
$$
We only use fixed moments with $N\to\infty$ first.

## 5. Approximating an arbitrary choice of products

Let $F_j(x)$ be any signs. On a unique maximum at index $j$ output $F_j$, and on a tie use any sign. Denote the result by $B$. The following approximation holds for every $\epsilon>0$, with no independence assumed between the $F_j$ and the words. For all sufficiently large $N$ there is
$$
        B'=\sum_j a_j F_j,\qquad
        \|B-B'\|_2\le\epsilon,\qquad
        \sum_j\|\widehat a_j\|_1\le N^{C_\epsilon}.                  \tag{7}
$$
Moreover, before combining terms with the same $j$, each multiplier depends on at most $C_\epsilon\ln N$ individual bits.

Choose $u$ large and fixed, then $k$ with $\lambda\in[u,2u]$, possible at all large $N$. For a candidate $j$ let $d_j$ count other candidates whose full word is strictly larger. For an integer $l\ge1$ put
$$
       a_j=\mathbf1_{A_j}\sum_{i=0}^l (-1)^i\binom{d_j}{i}.
$$
When $d_j=0$ the sum is one. Otherwise its absolute value is $\binom{d_j-1}{l}$ by cancellation of Pascal's recurrence, zero when $d_j\le l$. If $D>0$ a maximum must be a candidate. Therefore
$$
       |B-B'|\le \mathbf1_{\{D=0\}}
           +(D+1)\mathbf1_{\mathcal T}+D\binom{D}{l}.               \tag{8}
$$
This also permits several candidates tied for the maximum. The first term has small squared expectation by (6). The second tends to zero in $L^2$ by (2), Cauchy–Schwarz and the bounded fourth moments in (5). For fixed $u,l$ the squared expectation of the last term differs by $o(1)$ from the Poisson polynomial expectation. For a Poisson random variable $Y$ of mean at most $2u$, $Y^2\binom{Y}{l}^2\le Y^2 4^Y\mathbf1_{\{Y\ge l\}}$, whose expectations tend uniformly to zero by the convergent majorant series $\sum_{j\ge l} j^2(8u)^j/j!$. Choose $u$ first, then $l$ large enough, then $N$ large enough. The $L^2$ triangle inequality proves the error estimate.

Expand each binomial term as a sum over sets of competitors. Each summand with its candidate indicator depends on at most $(l+1)L$ bits and takes values in $\{0,\pm1\}$. Its Fourier $\ell^1$ norm is at most $2^{(l+1)L/2}$ by Cauchy–Schwarz and Parseval. There are at most $(l+1)M^{l+1}$ summands overall. These are polynomial bounds at the chosen fixed $l$, proving (7). It would not suffice to argue from small individual mask errors when there are a growing number of possible winners. Inequality (8) controls the combined error directly.
