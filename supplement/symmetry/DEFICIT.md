# Entropy above the subcube value and the excess boundary

This argument resolves the **equivalence** left open in [INDICATORS §2](../vector/INDICATORS.md). Finiteness is still open here. In this note all entropies and logarithms are in **bits**, except for $\ln$. The scalar binary entropy is $h_2$.

Let $A$ be a nonempty set in the fair $d$-bit cube, $\mu=|A|/2^d$, $b=\log_2(1/\mu)$ and $X$ uniform on $A$. Let $S$ have law $\sigma(S)=\widehat{\mathbf1_A}(S)^2/\mu$. Write $h=H(S)$ and $w=\mathbb E|S|$. As in INDICATORS, put
$$
             D=2w-b,\qquad B=h-b .
$$
The boundary per point in $A$ is $2w$. The probability that flipping bit $i$ takes $X$ outside $A$ is $e_i=2\Pr(i\in S)$ and $H(X_i\mid X_{-i})=1-e_i$ by counting two-point fibers. Thus
$$
        D=H(X)-\sum_i H(X_i\mid X_{-i})\ge0,\qquad B\ge0
$$
by the entropy chain rule and $\sigma(S)\le\mu$. Zero $D$ means $X$ is a product, since taking any bit first gives $I(X_i;X_{-i})\le D$. Such a uniform set is a subcube and has $B=0$. A zero-dimensional cube causes no exception.

Denote the optimal universal sign FEI constant in bits by $C_b$ and let $K_*=\sup_{A:D>0} B/D$. We prove
$$
 \boxed{\displaystyle C_b/2\le K_*,
 \qquad C_b<\infty\ \Longrightarrow\
        K_*\le C_b/2+14\log_2(C_b+1)+46.}                          \tag{1}
$$
In particular finiteness of either constant implies finiteness of the other. We also prove **without FEI**, for $D>0$ and $x=\log_2(d/D)\ge0$,
$$
 \boxed{\displaystyle B\le D\,[\,x/2+12\log_2(x+2)+34\,].}          \tag{2}
$$
One consequence is $B=o(d)$ whenever $D=o(d)$. The logarithmic loss does not prove $B=O(D)$, especially when $D$ is sparse relative to the ambient dimension.

## 1. A mixed observation costs at most a multiple of the excess

For complementary coordinate sets $P,Q$, regard the uniform amplitude on $A$ as the vector $\mathbf1_A/\sqrt{|A|}$ in counting norm. Apply the orthogonal Walsh matrix on $Q$ alone, leaving $P$ in the original basis, and square entries. The resulting law has marginals $X_P$ and $S\cap Q$ by Parseval in each block. Given $X_P$, the other marginal conditionally is the normalized squared spectrum of the nonempty fiber $A_{X_P}$ on $Q$. In this joint experiment write $J(P,Q)=I(X_P;S\cap Q)$. We claim
$$
       J(P,Q)\le12\left[D-\mathbb E D(A_{X_P})\right].             \tag{3}
$$
The right side charges only the deficit lost upon fixing $P$.

Reveal $X_P$ in any order. At a given step condition on the previously revealed bits, so the current set is uniform on a nonempty fiber. Write $p\le1/2$ for the smaller marginal probability of the next bit $i$, $q$ for its probability of being free given **all** other bits of this fiber, $e=1-q$, and $g=h_2(p)-q$. We have $q\le2p$, and
$$
            g\ge h_2(q/2)-q\ge e(1-e).                             \tag{4}
$$
Indeed $1-h_2((1-e)/2)$ has a power series with nonnegative coefficients on the even powers $e^{2j}$, $j\ge1$, summing to one at $e=1$. Integrate $\operatorname{atanh}(e)/\ln2$ or pass to the endpoint by continuity.

If $p=0$ the information at this step vanishes. If $0<p\le1/4$, then $h_2(p)\ge3p$ by concavity and $h_2(1/4)>3/4$. The information is at most $h_2(p)\le3g$. For $p\ge1/4$ and $e>1/2$, $g\ge h_2(1/4)-1/2>1/4$, enough since one bit costs at most one.

In the remaining case let $u,v$ be the two conditional laws of the observed Fourier label on $Q$. They have affinity $\sum_s\sqrt{u_sv_s}$ at least $q/(2\sqrt{p(1-p)})\ge q$. Indeed the normalized indicator vectors of the two slices have this inner product by counting common completions. Orthogonal transformation on $Q$ preserves it, and Cauchy–Schwarz when summing over unrevealed spatial bits only increases the affinity. The information contribution at this step is at most
$$
 \frac{p(1-p)}{\ln2}\sum_s\frac{(u_s-v_s)^2}{p u_s+(1-p)v_s}
 \ \le\ \frac{2}{\ln2}\sum_s(\sqrt{u_s}-\sqrt{v_s})^2
 \ \le\ \frac4{\ln2}e\ \le\ 12g .
$$
Zero denominators give zero. The first inequality uses $\ln y\le y-1$ in the two relative entropies to the mixture. The second follows by factoring the difference of squares and bounding the denominator from below by $p(u_s+v_s)$. The last uses (4) at $e\le1/2$.

By the chain rule the sum of the expected $g$ terms equals $H(X_P)-\sum_{i\in P}H(X_i\mid X_{-i})=D-\mathbb E D(A_{X_P})$. The information contributions sum to $J(P,Q)$. This proves (3). No classical joint measurement of a bit in both bases was assumed.

## 2. Splitting into small blocks

At a binary split into $U,V$, the expected sum of the two child deficits (on $U$ conditioned on $X_V$, and conversely) is
$$
             D-I(X_U;X_V).
$$
This follows by subtracting the unchanged sum of the fully conditioned one-bit entropies from $H(X_U\mid X_V)+H(X_V\mid X_U)$. Subadditivity of spectral entropy and (3) in both directions give
$$
 h(A)\le \mathbb E[h(A_{X_U})+h(A_{X_V})]
                                  +12[D+I(X_U;X_V)] .
$$
Iterate through $t$ levels of binary splits, giving a partition into $r=2^t$ blocks. Empty blocks are allowed. For block $Q$ let $A_Q'$ be its fiber after conditioning on $X_{Q^c}$. Expectations on the tree agree with conditioning directly by the chain rule. At each level the total expected deficit is at most $D$, and the total mutual information payment over all levels telescopes to at most $D$. Hence
$$
        h\le12(t+1)D+\sum_Q\mathbb E h(A_Q'),\qquad
        \sum_Q\mathbb E D(A_Q')\le D .                              \tag{5}
$$
Also $\sum_Q \mathbb E (2w(A_Q'))=2w$ by the same neighbor count. This is exact for any such partition.

Choose the block of each coordinate independently and uniformly. In each resulting nonempty fiber on its own block define $g_i,e_i$ as in §1 using the single-bit marginal and probability of a forced bit there. Denote by $\mathbb E'$ the combined expectation over blocks and conditioning. Then
$$
           G=\sum_i\mathbb E' g_i\le\frac{r}{r-1}D,\qquad r\ge2 .    \tag{6}
$$
For a proof let $\phi(s)$ be the expected entropy of $X_R$ when each index lies in $R$ independently with probability $s$. Differentiating its multilinear expression gives $\phi'(s)=\sum_i\mathbb E H(X_i\mid X_{R\setminus i})$, where the set in each summand is held fixed before taking the expectation. This is decreasing by conditioning. We have $\phi'(1)=\sum_i H(X_i\mid X_{-i})$, $G=\phi'(1-1/r)-\phi'(1)$ and $\int_0^1(\phi'(s)-\phi'(1))\,ds=D$. This proves (6). It is the variable-block version of the split used in [SUBCUBE](../vector/SUBCUBE.md).

## 3. Unconditional bound

For $g,e$ as in §1,
$$
      h_2(e/2)-e\le (g/2)\log_2(1/g)+3g .                           \tag{7}
$$
For $e\ge1/2$ use $1-e\le2g$. For $0<e\le1/2$, (4) gives $e-e^2\le g\le e$ and $e\le2g$. Use
$h_2(e/2)\le(e/2)\log_2(1/e)+(e/2)\log_2(2\exp(1))$.
In the first term retain $g/2$ with $\log_2(1/g)$ and charge the excess at most $(e^2/2)\log_2(1/e)\le e/2$. Since $\log_2(2\exp(1))<3$, after subtracting $e$ this proves (7). At zero the inequality holds by continuity.

For any fiber, subadditivity bounds its spectral entropy by the sum of $h_2(e_i/2)$. Take expectations in (5) and apply (7) and concavity to obtain
$$
           B\le[12(t+1)+1]D+(G/2)\log_2(d/G)+3G .
$$
Interpret the term with $G=0$ as zero. For $x=\log_2(d/D)$ use $G\log_2(d/G)\le Gx+D$, since $y\log_2(1/y)\le1$ for $y\ge0$. Choose $t=\lceil\log_2(x+2)\rceil$. Now $G\le2D$ and $Gx\le Dx+D$ by (6). Substitution proves (2).

## 4. Conversion of a sign bound

Suppose $C_b$ is finite. From [INDICATORS (1)](../vector/INDICATORS.md) every fiber has $h+b\le C_b w$. This also follows by testing the sign of high Cartesian powers of the fiber and taking the limit. For $0<\epsilon\le1/2$ split each fiber $A_Q'$ into directions $P$ with $e_i\ge\epsilon$ and the rest $R$. Spectral subadditivity charges $P$ at most $\sum_{i\in P}h_2(e_i/2)$. For $R$ use (3) inside the fiber and the sign bound on the further fibers given $X_P$. This yields
$$
 h(A_Q')\le\sum_{i\in P} h_2(e_i/2)+12D(A_Q')
                                  +\frac{C_b}2\sum_{i\in R} e_i .
$$
The split is deterministic for each given fiber. For $i\in P$, $h_2(e_i/2)-e_i\le g_i\log_2(6/\epsilon)$ by the elementary entropy bound in §3 and $e_i\le2g_i$ up to $1/2$, and by $1-e_i\le2g_i$ above $1/2$. For $i\in R$, $e_i\le g_i/(1-\epsilon)$ by (4). Thus (5) and (6) give
$$
       B\le [12(t+1)+13]D+
              \left[\log_2(6/\epsilon)+\frac{C_b}{2(1-\epsilon)}\right]
                                  \frac r{r-1}D .
$$
Here the extra one in $13$ comes from $2w-b=D$. Since $C_b\ge4$ by testing subcubes in INDICATORS, choose $\epsilon=1/(C_b+1)$, $t=\lceil\log_2(C_b+1)\rceil$. Then $r/(r-1)\le1+1/C_b$. In particular the last coefficient involving $C_b$ is at most $C_b/2+2$. Bounding the logarithm with $r/(r-1)\le2$ gives the upper inequality of (1).

For the other direction the graph $A=\{(x,y):y=f(x)\}$ has $b=1$, $D=I(f)$ and $B=H(f)/2$ by expanding $\mathbf1_A=(1+y f(x))/2$. This gives $C_b/2\le K_*$ with no finiteness hypothesis. It explains why the logarithm in (2) is a substantive open issue. Neither (2) nor the conditional conversion settles it.


## 5. Why the cost cannot simply telescope

For a binary partition $U,V$ one might hope for
$$
      B(A)\le \mathbb E[B(A_{X_U})+B(A_{X_V})]+K I(X_U;X_V)
                                                                    \tag{8}
$$
with a fixed $K$. This would telescope on any splitting tree since the mutual information is the drop in $D$. It is false even when **every** child has zero $B$.

Take two blocks of $r$ bits each, $m=2^r$, and $A=\{(x,y):x\cdot y=0\bmod2\}$. The density is $\mu=(1+1/m)/2$. The mutual information of the two spatial blocks is at most $2r-H(X)=b<1$. Every fiber is the whole cube or a parity hyperplane, with squared normalized spectrum respectively a point mass or a uniform pair. In each case $h=b$ on that fiber. On the full set the identity $\mathbf1_A=(1+(-1)^{x\cdot y})/2$ gives normalized probabilities $\mu$ at zero and $1/[2m(m+1)]$ on all $m^2-1$ other labels by summing over $y$ first. Hence
$$
             B(A)=h_2(\mu)+(1-\mu)\log_2(m^2-1)-b\sim r .
$$
The same example rules out bounding $J(U,V)$ by a multiple of spatial mutual information. Given nonzero $x$, the observed Fourier label on $V$ is uniform on $0,x$, while given zero it is always zero. The spatial probability of nonzero $x$ is $(m-1)/(m+1)$ with uniform conditional law on the nonzero values. Thus the nonzero observation probability is $(m-1)/(2(m+1))$ and the observation entropy grows as $r/2$, with conditional entropy at most one. The cost in (3) charges the loss on fixing one block, which can be much larger than the loss summed over both children.

This family is related to the bilinear sign in [BLOCKS](../extremal/BLOCKS.md). It does not contradict (1) or FEI. The parent has $2w=r m/(m+1)$, of the same order as its spectral entropy.
