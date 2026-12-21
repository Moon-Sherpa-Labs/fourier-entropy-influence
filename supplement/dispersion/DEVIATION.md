# Sharp order of the mean absolute degree deviation

Supplement to [the degree comparison](../lattice/DEGREE.md). Use bits. Define $p(u)$ as the inverse of binary entropy on $[0,1/2]$, for $0\le u\le1$, and
$$
       G(u)=\sqrt{p(u)(1-p(u))},\qquad G(u)=1/2\quad(u>1).
$$
There are two results. The first is an exact worst-case comparison to a uniform frequency law for arbitrary amplitudes with bounded spatial entropy. The second sharpens the previous order of the degree deviation for uniform indicators. Neither is an upper bound for the original entropy by a universal multiple of influence.

## 1. A sharp transport comparison by revealing input bits

Let $v$ be a unit vector in the Euclidean space indexed by $j$-bit words, with complex entries allowed. Let $X$ have probabilities $|v_x|^2$. Apply the unitary Walsh transform $U$ with matrix entries $2^{-j/2}(-1)^{s\cdot x}$. Let $S$ have probabilities $|(Uv)_s|^2$ and $T$ be uniform on all subsets of the $j$ coordinates. Then
$$
 \boxed{\quad
        \min_{\mathrm{couplings}}\mathbb E|S\triangle T|
                  \le j G(H(X)/j) .\quad}                          \tag{1}
$$
Take the bound as zero at $j=0$. For $j>0$ equality is achieved at every spatial entropy in $[0,j]$ by a product of identical one-bit vectors with nonnegative entries.

The function $G$ is increasing up to 1 and concave. Indeed at $p=p(u)$ in the interior, put $z=1-2p$. Then
$$
             G'(u)=\frac{\ln2}{2}
                \frac{z}{\sqrt{1-z^2}\operatorname{atanh}z}.
$$
As a function of $z$ the derivative on the right increases since the sign of its derivative is that of $\operatorname{atanh}z-z$. Thus $G'$ decreases with $u$. Continuing $G$ constantly above one preserves concavity.

Test against any 1-Lipschitz function $F$ in Hamming distance. Split on the first input bit into two unnormalized vectors with unitary transforms $a_s,b_s$ on the remaining bits. The two output weights at $s$ are $|a_s\pm b_s|^2/2$. Replacing the first frequency by a fair coin independent of the remaining label costs at most
$$
   \sum_s |F(0,s)-F(1,s)|\,|\Re(a_s\overline b_s)|
       \le \|a\|_2\|b\|_2=\sqrt{\Pr(X_1=0)\Pr(X_1=1)} .
$$
The remaining label has the mixture law of the two normalized children, weighted by their spatial probabilities. The test averaged over the fresh fair bit remains 1-Lipschitz. Iterate, omitting zero children. The total error is at most
$$
         \sum_{i=1}^j \mathbb E\sqrt{p_i(1-p_i)}
            \le j G\left(\frac{\sum_i\mathbb E h_2(p_i)}{j}\right)
            =j G(H(X)/j),
$$
where $p_i$ is the conditional chance of a one given the actual prefix. Finite transport duality as in [TRANSPORT §3](../lattice/TRANSPORT.md) proves (1). For the product with one-bit vector $(\sqrt{1-p},\sqrt p)$, the frequency bits have probability $1/2-\sqrt{p(1-p)}$ of a one. The difference of the expected degrees alone gives equality.

### Direct coupling, without transport duality

First sample a child according to its squared norm, then recursively couple its spectral tail $s$ to a uniform tail. Given $s$, the unconditional spectral chance of the first bit being a one is
$$
           \frac{|a_s-b_s|^2}{2(|a_s|^2+|b_s|^2)} .
$$
A tail with zero denominator cannot be drawn. Use a fresh common uniform number to sample this bit and an independent fair bit for the reference word by the two respective thresholds. The extra expected number of disagreements equals $\sum_s|\Re(a_s\overline b_s)|$, so the same recursion proves (1) constructively. The posterior formula uses the original two child amplitudes even though the sampled child already determined which tail coupling to use.

### Equality

For $j>0$ equality holds precisely for products of real unit one-bit vectors with a common smaller squared entry $p(H(X)/j)$, allowing bit swaps, either sign of each entry and an overall unit complex phase.

To prove necessity suppose $0<H(X)<j$. Then $G$ is strictly concave on $[0,1]$ by the derivative calculation. Equality requires Jensen equality in every ordering of the inputs, so each conditional bit entropy along each ordering is $H(X)/j$ at every positive prefix. In particular each marginal has this entropy. Thus the input bits are independent by equality in entropy subadditivity, and every word has positive mass.

Choose a real 1-Lipschitz test attaining the maximum difference of expectations by finite duality. In an ordering with bit $i$ last, the test on the final bit is its average over all other bits uniformly. The last step has a positive upper bound $\sqrt{p(1-p)}$, and must attain it since the whole proof was sharp. Hence the averaged difference of the test across bit $i$ has magnitude one. As every individual difference lies between $-1$ and $1$, they are identical. This holds for each $i$, so the test is affine in the bits with slopes of magnitude one.

Consequently each frequency marginal must differ from $1/2$ by $\sqrt{p(1-p)}$, since the affine test can use at most the sum of these absolute deviations. For the two input slices $u,v'$ at bit $i$, this marginal deviation is $|\Re\langle u,v'\rangle|$, at most $\|u\|_2\|v'\|_2=\sqrt{p(1-p)}$. Equality forces a real constant of proportionality between the slices. Imposing this in every coordinate proves the product description.

For $H(X)=0$ the vector is supported at one word. For $H(X)=j$, coupling $S$ independently to a uniform word costs $j/2$. If $S$ takes two distinct values $s,t$ with positive probability, moving the same positive amount of joint probability from each of $(s,t),(t,s)$ to $(s,s),(t,t)$ reduces that cost while preserving both marginals. Equality therefore forces a single Walsh character up to phase. Conversely all the listed products attain equality by summing the absolute deviations of the frequency marginals, using a test with the corresponding slopes.

## 2. Partial transforms of a uniform indicator

Return to the notation of [MASKS](../lattice/MASKS.md), with $b=\log_2(1/\mu)$, $D=2\mathbb E_{\sigma_A}|S|-b$ for a nonempty set of density $\mu$. Keep the chosen split $U,V$, its two predictors, and the three projection comparisons in [DEGREE](../lattice/DEGREE.md). Put
$$
     B_0=b+7D,\qquad
     W_*=\sqrt{2 B_0}+2 B_0 G(6D/B_0)
$$
with the last term zero at $B_0=0$. Then
$$
                 \mathbb E_{\sigma_A}\big|2|S|-b\big|
                           \le 3(W_*+11D+2).                        \tag{2}
$$
One may also substitute $W_*$ for $W_0$ everywhere in DEGREE §3 when bounding list sizes.

Indeed in the fiber $A_y$ put $J=J_U(y)$, $j=|J|$ and let $R$ be the part of the fiber label in $J$. Fix all remaining spatial variables in the fiber according to their actual law. The normalized spectral mixtures on $J$ give exactly the law of $R$. Applying (1) conditionally and averaging, the mean cost to a uniform subset of $J$ is at most $jG(3d_U(y)/j)$ by concavity, conditioning reducing average entropy and (3) of MASKS. Under the uniform law, the mean absolute deviation of twice the degree from $j$ is at most $\sqrt j$ by the variance. Thus
$$
       \mathbb E\big|2|R|-j\big|\le\sqrt j+2jG(3d_U(y)/j).
$$
Sum with the analogous estimates on $V$. The sum of mean mask sizes is at most $B_0$ and the sum of mean $d_U,d_V$ at most $2D$. Cauchy–Schwarz gives $\sqrt{2B_0}$ for the first terms. The second terms total at most $2B_0 G(6D/B_0)$ by Jensen with weights proportional to $j$, padding any unused weight with value zero. This is the only place where the former $W_0$ was used. The remaining projection steps apply unchanged.

For $b\to\infty$ and $D=o(b)$, this gives
$$
         \mathbb E_{\sigma_A}\big|2|S|-b\big|
             =O\left(\sqrt b+\sqrt{\frac{bD}{\log_2(b/D)}}\right). \tag{3}
$$
Set the second summand to zero at $D=0$. Indeed $p(u)\le u$ and $u\ge p(u)\log_2(1/p(u))$ imply $p(u)\le u/\log_2(1/u)$ for $0<u<1$. Also $D$ itself is absorbed since $(D/b)\log_2(b/D)\to0$.

## 3. Uniform sets forcing this order

Take the exact weight-$r$ sphere on $n$ bits with $0\le r=o(n)$. It has no internal edges, $b=n-\log_2\binom nr$, $D=\log_2\binom nr$ and $b\sim n$. For $Z=n-2|S|$ the spectral distribution is symmetric by full parity multiplication. Hence $\mathbb E\big|2|S|-b\big|=\mathbb E|Z-D|\ge\mathbb E|Z|$ by convexity and symmetry.

In the orthonormal weight basis the adjacency matrix of the cube links consecutive weights $s,s+1$ with entry $\sqrt{(s+1)(n-s)}$, as in [the walk proof](../radial/WALK.md) before normalization. Its eigenvalues are $Z$, and the initial vector is the normalized sphere. For $r\le n/2$,
$$
 \mathbb E Z^2=n+2r(n-r)\ge n(r+1),\qquad
 \mathbb E Z^4\le6 n^2(r+2)^2 .
$$
There are at most six returning paths of length four, each using entries of size at most $\sqrt{n(r+2)}$. Hölder gives
$$
        \mathbb E|Z|\ge
        \frac{(\mathbb E Z^2)^{3/2}}{(\mathbb E Z^4)^{1/2}}
          \ge \frac{\sqrt{n(r+1)}}{2\sqrt6}.
$$
For $1\le r=o(n)$ the inequalities $(n/r)^r\le\binom nr\le(en/r)^r$ give $D\asymp r\log_2(n/r)$ and $\log_2(b/D)\sim\log_2(n/r)$. Thus (3) is sharp in order on these examples, including the separate case $r=0$. This sharpness concerns degree deviation. It makes no claim of optimal constants in (2), a sharp transport rate for indicators relative to the mixture of masks, or failure of FEI.
