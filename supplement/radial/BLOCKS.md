# Separating the choice of blocks from the positions within them

This continues the upper-bound investigation after the [transition audit](TRANSITIONS.md). All entropies in this note are in nats. Use a sign $f$ on a finite fair binary cube and the law $p_S=\widehat f(S)^2$ with expectation-normalized coefficients. Fix any partition of the input coordinates into nonempty blocks $B_j$ of sizes $m_j$. Write
$$
  T_j=S\cap B_j,\quad d_j=|T_j|,\quad
  A=\{j:d_j>0\},\quad v_j=\Pr(j\in A),\quad I_j=\mathbb E d_j,
  \quad M_j=\mathbb E\,m_j h(d_j/m_j),
$$
where $h$ is binary entropy. Then $I=\sum_j I_j$ in the usual flip convention. For every sign,
$$
 \boxed{ H(f)\le H(A)+\sum_j M_j+
                    \sum_{j:v_j>0} v_j\ln(I_j/v_j). }              \tag{1}
$$
The last sum may be replaced by $(\ln3/3)I$ by a separate estimate on integer degrees. No independence or symmetry within blocks is needed in (1).

For signs invariant under permutations within each block, the [walk bound](WALK.md) gives $\sum M_j\le2I$. More generally let $\delta_j$ be the mean conditional variance of $f$ given the inputs outside block $j$ and the Hamming weight within that block. We prove
$$
              \boxed{ \ H(f)\le H(A)+(2+\ln3/3)I
                                    +(\ln2)\sum_j m_j\delta_j .\ } \tag{2}
$$
In particular these variations may vanish for many blocks of arbitrary sizes without paying $\sum_j\ln(m_j+1)$ as in WALK (6). The joint entropy $H(A)$ can still contain the whole problem.

## 1. A normalized price on nonempty subsets

For a block of size $m$ put
$$
    q_m(T)=\frac{1}{d}\exp[-m h(d/m)]
          =\frac{d^{d-1}(m-d)^{m-d}}{m^m},\qquad d=|T|\ge1.
$$
Use $0^0=1$. This is a probability law. To see the normalization, choose arbitrary outgoing destinations among $m$ vertices for all vertices except vertex 1, which has no outgoing edge. Count the $m^{m-1}$ choices by the set of vertices eventually reaching 1, including 1 itself. At size $d$ there are $\binom{m-1}{d-1}$ possible sets. The vertices in that set form a tree oriented toward 1, with $d^{d-2}$ possibilities for $d\ge2$ and one for $d=1$. The tree count follows by recording the neighbor of the least labeled leaf removed until two vertices remain. Any word of length $d-2$ reconstructs a tree by repeatedly joining the least remaining label absent from the unprocessed word to the next letter, deleting that label and that letter, and finally joining the last pair. These procedures invert each other because the remaining occurrences of a label equal its degree minus one. All other vertices map arbitrarily into the complement. Divide by $m^{m-1}$ and use $\binom{m-1}{d-1}=(d/m)\binom md$. This gives $\sum_{T\ne0}q_m(T)=1$.

Conditioned on $A$, compare the actual joint law of the nonempty labels with the product of these $q_{m_j}$ over $j\in A$. The mismatch cost is a nonnegative mean relative entropy $K$. This gives the exact identity
$$
       H(f)=H(A)+\sum_j M_j+\sum_j\mathbb E[\mathbf1_{d_j>0}\ln d_j]-K,
                                                                    \tag{3}
$$
with the logarithm term zero at zero. Jensen on each occupied block yields (1) after dropping $K$. The sharper integer estimate for the logarithm in (3) uses $\ln d/d\le\ln3/3$ for positive **integers**, by calculus and $2^3<3^2$. Jensen's real-valued expression $v_j\ln(I_j/v_j)$ alone only gives $I_j/e$. Thus the valid simultaneous upper bound uses the smaller of $v_j\ln(I_j/v_j)$ and $(\ln3/3)I_j$ in each block. An early draft incorrectly applied the integer maximum to the Jensen expression itself. Take a single block with $f$ the product of one fresh fair sign and majority on three other inputs. Here $v=1$, $I=5/2$, and $\ln(5/2)/(5/2)>\ln3/3$ since $5^6>3^5 2^6$. The actual degrees are 2 and 4 with probabilities $3/4$ and $1/4$. The integer bound holds directly in (3).

For a single block (3) improves the $v\ln Z_n$ degree price in [the transition argument](TRANSITIONS.md) whenever the conditional expected log degree is smaller than $\ln Z_n$.

## 2. The effect of imperfect symmetry

Fix the outside inputs first and write $g$ for the remaining sign on $m$ bits. Average it over permutations to get $u$ with level values $u_0,\ldots,u_m\in[-1,1]$. Let $b=g-u$ and write $M$ for the quadratic form with spectral multiplier $m h(d/m)$. It commutes with permutations. The averaging projection is orthogonal, so $M(g)=M(u)+M(b)$ and $M(b)\le m(\ln2)\mathbb E b^2$.

For a uniform threshold $t\in[-1,1]$, the sign $g_t=2\mathbf1_{\{u\ge t\}}-1$ depends only on weight. Since $u=\mathbb E_t g_t$ and the quadratic form is nonnegative, $M(u)\le\mathbb E_t M(g_t)\le2\mathbb E_t I(g_t)$. The last mean influence is $J(u)$ in [the scalar convention](../variance/BONUS.md), at most $J(g)=I(g)$ by convexity of absolute values and invariance under permutations. Also $\mathbb E b^2$ is the mean variance inside levels. Average over outside inputs. Parseval there identifies the averaged squared coefficients with the marginal law of $T_j$. Thus
$$
                 M_j\le 2I_j+m_j(\ln2)\delta_j .
$$
Substitute this into (3) to obtain (2).

One can retain additional savings. With $q_j$ the mean Fourier degree energy $\mathbb E_{\rm outside}\sum_T |T|\widehat b(T)^2$, the last cost can be replaced by $m_j\delta_j h(q_j/(m_j\delta_j))$ by Jensen under the squared residual coefficients, zero at $\delta_j=0$. If $\delta_j=0$, (2) and (5) of [SYMMETRIC](SYMMETRIC.md) also imply $v_j\le 1.64 I_j/\sqrt{m_j}$ by summing the variance bounds over transitions in each section. For growing minimum block size, $\sum v_j\ln(I_j/v_j)=o(I)$ in that case since $x\ln(1/x)\to0$ as $x\downarrow0$.

## 3. Failure of the marginal substitute for every partition of one family

One tempting route would be to choose a partition with $\sum_j[h(v_j)+M_j]\le C I$ in (1), replacing $H(A)$ by the sum of its individual entropies. This fails even when the partition is chosen after inspecting the entire table.

For an integer $r\ge16$ put $N=2^r$. Read two $r$-bit address words $a,b$ as integers modulo $N$. Use $rN$ separate fair data signs $x_{t,z}$ for $0\le t<r$, $0\le z<N$. Set
$$
                  f(a,b,x)=\prod_{t=0}^{r-1} x_{t,a+t b\bmod N}.
$$
The selected data label recovers both words from $t=0,1$. Expansion in these data characters gives the indicator of one address pair for each of $N^2$ data labels. Its Fourier magnitudes on all $N^2$ address labels are $1/N^2$. The spectral law is uniform on $N^4$ labels. Thus $H(f)=4r\ln2$, $I(f)=2r$ and the Boolean ratio in bits is always two. Directly each data direction has flip probability $1/N$ and each address direction has probability $1/2$ by distinctness of the resulting data characters.

Consider any block with $m$ data coordinates and any number of address coordinates. Let $D$ count the selected data coordinates in it. Always $\mathbb E D=m/N$. Two different data positions in the same row cannot both be selected. In different rows $s,t$ the two constraints reduce to a congruence for $(t-s)b$ with at most $\gcd(t-s,N)\le r$ solutions, each fixing $a$. Thus each pair occurs with probability at most $r/N^2$.

* If $1\le m\le\sqrt N$ and the block has no address positions, the union bound and its two-term lower bound give $m/(2N)\le v_j\le m/N$. Indeed $r/\sqrt N\le1$ here. Hence $h(v_j)\ge(m/(4N))\ln N$.
* If $m>\sqrt N$, even with address positions, $d_j\le3r$ and $m_j\ge m$. Thus $M_j\ge\mathbb E d_j\ln(m/(3r))\ge(m/(8N))\ln N$, since $3r\le N^{3/8}$ for $r\ge16$ by the value at 16 and the increasing exponential-to-linear ratio.
* All other blocks with data have at most $\sqrt N$ data positions apiece and at least one address bit. They contain at most $2r\sqrt N\le rN/2$ data positions in total.

The covered blocks therefore give
$$
             \sum_j [h(v_j)+M_j]\ge r\ln N/16 .
$$
This grows quadratically in $r$ for **every** partition while $I=2r$. It rules out the stated marginal strategy, including replacing each $M_j$ by a verified upper estimate. In the singleton partition the true joint entropy of $A$ is just $4r\ln2$.

## 4. Scope of the remaining problem

A joint bound for $H(A)$ together with small within-block cost in (1) could still help. For singleton blocks $A=S$ and the problem is unchanged. Even requiring all blocks to be symmetric with their minimum size tending to infinity leaves an obstruction to declaring success by a change of variables alone. If FEI failed, take signs with ratios exceeding $j^3$ and replace each input by a fair majority on $2j+1$ fresh bits. Counting spectral labels within each occupied block shows that the active set has exactly the initial sign law because majority is balanced. Influence multiplies by at most $2j+1$. The new $H(A)/I$ would diverge despite growing block sizes. Conversely a universal FEI estimate bounds $H(A)/I$ immediately. This is a conditional equivalence, with no divergence established here for actual signs.
