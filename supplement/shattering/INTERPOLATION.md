# Integer interpolation with explicit charges for the missing labels

Use the [projection conventions](PROJECTIONS.md), with entropy in nats. Let $A$ be any nonempty family of binary labels, $v$ its VC dimension and $B$ the full support of the sign. View binary labels $t$ here as vectors of ordinary zero-one numbers. For each $s\in A$ choose a multilinear polynomial $L_s(t)$ with **integer coefficients** and degree at most $k\ge1$, equal to $\mathbf1_{t=s}$ for $t\in A$. Define $\Delta=2^{1-k}$ and $\|x\|_\Delta=\min_{m\in\mathbb Z}|x-m\Delta|$. Set
$$
       e_s=\sum_{t\notin A}\|a_t L_s(t)\|_\Delta^2,\qquad
       E=\sum_{s\in A} e_s,\qquad q=\Pr(S\in A).
$$
**Theorem.** Such a system always exists with $k=\max(1,v)$. For every system as above,
$$
 \begin{split}
     \|a_s\|_\Delta(\Delta-\|a_s\|_\Delta)&\le e_s,\\
     \Delta\sum_{s\in A}|a_s|&\le q+E,\\
     \sum_{s\in A}p_s\ln(1/p_s)
        &\le 2q[(k-1)\ln2+\ln(1+E/q)] .                         \tag{1}
 \end{split}
$$
Use the zero convention for the last line at $q=0$. In particular one may use any larger bound on $E$ in that line. The family and all the polynomials may depend on the sign. There are no unproved pruning assumptions.

## 1. Existence

A monomial $t_U=\prod_{i\in U}t_i$ represents the all-ones test on $U$. If $U$ is not shattered, choose a missing pattern, with ones $W\subseteq U$. The polynomial
$$
                    t_W\prod_{i\in U\setminus W}(1-t_i)
$$
vanishes on $A$. Its highest monomial is $\pm t_U$, and all other monomials are proper subsets of $U$. Repeated substitution therefore expresses every monomial on $A$ as an integer combination of monomials on shattered sets. Apply this to the indicator of each point, starting with ones and zeros on all coordinates. This also permits the smaller individual degree at each label if the expansion terminates earlier. Arbitrary extra pivots are unnecessary.

## 2. Lattice and variance

For every $x$ on the input cube,
$$
                g_s(x)=\sum_t a_t L_s(t)\chi_t(x)
                                    \in\Delta\mathbb Z.
$$
Indeed multiplication by $t_U$ in frequency is the product over $U$ of the operators $(\mathrm{Id}-\mathrm{flip}_i)/2$ on inputs. For nonempty $U$ the result is the signed sum of an even number $2^{|U|}$ of signs divided by $2^{|U|}$. The constant monomial gives $f$ itself. Every term therefore has the required spacing.

At each $t\notin A$ subtract a nearest multiple of $\Delta$ from the Fourier coefficient of $g_s$. Its values are still in the same lattice because every character takes values $\pm1$. Multiply this table by $\chi_s$. Its mean is $a_s$, and its variance is exactly $e_s$ by orthogonality. A random variable $X$ supported on $\Delta\mathbb Z$ has variance at least $\|\mathbb E X\|_\Delta(\Delta-\|\mathbb E X\|_\Delta)$. Indeed with $c$ the lower lattice point bracketing the mean, $(X-c)(X-c-\Delta)\ge0$ pointwise. Take expectations. This proves the first line. It implies $\Delta |a_s|\le a_s^2+e_s$ for $|a_s|\le\Delta$, and the latter holds directly above $\Delta$. Sum over $s$, then use Jensen for $\ln(1/|a_s|)$ under the conditional distribution on $A$ to obtain (1).

## 3. A formula on a ball

For a radius $k\ge1$ ball about zero choose, for $|s|\le k$,
$$
              L_s(t)=\sum_{s\subseteq U,\ |U|\le k}
                                 (-1)^{|U|-|s|}t_U .
$$
On the ball the binomial cancellation gives the required test. Outside the ball of radius $k$, if $|t|=h$ this is zero unless $s\subseteq t$, in which case the alternating binomial sum gives
$(-1)^{k-|s|}\binom{h-|s|-1}{k-|s|}$. Thus
$$
    E=\sum_{|t|=h>k}\sum_{a=0}^k\binom ha
                       \left\|a_t\binom{h-a-1}{k-a}\right\|_\Delta^2 .
$$
Here the outer sum runs over all labels of size greater than $k$. Arbitrary centers work by translating each label before applying these polynomials, substituting $1-t_i$ on the translated coordinates. If only labels of precisely size $k$ are wanted, the same polynomials restricted to those targets give the sharper estimate using $e_s=\sum_{t\supsetneq s}\|a_t\|_\Delta^2$ for $|s|=k$.

## 4. Scope and a failure of an unrestricted charge

It is possible for an omitted coefficient of very small mass to be used many times. Take the switch of [BLOCKS §4](../sparse/BLOCKS.md), writing its smaller and larger character sets as $U\subset V$, with $|U|=k,\ |V|=k^2$ and $r=\lceil6\log_2 k\rceil$ selector bits. At the center-zero ball of radius $k$, the coefficient at $V$ is $\epsilon=2^{-r}$, and this particular term has zero charge for $k\ge r+1$ since it already lies on the lattice. Without reducing modulo the lattice its contribution just on the sphere is $\binom{k^2}{k}\epsilon^2\ge k^k\epsilon^2$. Thus the reduction can matter.

It still does not give a universal bound for the displayed ball polynomials. Change the number of selectors to $r=k+1$. Now $\epsilon=2^{-k-1}=\Delta/4$, and the same term at $V$ contributes at least $\binom{k^2}{k}4^{-k-1}$ to $E$ on the sphere, while $I=(1-\epsilon)k+\epsilon k^2+r\epsilon$ and $q\ge(1-\epsilon)^2$. Hence $\ln(1+E/q)/I$ is unbounded on these examples, even though the total number of nonzero coefficients is at most $2^{k+2}$. This failure is specific to the choice of interpolants. For example adding all labels with data part $V$ to the family and interpolating on that larger set can remove the indicated term. The effective cost depends on the choices of both the interpolation family and the polynomials.
