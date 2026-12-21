# Precision forces full coordinate projections

Use $f$ a sign on $\mathbb F_2^n$, $a_s=2^{-n}\sum_x f(x)(-1)^{s\cdot x}$, $p_s=a_s^2$, $S\sim p$, $I=\mathbb E|S|$ and $H=H(S)$ in nats. Let $L=\ln 2$. A family of labels shatters a coordinate set if every binary pattern occurs there. Its VC dimension is the maximum size of a shattered coordinate set, with value zero for the empty family. No bound is assumed on the ambient dimension.

## 1. A projection with every pattern at the selected precision

Let $C$ be an affine cell of codimension $t$. Given $j\ge1$, let
$$
           B_j(C)=\{s\in C:2^{j-1}a_s\notin\mathbb Z\}.
$$
If this family is nonempty, it shatters at least $(j+1-t)_+$ coordinates. This holds in every invertible binary linear system of coordinates, even if chosen after seeing the coefficients. Moreover, there is a projection onto $k\ge(j+1-t)_+$ positions for which the sums of $2^{j-1}a_s$ over $C$ in all the fibers are the same **up to alternating signs modulo one**, and nonzero modulo one.

Indeed for any $u$ additional coordinate prescriptions the sum of coefficients on their intersection with $C$ is a signed average of $2^{t+u}$ values of $f$. Expand each binary equation indicator as the average of one and a signed character. This also works for redundant or inconsistent equations. If $t+u\ge1$, the numerator is even, so for $t+u\le j$ the scaled sum is integral. When $t+u=0$ the sum is $f(0)$, giving the same conclusion. Choose the fewest extra coordinates permitting a nonintegral scaled sum for some pattern. This is possible by isolating an individual label. On dropping any one of these coordinates every scaled sum becomes integral. The two summands for its two settings therefore have opposite classes in $\mathbb R/\mathbb Z$. Starting from the nonzero pattern and changing one bit at a time proves the assertion on the entire $k$-cube. Each pattern needs an element of $B_j(C)$.

In particular if $m$ is the largest reduced binary denominator exponent in $C$ and $m\ge1$, take $j=m$. Each fiber of the selected projection has an **odd number** of labels of precision $m$. Fibers with positive total mass thus have at least $4^{-m}$ mass each on this projection. This is separate from the [earlier pairing under counting measure](../upper/PAIRING.md).

## 2. A covering bound

For the full Fourier support $B$ let $v$ be its VC dimension, in any chosen linear system. If $m=0$, Parseval forces a single signed character and $H=0$. Otherwise $m+1\le v$, and each positive atom has probability at least $4^{-m}$. It follows that
$$
       H\le\ln |B|\le 2L(v-1)_+ .                                  \tag{1}
$$
The same argument in a cell shows $\ln |B\cap C|\le 2L(v_C+t-1)_+$ for a nonempty intersection of VC dimension $v_C$, also bounding the conditional entropy in the cell. For $t>0$ this applies even if the cell contains neither a full label of maximum global precision nor the zero label.

Suppose now that $B$ is contained in Hamming balls with arbitrary centers and respective integer radii $r_1,\ldots,r_M\ge0$. Project onto a shattered $v$-set. Its cube must be covered by balls of at most the same radii, giving
$$
 1\le\sum_{a=1}^M 2^{-v}\sum_{k=0}^{\min(r_a,v)}\binom vk
      \le \left(\frac{1+e^{-\lambda}}2\right)^v
                      \sum_{a=1}^M e^{\lambda r_a}\qquad(\lambda>0).
                                                                    \tag{2}
$$
The second comparison uses the exponential moment of a fair binomial. This and (1) apply in particular to any cover with a real cost $b$ satisfying $\sum_a 2^{r_a}\le e^b$. They give
$$
                   H\le \frac{2L}{\ln(4/3)}b .                     \tag{3}
$$
The directions of the centers incur no further cost. If $M$ balls have a common radius $r$, the right side is at most $4.82(\ln M+rL)$, using the log series for the two constants or keeping the exact expression. A single ball gives the sharper $H\le 2L(r-1)_+$ immediately by projecting onto $r+1$ coordinates. A character shift simply translates this ball.

These statements prove a uniform bound under a **support** hypothesis, for example $b\le K I$ for fixed $K$. They do not require the centers or balls to be disjoint. Requiring support coverage for all signs at that price would fail. Already a single exceptional input gives the full support in every dimension $n\ge2$ while $I=n2^{1-n}$. Equation (2) at $\lambda=L$ requires $b\ge n\ln(4/3)$ in this example.

## 3. How much mass can be forced outside a proposed family?

If a candidate family $A$ of VC dimension $v$ omits some labels of a sign of maximum precision $m\ge1$, one can strengthen the trivial lower estimate of one atom when $v\le m$. There is a shattered $(m+1)$-set from §1 using only precision-$m$ labels. The projection of $A$ on it has at most $\sum_{i=0}^{v}\binom{m+1}{i}$ patterns. Indeed for a family in $h$ dimensions project off its last bit, taking the union and intersection of the two layers. Their sizes add to the original size. The union has dimension at most $v$, the intersection at most $v-1$ since a shattered set there extends with the dropped bit. The intersection is empty at $v=0$. Induct by Pascal's identity from $h=0$. Thus
$$
       \Pr(S\notin A)\ \ge\
             4^{-m}\sum_{i=v+1}^{m+1}\binom{m+1}{i}.               \tag{4}
$$
For a union of balls one can alternatively subtract the sum of the projected ball sizes from $2^{m+1}$ before multiplying by $4^{-m}$. These estimates may be exponentially small. Substituting a high-mass family for $B$ in (1) without paying for the omitted labels would be unjustified.

[Integer interpolation](INTERPOLATION.md) controls the cost of omissions without using the largest denominator. [The restriction argument](RESTRICTIONS.md) gives a different estimate without an assumption on how far the omitted labels lie from the family.
