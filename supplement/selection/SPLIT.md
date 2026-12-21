# Passing a full degree moment through a split

The cost in [PIECES](PIECES.md) can be too large even on signs selected by a few inputs. A different calculation uses the signs after a restriction and keeps the moment exponent fixed. It controls the [line examples](LINES.md), including the full-support perturbation. Repeating the general estimate down an unbounded tree can still cost an unbounded factor.

## 1. Statement

For a Boolean sign on a uniform cube use $p_S=\widehat f(S)^2$, $d=|S|$, $I=\sum d p_S$ and
$$
             M_\theta(f)=\sum_{d>0} d p_S^{1-\theta/d}
                  \quad(0<\theta<1/2).
$$
The sum is over labels. In particular $M_\theta$ vanishes on constants. This is the **full degree** weight. For a bipartition $A,B$ of all coordinates write $f_{y,A}$ for the sign retaining $A$ after the exterior bits are fixed at $y$, and similarly for $B$. Either block can be empty. Put
$$
 \lambda=(1-2\theta)^{-1},\qquad
 K_\theta=\lambda[1+\theta(1/2+\lambda^{-1/\theta})]
                \le (1+2\theta)/(1-2\theta).
$$
We prove
$$
 \boxed{\displaystyle M_\theta(f)\le
 K_\theta\big(\mathbb E_y M_\theta(f_{y,A})+
                      \mathbb E_x M_\theta(f_{x,B})\big).}           \tag{1}
$$
The two expected influences on the right add to exactly $I(f)$ by averaging the flip indicators. In particular the class of signs with a single split into restrictions each satisfying $M_\theta\le L I$ satisfies $M_\theta\le K_\theta L I$. The hypothesis can be weakened to the corresponding summed expectation. This is a conditional bound.

An absolute estimate $M_\theta\le L I$ for even one such $\theta$ on all signs would prove FEI with constant $\ln L/(\theta\ln2)$ in bits. Jensen under the law $d p_S/I$ gives the nonempty entropy estimate in nats and the empty-label term is at most $1/e$. Apply to the product of arbitrarily many independent copies and divide by the number of copies, since entropy and influence add. This argument needs the bound on the products too.

## 2. Projected probabilities with an exterior weight

For a block $B$ and $\emptyset\ne T\subseteq B$ let $t=|T|$ and
$$
       \rho_t=1-2\theta/t,\qquad
       Q_B(T)=\sum_{S:S\cap B=T} p_S\,\rho_t^{|S\setminus B|}.
$$
These masses sum to at most one. Use zero only when the projected label has zero probability. We claim
$$
        \sum_{T\ne\emptyset}t Q_B(T)^{1-\theta/t}
                         \le\mathbb E_y M_\theta(f_{y,B}).           \tag{2}
$$
Here is a short norm proof with all exponents specified. For $1<p<2$ and reals $a,b$,
$$
 a^2+(p-1)b^2\le
                 \big[(|a+b|^p+|a-b|^p)/2\big]^{2/p}.
$$
For $|a|\ge|b|$ and nonzero $a$ take $x=|b/a|\le1$. In the expansion of $[(1+x)^p+(1-x)^p]/2$ at $x<1$ the even coefficients are nonnegative, so it is at least $1+p(p-1)x^2/2$. By concavity this dominates $(1+(p-1)x^2)^{p/2}$. Use continuity at one. Exchanging $a,b$ if $|b|>|a|$ only increases the proposed lower bound. The all-zero case is immediate.

Inducting on the cube dimension gives for a real function $v$
$$
         \sum_U (p-1)^{|U|}\widehat v(U)^2\le\|v\|_p^2 .
$$
Indeed write $v=a+\chi_j b$ with $a,b$ on the other inputs. The induction bounds the left side by $\|a\|_p^2+(p-1)\|b\|_p^2$. The triangle inequality in the two-dimensional $\ell_{2/p}$ norm applied to the average of $(|a|^p,(p-1)^{p/2}|b|^p)$ bounds this by $(\mathbb E[(a^2+(p-1)b^2)^{p/2}])^{2/p}$, where the $p/2$ power is taken **inside** the expectation. The scalar inequality finishes the proof starting from a constant.

Use $v(y)=\widehat{f_{y,B}}(T)$ and $p=2-2\theta/t$. The coefficients of $v$ are $\widehat f(T\cup U)$ over exterior labels $U$. Hence
$$
      Q_B(T)^{1-\theta/t}\le
             \mathbb E_y |\widehat{f_{y,B}}(T)|^{2-2\theta/t}.
$$
Summing gives (2). The exterior exponent is not optional. A sign $(-1)^{xy}$ on two bits has a singleton projected probability $1/2$ on each side. Each side's restricted moments average $1/2$, so the unweighted projection would give $(1/2)^{1-\theta}>1/2$.

## 3. Recombination with the same exponent

Take a nonempty $S$ of positive probability. For each of the one or two blocks $B'$ which meet $S$ use $T=S\cap B'$, $t=|T|$ and write
$$
 z_{B'}=Q_{B'}(T)^{-\theta/t}\rho_t^{d-t},\qquad
 Z=\lambda\sum_{B':t>0}\frac{t}{d} z_{B'} .
$$
All denominators are positive. The weighted arithmetic-geometric mean inequality gives
$$
 Z^{-d/\theta}
   \le \lambda^{-d/\theta}
       \prod_{B':t>0} Q_{B'}(T)\rho_t^{-t(d-t)/\theta}
   \le \prod_{B':t>0} Q_{B'}(T).                                  \tag{3}
$$
Indeed $\rho_t^t\ge1-2\theta$ by Bernoulli's inequality. If both blocks are active, $\sum_{B':t>0}(d-t)=d$. If just one is active it is zero and the additional factor $\lambda^{-d/\theta}$ in (3) can be retained.

For $z>0$,
$$
       d p_S^{1-\theta/d}\le (d-\theta)p_S z+\theta z^{1-d/\theta}.
$$
The minimum occurs at $z=p_S^{-\theta/d}$ by differentiation. Use $z=Z$ and put $R=\sum_{B',T\ne\emptyset} t Q_{B'}(T)^{1-\theta/t}$. Summing the first terms costs at most $\lambda R$ by definition of $Q_{B'}$.

For the second terms use $Z^{1-d/\theta}=Z\, Z^{-d/\theta}$. In the first factor drop $\rho_t^{d-t}\le1$. With both blocks active we have $1/d\le1/2$, so (3) bounds the sum of these powers over that case by
$$
 \frac{\lambda}2\sum_{B',T\ne\emptyset}t Q_{B'}(T)^{1-\theta/t}
                          \sum_{U\ne\emptyset}Q_{(B')^c}(U)
                    \le \frac{\lambda}2 R .
$$
The sum has only increased by allowing all combinations of active labels. With only one active block the retained factor is at most $\lambda^{-1/\theta}$ and $1/d\le1$, giving at most $\lambda^{1-1/\theta} R$. Multiplying by $\theta$, adding the first terms and applying (2) proves (1). Empty projections require no division and the entirely empty label enters neither side.

## 4. Tests on the obstructions

For the [line construction](LINES.md), fix the controls to leave a parity on $Q$ bits, of moment $Q$. With a single truth-table perturbation this remains true for all except one of the $Q^2$ control assignments. In that exceptional restriction the influence is at most $Q+2pQ/2^{pQ}$ by the change of edge count. The bound of [BOUNDARY](BOUNDARY.md) implies $M_\theta(g)\le C_\theta b^{2\theta} I(g)$ on any $b$-bit sign, by multiplying each summand by at most $b^{2\theta}$. Thus the exceptional restriction contributes at most
$$
       Q^{-2} C_\theta(pQ)^{2\theta}(Q+2pQ/2^{pQ})
                                    =O_\theta(Q^{4\theta-1})=o(Q).
$$
Fixing the data instead leaves signs on $2r$ bits, of moment at most $C_\theta(2r)^{1+2\theta}=o(Q)$. By (1) both families have $M_\theta/I=O_\theta(1)$. The shared control choice is handled in a single split.

An obstruction to iterating (1) without loss is that even the best factor for an arbitrary split is strictly above one. Take $f(x,y)=(-1)^{x\cdot y}$ with $m$ bits on each side. Every restriction on either side is a character, so the right-hand sum before multiplication is $m=I(f)$. The joint label is uniform on $2m$ bits. Under $d p_S/I$ the size is $1+\operatorname{Binomial}(2m-1,1/2)$, and $\ln(1/p_S)=2m\ln2$. Jensen gives
$$
               M_\theta(f)/I(f)\ge
             \exp(2\theta\ln2\,(1-4^{-m})).
$$
Thus a common factor must be at least $4^\theta$. In fact **the candidate $4^\theta$ itself is too small for every fixed positive $\theta$ in this range**. Put $X=\theta(2m/d-2)\ln2$ under the same law. Then $\mathbb E X=-2\theta\ln2/4^m$. Using $e^x\ge 1+x+(x_+)^2/2$ and keeping the quadratic term only at $d=1$, which has probability $2/4^m$, gives
$$
 \frac{M_\theta(f)}{4^\theta I(f)}
 \ge 1+\frac{4\theta^2(m-1)^2(\ln2)^2-2\theta\ln2}{4^m}>1
$$
as soon as $2\theta(m-1)^2\ln2>1$. The small positive correction matters even though it tends to zero. This does not assert that the loss repeats at every scale of a given sign. It shows why paying a worst-case factor for every depth will not suffice.

**Unresolved step.** A uniform estimate would follow from finding, for each sign, a tree in which the sum of leaf moments times the probabilities of the uniform restrictions and the products of actual split factors is at most a fixed multiple of the initial influence. Using the exact moment ratio as the split factor makes this tautological. A proof needs independent certificates that avoid compounding the worst-case bound. Neither (1) nor the earlier examples supply them for arbitrary signs.
