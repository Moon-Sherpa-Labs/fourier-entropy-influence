# What the two exponents determine about flows

Use the class and notation of [PROFILE](PROFILE.md). Let $R_\alpha(b)$ be the minimum mean absolute discrepancy from a divergence at edge capacity $\alpha$ and put $\gamma=\mathbb E|X|$ for the limiting difference of the two Poisson variables. The edge field is antisymmetric and divergence is the sum of the values at the current vertex, as in [DUAL](../transport/DUAL.md). For $t\ge0$ we obtain
$$
 \gamma(1-2vt)_+\ \le\ \liminf R_{t/L}(b_N)
       \ \le\ \limsup R_{t/L}(b_N)\ \le\ \gamma(1-vt)_+.             \tag{1}
$$
The lower endpoint is attainable for every $v>a/2$ at $w=3$. More precisely, for each seed $Z$ used in PROFILE §§3–4 the limit is
$$
 \boxed{\displaystyle
 \gamma(1-\kappa t)_+,\qquad
 \kappa=a+\tfrac{2v-a}{2}
             \left(1+\frac{D(|Z|)}{D(Z)}\right).}                  \tag{2}
$$
Thus the flow calculation in [FLOW](../symmetry/FLOW.md) for signs is only one of several possibilities at the same degree exponent. We do not claim that the upper endpoint of (1) is sharp.

## 1. A local integer approximation with controlled degree

Write $\mathcal L F=\sum_i D_i F$ with $D_i F=(F(x)-F(x^{(i)}))/2$. On a Walsh label this operator has eigenvalue $|S|$. There is a function $B$ with integer values and spectral degree $O(L)$ such that
$$
 \|B-b_N\|_2=o(1),\quad
 \|\mathcal L B-vL B\|_2=o(L),\quad
 \mathbb E|B|\to\gamma .                                          \tag{3}
$$
For the constructed examples this follows from the orthogonal projection proof in PROFILE, the degree cap on every summand and the narrow spectral range of $b_N$. For arbitrary sequences, take the local terms $U_j$ and odd ternary roundings $Z_j$ from [INVERSE §§1–2](../symmetry/INVERSE.md), and put $B=\sum_{j\in G} Z_j$. Here the index counts each group element once, and $M_0=|G|$. Each $Z_j$ is active with probability $\rho=(1+o(1))/M_0$. The diagonal contribution to the squared error is $o(1)$ by INVERSE (4). For distinct templates the cross terms involving $U_j$ vanish because every label of that term has degree above 13, exceeding the intersection. For disjoint templates $\mathbb E Z_jZ_h=0$ by oddness and independence. For intersecting ones use $\mathbb E|Z_j Z_h|\le2^{13}\rho^2$ by conditioning on shared bits. An $O(L^2/N)$ fraction of ordered pairs intersect by transitivity. This proves the first part. Both functions have degree $O(L)$, so the spectral condition gives the second. Bounded second moments and convergence in distribution give the third.

## 2. Two direct estimates

Let $g=\operatorname{sgn} B$, with value zero at zero. Whenever $D_i g\ne0$, integrality gives $|D_i B|\ge1/2$ with the same sign. The cost $J(g)=\sum_i\mathbb E|D_i g|$ of DUAL thus satisfies
$$
 J(g)\le2\sum_i\mathbb E[D_i B\,D_i g]=2\mathbb E g\mathcal L B
                   \le 2vL\mathbb E|B|+o(L).
$$
The equality uses the self-adjoint projection $D_i$. Apply DUAL (2) at this test and (3) to prove the lower estimate in (1), also using $R\ge0$.

For the upper estimate, the number $q_i$ of terms changing on the edge in direction $i$ satisfies
$$
            \mathbb E\sum_i q_i(q_i-1)=o(1).                        \tag{4}
$$
Indeed, both templates must contain $i$ and each term must be active at one of two endpoints. For a specified endpoint pair, conditioning on at most 13 shared bits bounds the joint probability by $2^{13}\rho^2$. This is unchanged if one of the events uses a fixed flip. Each intersecting pair contributes at most $13\cdot4\cdot2^{13}\rho^2$, and again their fraction is $O(L^2/N)$. In the construction of PROFILE, combine the two orientations into one ternary term per image before applying this argument, so that $\rho$ here is twice the probability for a single orientation.

The field $D_i B$ has magnitude at most one unless two or more terms change. Clipping to $[-1,1]$ preserves antisymmetry and changes the divergence in mean absolute norm by at most (4). Multiply the clipped field by $\min(t/L,1/(vL))$. Equations (3)–(4) give the upper estimate in (1). This uses the input graph, independently of the Fourier-label graph in [TAIL](../neighbors/TAIL.md).

## 3. Exact limit for the product construction

Now let $Z_j$ denote the combined ternary term for one image of the construction from PROFILE. Set $V_{j,i}=\operatorname{sgn}(D_i Z_j)$ with zero at zero. Let $T_j(x)$ count neighbors at which $Z_j$ takes the **opposite nonzero** value to $Z_j(x)$, with count zero if the vertex is inactive. Pointwise,
$$
 \sum_{j,i} V_{j,i}=2\mathcal L B-\sum_j T_j Z_j.                  \tag{5}
$$
For a transition between zero and a sign, $\operatorname{sgn}(D_i Z_j)=2D_i Z_j$. Only across opposite signs is one copy of $Z_j(x)$ subtracted. Unchanged edges contribute zero.

Conditional on activation, the orientation is fixed by the word and changing one input cannot switch between opposite orientations for $k>1$. The extra fair sign contributes one to $T_j$. The word and tuning event contribute no sign changes while staying active. Each of the $j_0=\lfloor uL/D\rfloor$ seed blocks independently contributes its number of opposite nonzero neighbors under the uniform law on the seed support. The mean per block is
$$
                  \tau=\tfrac12(m(Z)-m(|Z|))=\tfrac12(D-D(|Z|)).
$$
Indeed each opposite edge contributes $4/|\operatorname{supp}Z|$ to the difference of $m$'s and $2/|\operatorname{supp}Z|$ to the mean count. The per-block variance is bounded for a fixed seed. By the triangle inequality and the total expected activation count tending to one,
$$
 \left\|\sum_j T_j Z_j-(1+j_0\tau)B\right\|_1=O(\sqrt L).
$$
Consequently the divergence in (5) differs from $\kappa L B$ by $o(L)$ in mean absolute norm, with $\kappa=2v-u\tau/D$ as in (2).

Clipping the summed field to unit capacity costs $o(1)$ in divergence by (4). Scaling as before with $\kappa$ in place of $v$ proves the upper half of (2). For the lower half, on an edge with $q_i\le1$ we have $|D_i g|=D_i g\sum_j V_{j,i}$ by monotonicity of the sign function. On other edges the error is at most $1+q_i\le2q_i(q_i-1)$. Antisymmetry, (4) and (5) therefore give $J(g)=\kappa L\mathbb E|B|+o(L)$. The dual test finishes the proof.

## 4. The exponents do not specify the answer

For every $v>a/2$ these two seeds both give $w=3$.

* A parity sign on one input has $b=B=0$, $D=2$, $D(|Z|)=0$ and $\kappa=v+a/2$.
* Let $Z$ be the indicator of even parity on $r\ge2$ inputs. Its normalized spectrum is equiprobable on zero and the full label, so $b=h=1$, $B=0$, $D=r-1=D(|Z|)$. Choose $r$ large enough that $1/(r-1)<a/(2v-a)$. Now $\kappa=2v$.

The norms, limiting law, group, degree and surprise exponents agree, while the flow residuals differ at every $0<t<1/(v+a/2)$. In particular a positive interval of capacities gives zero limiting error for the second and a strictly positive error for the first. This excludes extrapolating the exact sign-seed residual to all sequences satisfying only the spectral and distributional hypotheses.
