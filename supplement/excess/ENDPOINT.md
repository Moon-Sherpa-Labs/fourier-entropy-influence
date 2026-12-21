# When the lower residual bound is exact

This addendum uses the class in [PROFILE](PROFILE.md) and the integer approximation, clipping estimate and notation of [RESIDUAL](RESIDUAL.md). We obtain a necessary and sufficient condition for equality at the lower end of its residual interval. In particular every admissible sequence at the lowest degree exponent $v=a/2$ has the **same** limiting residual.

Let $Z_j$ denote the ternary rounding per group image in RESIDUAL §1 and let $T_j$ count the opposite nonzero neighbors as there, zero at an inactive vertex. Write $M=|G|$, $\rho=\mathbb E Z_j^2\sim1/M$, $B=\sum_j Z_j$, and
$$
     \tau_N=\frac{\mathbb E[T_j\mid Z_j\ne0]}{L}
          =\frac{D(Z_j)-D(|Z_j|)}{2L}.
$$
The expectation is the same for every image. Each internal edge between opposite nonzero values contributes at both endpoints to the count and four times to the numerator of $m$. Thus $0\le\tau_N\le v-a/2+o(1)$ by PROFILE §2 and nonnegativity of the unsigned deficit. For fixed $t\ge0$, put $h=\min(t,1/(2v))$. Then
$$
 \boxed{\displaystyle
 \gamma[1-(2v-\tau_N)t]_+-o(1)
      \ \le R_{t/L}(b_N)\ \le\
          \gamma(1-2vh)+h\tau_N+o(1).}                            \tag{1}
$$
The earlier upper bound in RESIDUAL (1) also holds. In particular the following are equivalent.

1. $\tau_N\to0$.
2. At some fixed $0<t\le1/(2v)$ the residual tends to $\gamma(1-2vt)$.
3. For every $t\ge0$ it tends to $\gamma(1-2vt)_+$.

At $v=a/2$ these hold automatically and the answer is $\gamma(1-at)_+$. Here $a=3/\ln2$ and $\gamma$ is the mean absolute value of the limiting Poisson difference. There is no assumption about a finite FEI constant.

## 1. Upper estimate

Set $V_i=\sum_j\operatorname{sgn}(D_i Z_j)$ and $Y=\sum_j T_j Z_j/L$. Recall $D_i$ is the half-difference, distinct from the scalar deficit $D$. The pointwise identity RESIDUAL (5) applies to arbitrary ternary terms. Thus $\sum_i V_i/L=2v B-Y+o_{L^1}(1)$ by RESIDUAL (3). The mean absolute norm of $Y$ is at most $M\rho\tau_N=\tau_N+o(1)$. Clip the field to unit capacity, costing $o(1)$ in mean absolute divergence before scaling by RESIDUAL (4). Multiply by $h/L$ and apply the triangle inequality to obtain the upper bound in (1).

## 2. The mark at a typical active image

Write $g=\operatorname{sgn}(B)$, using zero at zero. We claim
$$
                            \mathbb E gY=\gamma\tau_N+o(1).         \tag{2}
$$
For each image $j$, let $B^{(j)}$ sum only the images disjoint from its template. This variable is independent of $(T_j,Z_j)$. A template of size $r=O(L)$ meets at most $Mr^2/N$ images by coordinate transitivity and a union bound, counting itself. Therefore $\Pr[B\ne B^{(j)}]=O(r^2/N)$ uniformly in $j$. Conditional on $Z_j\ne0$, any **other** intersecting image has activation probability at most $2^{13}\rho$ by exposing the shared bits. Hence
$$
 \Pr[B\ne Z_j+B^{(j)}\mid Z_j\ne0]=O(r^2/N).
$$
There is no conditioning on a specified rare value of $T_j$. Since $0\le T_j/L\le r/L=O(1)$, replacing $g$ by $\operatorname{sgn}(Z_j+B^{(j)})$ in each term of (2) costs $O(\rho r^2/N)$ per term, summing to $o(1)$.

The variables $B^{(j)}$ are integer valued and converge in distribution to $X$, uniformly in the choice of $j$ by the first probability bound and RESIDUAL (3). For $z=\pm1$ we have
$$
       \mathbb E[z\,\operatorname{sgn}(z+B^{(j)})]
               \longrightarrow \mathbb E\operatorname{sgn}(1+X)=\gamma .
$$
Indeed for integer inputs use the continuous clipped identity $x\mapsto\max(-1,\min(1,x))$ for the sign. The two limits agree by symmetry. For $X=P-Q$ with independent Poisson variables of mean $1/2$, shifting the index in their defining sums yields
$$
 \mathbb E|X|=\mathbb E[(P-Q)\operatorname{sgn}(X)]
   =\tfrac12\mathbb E[\operatorname{sgn}(X+1)-\operatorname{sgn}(X-1)].
$$
This is $\mathbb E\operatorname{sgn}(X+1)$ by symmetry. Now use independence of $B^{(j)}$ from the local variables and $M\rho\to1$ to prove (2).

## 3. Lower estimate and implication

Outside edges with simultaneous changes, $|D_i g|=V_i D_i g$. The total mean discrepancy is $o(1)$ by the same collision bound as in RESIDUAL §3. By antisymmetry and (2),
$$
        J(g)/L=\mathbb E g\sum_i V_i/L+o(1)
                  =\gamma(2v-\tau_N)+o(1).
$$
Using this bounded test in the dual formula and $\mathbb E g b_N\to\gamma$ proves the lower estimate in (1). If property 2 holds then $\gamma t\tau_N\to0$ by that estimate. Both factors are positive. The upper and lower estimates prove property 3 from property 1. The remaining implication is immediate.

For the complementary endpoint $\tau_N$ having a nonzero limit, (1) is generally an interval. With concentration of the count $T_j/L$ conditional on activation around its mean in $L^1$, we have $\|Y-\tau_N B\|_1=o(1)$. Then use the multiplier $\min(t,1/(2v-\tau_N))/L$ for the clipped field to match the lower estimate up to $o(1)$. The proof does not assert this concentration for every admissible sequence. The [finite local tests](endpoint_checks.py) check the identities used here, without testing the limiting assertion.
