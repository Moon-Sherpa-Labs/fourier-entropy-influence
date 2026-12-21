# Uniform control of the amplitudes in an isolated eigenvector

This note uses an arbitrary finite unweighted undirected graph $B$ on $N\ge3$ vertices with the uniform probability measure and the unnormalized Laplacian, as in [SWITCH](SWITCH.md). Assume its Laplacian eigenvalues in increasing order have
$$
     \lambda_1=0,\quad \lambda_2=\beta<\lambda_3=\gamma,\qquad
     \eta=\beta/\gamma,\quad a=1-\eta.
$$
Allow two connected components when $\beta=0$. Let $v$ be the mean-zero eigenvector at $\beta$, with $\|v\|_2=1$. We will bound the whole distribution of $v$ even when its maximum magnitude is large. All claims concern the counting Laplacian, not degree-normalized eigenvalues.

## 1. A difference of independent copies

On the Cartesian square with Laplacian $L_B\otimes\mathrm{Id}+\mathrm{Id}\otimes L_B$ write
$$
          U=(v(X)-v(Y))/\sqrt2,\qquad Z=|U|,
$$
for independent uniform $X,Y$. In the subspace antisymmetric under exchange of $X,Y$, $U$ is a unit eigenvector at $\beta$ and the rest of the spectrum lies at or above $\gamma$. Indeed differences of the two orders of a pair of distinct orthonormal eigenvectors, divided by $\sqrt2$, give an orthonormal basis there, and the eigenvalues are the sums for those pairs. This also works when $\beta=0$.

For $t\ge0$ let $u_t=\operatorname{sgn}(U)\min(Z,t)$ and
$$
        C(t)=\mathbb E U u_t=\mathbb E Z\min(Z,t).
$$
The symbol $C(t)$ in this clipping calculation is separate from the FEI constant. The clip is nondecreasing and 1-Lipschitz, so its squared difference across an edge is at most its difference times the original difference. Consequently
$$
 \beta C(t)^2+\gamma(\|u_t\|_2^2-C(t)^2)
       \le\langle u_t,L u_t\rangle
       \le\langle u_t,L U\rangle=\beta C(t)
$$
on this product graph. In particular
$$
 \boxed{\displaystyle
        \|u_t-C(t)U\|_2^2\le\eta C(t)(1-C(t)),\quad
       t C'(t)\ge a C(t)(1-C(t))+t^2\Pr(Z>t).}                  \tag{1}
$$
For the derivative use $tC'(t)=C(t)-\|u_t\|_2^2+t^2\Pr(Z>t)$ off the finitely many positive atoms. This last identity also holds with the right derivative at those atoms. The first inequality has the exact variance interpretation for the multiplier $\min(1,t/Z)$ under the probability weighting $Z^2$.

There is a unique $t_*>0$ with $C(t_*)=1/2$, since $C$ is continuous and strictly increasing until it reaches one. Integrate the log odds using (1) on $0<C<1$, with continuity at the endpoints, to get
$$
 C(t)\le(t/t_*)^a\quad(0<t\le t_*),\qquad
 1-C(t)\le(t_*/t)^a\quad(t\ge t_*).
$$
With $t_j=2^j t_*$ for $j\in\mathbb Z$, this implies
$$
               M_j=t_j^2\Pr(Z>t_j)\le4\cdot2^{-a|j|}.            \tag{2}
$$
For $j\le0$ use $M_j\le C(t_j)$. For $j\ge1$ use $M_j\le 2(1-C(t_j/2))$ by retaining $Z>t_j$ in the expectation. This is a bound over all scales, with no dependence on $N$ or on the mass of the smaller sign class.

## 2. A two-value approximation

There exists a mean-zero, unit, two-valued table $z$ with
$$
                         \|v-z\|_2^2\le2\eta.                    \tag{3}
$$
Choose $c$ with $\mathbb E[v|v-c|]=0$. This continuous function of $c$ is 1 below the range and $-1$ above it. Then $|v-c|$ minus its mean is perpendicular to $1,v$, so its variance is at most $\beta/\gamma$ by contraction of edge differences. Let $b$ be the sign of $v-c$, fixing a common tie rule. Then $v$ differs from $c+b\mathbb E|v-c|$ in squared norm at most $\eta$. The sign must be nonconstant since the best constant has squared error one and $\eta<1$. Project $v$ onto the span of $1,b$. Its centered normalized binary direction $z$ can be oriented so $\langle v,z\rangle\ge\sqrt{1-\eta}$. This gives (3).

## 3. A tail integral with sharp limiting constant

For any real table $w$ write
$$
  \mathcal L(w)=\int_{\mathbb R}\sqrt{p_w(t)(1-p_w(t))}\,dt,
                  \qquad p_w(t)=\Pr(w>t).
$$
This is a seminorm. To see this, list the values in descending order $w_1,\ldots,w_N$. Put $b_i=\sqrt{(i/N)(1-i/N)}$ for $0\le i\le N$. Then $\mathcal L(w)=\sum_i w_i(b_i-b_{i-1})$. The weights are nonincreasing by concavity, so this is the maximum over permutations of linear forms, using exchanges of adjacent out-of-order entries. It is unchanged by sign reversal as seen from the integral. Also $\mathcal L(w)\ge\|w-\mathbb Ew\|_2$, by integrating centered threshold indicators and using the triangle inequality. Equality holds for every two-valued table.

For $U_w=(w(X)-w(Y))/\sqrt2$ and a median $m$ of $w$,
$$
 \Pr(w>m+t)\le\Pr(|U_w|>t/\sqrt2),\qquad
 \Pr(w<m-t)\le\Pr(|U_w|>t/\sqrt2)\quad(t>0).
$$
Indeed put the other sample on the opposite side of the median, including equality, and count the two orders. Integrating on either side gives
$$
        \mathcal L(w)\le 2\sqrt2
           \sum_{j\in\mathbb Z} \big[t_j^2\Pr(|U_w|>t_j)\big]^{1/2}.
                                                                    \tag{4}
$$
The scale $t_*$ here may be any positive number. For $w=v$ take the scale of §1. With $S(x)=\sum_{j\in\mathbb Z}2^{-x|j|}=(1+2^{-x})/(1-2^{-x})$ for $x>0$, (2) gives
$$
                  1\le\mathcal L(v)\le 4\sqrt2\,S(a/2).           \tag{5}
$$
For $0\le\eta\le1/128$ there is a sharper estimate
$$
             \boxed{\displaystyle
    \mathcal L(v)\le1+2\sqrt2\,(160\eta)^{1/4} S(1/8).}            \tag{6}
$$
Here is why $L^2$ approximation alone need not be used to control an unbounded number of levels. For the $z$ in (3), $|U_z|$ has just one positive value $R$, of probability $R^{-2}$. The clipping functions $C_z(t)=\mathbb E |U_z|\min(|U_z|,t)=\min(1,t/R)$ and $C(t)$ differ by at most $2\|U-U_z\|_2\le2\sqrt{2\eta}$ by the Lipschitz bound and Cauchy–Schwarz. Thus $1/4\le t_*/R\le3/4$. In particular
$$
           t_j^2\Pr(|U_z|>t_j)\le 4\cdot2^{-|j|/2}
$$
by direct substitution for $j\le1$, with zero for $j\ge2$. For the residual $w=v-z$, apply a union bound at $t_{j-1}=t_j/2$ to (2) and this estimate. This gives
$$
           t_j^2\Pr(|U_w|>t_j)\le
                   \min\{2\eta,\,80\cdot2^{-|j|/2}\}.
$$
The first bound is Markov and (3). In the second the constant $80$ suffices since $4\cdot 8\sqrt2<80$. Bound the minimum by the geometric mean. Use (4), subadditivity and $\mathcal L(z)=1$ to obtain (6). In particular $\mathcal L(v)\to1$ uniformly as the ratio of eigenvalues tends to zero, including graphs with very unequal sides.

The proof at zero requires no division by $\beta$. An $L^2$ error without estimates on the tails would not justify the same conclusion. See [limitations and examples](FAILURES.md).
