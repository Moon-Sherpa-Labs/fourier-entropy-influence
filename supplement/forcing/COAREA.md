# Transferring the sign comparison to an isolated eigenvector

Use uniform binary inputs, probability inner products and natural logs. Write $C=\sup H(f)/I(f)$ on nonconstant signs in all dimensions. Let $A$ have maximum degree at most $d$ in the $n$-cube and $B$ be all remaining edges. Let $v$ have mean zero, norm one and satisfy $L_B v=\beta v$ with $0\le\beta=\lambda_2<\lambda_3=\gamma$. Use $a=1-\beta/\gamma$, $S(x)$ and $\mathcal L$ from [CLIPPING](CLIPPING.md). For finite $C$ we obtain
$$
 \boxed{\displaystyle
   \sqrt{H(\widehat v^2)+2}\ \le\
      \sqrt{Cd+2}\,\mathcal L(v)
                +3\sqrt C\,(n\beta)^{1/4} S(a/4).}              \tag{1}
$$
In particular, if $d\to\infty$, $\beta/\gamma\to0$ and $n\beta=o(d^2)$, then
$$
                   H(\widehat v^2)\le (C+o(1))d.                 \tag{2}
$$
There is **no** assumption bounding $\|v\|_\infty$, its fourth moment, or the relative sizes of its two approximate level sets. Equation (1) is a transfer using the unknown sign constant. It does not establish finiteness.

## 1. A triangle inequality for the entropy cost

For a real table $g$ let $m=\|g\|_2^2$ and $T(g)=\sum_s\widehat g(s)^2\ln(m/\widehat g(s)^2)$, omitting zero terms. Put $T(0)=0$. Then
$$
                       \mathcal N(g)=\sqrt{T(g)+2m}
$$
is a norm. Indeed, for $g=u+t w$ with $m>0$,
$$
 \frac{d^2}{dt^2}T(g)=
  2\sum_s\widehat w(s)^2\ln\frac m{\widehat g(s)^2}
        -4\|w\|_2^2 +4\frac{\langle g,w\rangle^2}m
$$
off the finitely many isolated roots. The sum is nonnegative, so adding $2m$ gives a convex function. The first derivative is continuous through a coefficient root by $x\ln|x|\to0$, and a line through the zero table is handled directly by homogeneity. Therefore $\mathcal N^2$ is convex. Its unit sublevel set is symmetric and convex, and $\mathcal N$ is positive off zero and positively homogeneous of degree one. Applying convexity to the two unit rescalings proves the triangle inequality. Compare [the earlier curvature argument](../replacements/KERNEL.md).

Let $D_t=\{v>t\}$ and $p(t)=\Pr(D_t)$. Integrate the tables $w_t=\mathbf1_{D_t}-p(t)$ to get $v$. This is a finite sum of distinct tables weighted by the lengths of the intervals on which they occur. For the sign $f_t=2\mathbf1_{D_t}-1$,
$$
             T(w_t)\le H(f_t)/4\le C|\partial D_t|/(2N),
                          \qquad N=2^n.                         \tag{3}
$$
The first inequality separates the empty label and uses that the nonempty coefficients are twice those of $w_t$. It also holds for constant thresholds. The second uses both endpoints of every changing edge. In $A$, at most $Nd\min(p,1-p)$ edges cross the threshold. Since $\min(p,1-p)\le2p(1-p)$, the triangle inequality gives
$$
      \mathcal N(v)
       \le \sqrt{Cd+2}\,\mathcal L(v)
             +\sqrt C\int_{\mathbb R}\sqrt{|\partial_B D_t|/(2N)}\,dt .
                                                                    \tag{4}
$$
No sign endpoint is selected as a pointwise approximation to $v$.

## 2. Integrating the heavy boundary

Choose a median $m_0$ of $v$ and $t_j$ from CLIPPING. Cover the two half lines by intervals at distances $[\sqrt2\,t_j,2\sqrt2\,t_j]$ from $m_0$. Each interval $J$ has length $\sqrt2\,t_j$. On the upper side each edge meeting its interior in a threshold crossing has an endpoint with $v>m_0+\sqrt2\,t_j$. On the lower side the corresponding condition is $v<m_0-\sqrt2\,t_j$. On either side, at most $nN\Pr(Z>t_j)$ edges qualify by the median comparison of CLIPPING, with $Z=|v(X)-v(Y)|/\sqrt2$. The integrated crossing lengths do not exceed the corresponding absolute edge differences. Thus
$$
 \int_J\frac{|\partial_B D_t|}{2N}\,dt
             \le\tfrac12\sqrt{n\beta\Pr(Z>t_j)}
$$
by Cauchy–Schwarz on edges and $\mathcal E_B(v)=\beta$. A second Cauchy–Schwarz, in $t$, gives
$$
 \int_J\sqrt{|\partial_B D_t|/(2N)}\,dt
       \le 2^{-1/4}(n\beta)^{1/4}
                     [t_j^2\Pr(Z>t_j)]^{1/4}.
$$
Use CLIPPING (2), sum on both sides and note $2^{5/4}<3$. This proves (1). Equations (5)–(6) of CLIPPING prove (2) with uniform error under the stated asymptotic conditions. The argument includes a zero second eigenvalue with positive third eigenvalue.

For a fixed ratio bound $\beta/\gamma\le r<1$ and $n\beta\le K d^2$, (1) and the rough bound CLIPPING (5) give a finite multiple of $C+1$ for the normalized spectral entropy whenever $C$ is finite. This latter implication does not require any decay of the eigenvalue ratio.
