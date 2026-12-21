# The unshifted real modulus along a Gaussian path

This version starts at the actual sign and keeps every coordinate real. The kernel has a logarithmic singularity when the two contributions cancel at one input. All logs are natural.

Let $P$ be a real multilinear polynomial with $\sum_s a_s^2=1$, $\mu_i=\sum_{s\ni i} a_s^2$, $I=\sum_i\mu_i$, $H=-\sum_s a_s^2\ln a_s^2$. Let $X_i$ be fair independent signs, $N_i$ independent standard real normals independent of the signs. Set
$$
 Z_i=X_i e^{l_i/2},\qquad l_i=\sqrt{t_i}N_i-t_i/2,\qquad
 T(P)=\operatorname{Ent}_X(P(X)^2).
$$
Let $\mathcal E_i$ be the mean squared half-difference in $X_i$ as in [MODULUS](MODULUS.md). Define
$$
 R_i=\tfrac12\mathbb E_N\mathcal E_i(|P(Z)|),\qquad
 G_R=\tfrac12\sum_i t_i\mu_i-\mathbb E[P(Z)^2\ln P(Z)^2].
$$
The factor $1/2$ in $R_i$ corresponds to the time scale of [the Gaussian observation](GAUSSIAN.md).

**Theorem.** On every piecewise smooth nondecreasing time path from zero to infinity in every coordinate,
$$
 \boxed{\qquad H+2T(P)-25 I\le\sum_i\int R_i\,dt_i\le H+T(P).\qquad}       \tag{1}
$$
In particular for a Boolean sign the right side is exactly $H$ and the lower bound is $H-25I$. This compares a squared difference to entropy with no extra time randomization. There is no estimate here for the size of the integral divided by influence.

## 1. Differentiating at a cancellation

Condition on all variables other than $i$. Write $P(Z)=a+b Z_i$ and $x=a^2,\ y_0=b^2,\ y=y_0e^{l_i}$. The squared half-difference of $|P(Z)|$ in the sign $X_i$ equals $\min(x,y)$ pointwise. Thus $2R_i=\mathbb E\min(x,y)$ after averaging all signs and radii. Write the corresponding conditional mean of the entropy integrand as
$$
 K_R(x,y)=\tfrac12[\phi(\sqrt x+\sqrt y)+\phi(\sqrt x-\sqrt y)],
          \qquad \phi(w)=w^2\ln w^2,\quad \phi(0)=0.
$$
For $y>0$, except at $x=y$, differentiation gives
$$
 y^2(K_R)_{yy}= y-k(x,y),\qquad
 k(x,y)=\sqrt{xy}\operatorname{atanh}
          \sqrt{\frac{\min(x,y)}{\max(x,y)}} .
$$
Set $k=0$ for $xy=0$. Indeed $4y^2\partial_{yy}=v^2\partial_{vv}-v\partial_v$ for $v=\sqrt y$. Substitution of $\phi'(w)=2w(1+\ln w^2)$ and $\phi''(w)=6+2\ln w^2$ gives the formula. The first derivative is continuous at $x=y>0$, with locally integrable logarithmic singularity in the second derivative. It is locally absolutely continuous there by integrating from each side and passing to the limit. There is no point mass. For $t_i>0$ the conditional distribution of $y$ is continuous when $y_0>0$. Differentiation and Gaussian integration by parts therefore give
$$
             2\partial_iG_R=\mathbb E k(x,y)\ge
                        \mathbb E\min(x,y)=2R_i .                  \tag{2}
$$
For fixed $x,y_0>0$ the differentiated integrands have at most polynomial times exponential growth in log radius at the two infinite ends. One can integrate by parts on each side of the singular point, whose boundary terms cancel by continuity. When $x=0$ or $y_0=0$ check (2) directly. The inequality follows from $\operatorname{atanh} r\ge r$.

Here are uniform integrability details for (2). With $u=\ln(x/y)$ put
$$
 m(u)=\min(1,e^u),\quad \kappa(u)=e^{u/2}\operatorname{atanh}(e^{-|u|/2}),
 \qquad d(u)=\kappa(u)-m(u).
$$
Then $\min(x,y)=y\,m(u)$ and $k(x,y)=y\kappa(u)$. The positive series away from zero gives
$$
 d(u)=\sum_{j\ge1}\frac1{2j+1}
       \begin{cases} e^{-ju} & u>0,\\ e^{(j+1)u} & u<0 .\end{cases}
 \qquad \int_\mathbb R d(u)\,du=\sum_{j\ge1}\frac1{j(j+1)}=1.     \tag{3}
$$
Tilting the normal distribution by $e^{l_i}$ changes its mean in $l_i$ from $-t_i/2$ to $t_i/2$. In this tilted law $u$ is normal with mean $\ln(x/y_0)-t_i/2$ and variance $t_i$. Hence the conditional mean of $k$ is bounded by $y_0(1+1/\sqrt{2\pi t_i})$. This bound allows the derivative to be averaged over the remaining coordinates, and is integrable at time zero. For positive own time the convolutions are continuous even at vanishing amplitudes, by the bound at $y_0=0$ and by translation to $-\infty$ of the normal mean at $x=0$. On bounded time boxes the other squared amplitudes have a common integrable majorant, by the finite monomial sums.

As in [GAUSSIAN §3](GAUSSIAN.md), with signs in place of phases,
$W_{\rm c}-G_R=\mathbb E_Y T(P_Y)$ for the real posterior polynomial. Conditional two-point entropy and tensorization give $T(P_Y)\le2\sum_i\min(\pi_i,1-\pi_i)$ by [the two-point bound](../channels/GRAPH.md), since one may swap the two coefficients at any site by multiplying by its character without changing the square. Thus the difference tends to zero at infinity. At zero $G_R=-T(P)$. The chain rule and (2) give
$$
                   \sum_i\int \mathbb E k(x,y)\,dt_i=2(H+T(P)).
                                                                    \tag{4}
$$
To include paths on the boundary, shift all times by a common positive constant, integrate on each finite segment, then let the constant decrease to zero. Use the integrable bound $\mu_i(1+1/\sqrt{2\pi t_i})$ against $dt_i$, which assigns zero mass to $t_i=0$, and continuity of $G_R$ by domination. Taking limits at infinity proves (4). This already gives the upper bound in (1).


## 2. Comparing the singularity with a shifted decision level

The following elementary comparison uses the Gaussian spread of the tested coordinate only. For $U$ normal of **any** mean $a$ and variance $t>0$,
$$
 \mathbb E[2\kappa(U)-m(U)]\le \mathbb E m(U+8)+e(t),
 \qquad
 e(t)=\frac{2}{\sqrt{2\pi t}}
 \begin{cases}
 1&0<t<64,\\
 (8/7)e^{-t/128}&t\ge64 .
 \end{cases}                                                     \tag{5}
$$
For small $t$ just use (3) and $m(U+8)\ge m(U)$. Write $\lambda=1/8$. From the two series in (3)
$$
             \int d(u)e^{\lambda u}\,du\le 8/7 ,
$$
since the positive-side integral for term $j$ increases by the factor $j/(j-\lambda)\le 8/7$ and the negative-side integral decreases.

Suppose $t\ge64$, $a=\lambda t$. Remove the constant factor in the normal density, leaving $e^{\lambda u-u^2/(2t)}$. The mass of $m(u+8)-m(u)$ against this weight is at least
$$
 e^{-1/2}\int_{-8}^0(1-e^u)e^{\lambda u}\,du
 \ \ge\ e^{-1/2}[8(1-e^{-1})-8/9]>16/7 .
$$
The last strict comparison uses $e^{-1/2}>3/5$ and $e^{-1}<3/8$, both from the elementary exponential series. Thus $D(u)=2d(u)-[m(u+8)-m(u)]$ has nonpositive mean. This persists for all $a\le\lambda t$. Indeed $D$ is negative on $u\le-8$ by $2d(u)\le 2e^{2u}/[3(1-e^u)]$, strictly increasing on $(-8,0)$ to infinity and positive on $u>0$. The density ratio to the law at $\lambda t$ is decreasing. Bounding that ratio by its value at the sign change from below on the negative part and from above on the positive part proves the assertion.

When $a>\lambda t$, the normal density at $u$ is at most
$e^{\lambda u-\lambda^2 t/2}/\sqrt{2\pi t}$. This follows by completing the square in the density multiplied by $e^{-\lambda u}$. Keeping $2d$ alone now gives (5). The error satisfies
$$
       \tfrac12\int_0^\infty e(t)\,dt\le
          \frac{16}{\sqrt{2\pi}}+\frac{64}{7}<16.
$$
In the tail bound the integral of $e^{-t/128}/\sqrt{2\pi t}$ was extended down to zero.

## 3. Paying for the changed decision level

Multiply (5) by $y_0$ and use the tilt in §1. The resulting shifted term is the mean of $\min(y,e^8x)$. For fixed Gaussian observations, average over the remaining signs by concavity. Orthogonality and the change of measure in GAUSSIAN yield
$$
       2\mathbb E k(x,y)-\mathbb E\min(x,y)
             \le \mathbb E_Y M_8(\pi_i)+\mu_i e(t_i),\qquad
       M_A(z)=\min(z,e^A(1-z)).                                    \tag{6}
$$
All zero branches are included. In particular if one random amplitude vanishes before averaging the shifted term at that point is zero.

For every $A\ge0$ and every prior on the binary labels, the same Gaussian observation satisfies
$$
     \sum_i\int \mathbb E_Y M_A(\pi_i)\,dt_i
                    \le 2H+2(A+1)I .                              \tag{7}
$$
Write $v(z)=z(1-z)$ and $g(z)=[M_A(z)-v(z)]/v(z)^2$ on $(0,1)$. It is nonnegative. With $z_0=e^A/(1+e^A)$,
$$
 \int_0^1 (1-z)g(z)\,dz=
 \int_0^{z_0}\frac{dz}{1-z}+\int_{z_0}^1(e^A/z^2-1/z)\,dz
        =-\ln(1-z_0)+1+\ln z_0=A+1 .
$$
For $g_r=\min(g,r)$ continuously extended to the endpoints, take $b_r''=-g_r$ and $b_r(0)=b_r(1)=0$. Thus $0\le b_r(z)\le b_r'(0)z\le(A+1)z$. By [the posterior differential](DEFICIT.md), the drop in $\sum_j\mathbb E b_r(\pi_j)$ per unit of time $t_i$ is at least $\tfrac12\mathbb E g_r(\pi_i)v(\pi_i)^2$, keeping only the diagonal and using nonnegativity of the others. Integrating and taking monotone limits proves the bound for $M_A-v$ including deterministic posteriors. The variance integrates to $2H$ by the same posterior formula for information, proving (7).

Integrate (6), apply (4), (5) and (7), and recall $\mathbb E\min(x,y)=2R_i$. This gives
$$
    4(H+T(P))-2\sum_i\int R_i\,dt_i\le 2H+(18+32)I,
$$
as required. There is no constant comparison $\kappa\le C m$ before smoothing, because their ratio diverges at zero log ratio.

## 4. Consequence for cancellation and limitations

For a sign, the integral of $\mathbb E[k(x,y)-\min(x,y)]/2$ is at most $25I$ by (1) and (4). Thus even selecting subintervals and sites after inspecting the time path cannot enlarge that loss beyond $25I$. By the same concavity used in (6), $2R_i\le\mathbb E m_i$ where $m_i=\min(\pi_i,1-\pi_i)$. Applying (7) at $A=0$ bounds the integral of $\mathbb E m_i/2-R_i$ by $26I$ for a sign. This quantifies the loss from forgetting the input signs inside the minimum. It leaves the entire leading entropy term possible. The calculations apply also to the normalized linear polynomial on $n$ sites with all singleton amplitudes $1/\sqrt n$, which has $I=1$ and $H=\ln n$. For $n>1$ its value at all plus inputs is $\sqrt n$, so it is outside the sign hypothesis.
