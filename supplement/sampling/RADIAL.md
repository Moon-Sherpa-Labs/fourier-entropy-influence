# How fast the optimum can grow with the number of symmetric blocks

All entropies are in nats. Fix $r,m\ge1$. Write $B_{m,r}$ for the largest $H/I$ for nonconstant signs on $r$ blocks of $m$ fair bits each, invariant under all permutations within each block independently. This imposes no permutation invariance on the blocks as a collection. As before $C_r$ is the unrestricted fair-bit optimum in dimension $r$, $L=\ln2$, $h$ denotes binary entropy, and $I$ counts only changes on single-bit flips.

Let $a_m$ be the influence and $\rho_m$ the variance divided by influence of the threshold at $c=\lfloor(m-1)/2\rfloor$, negative through weight $c$ and positive above. For every $m,r$,
$$
 \boxed{\ B_{m,r}\ \le\ \max\{4L,\ 2+\rho_m C_r\}+\epsilon_m,\quad
 \epsilon_m=\rho_m(6.4+L+4\ln(m+1))+
              \frac{8(1-L)}{m}+\frac{4L}{m\rho_m} .\ }             \tag{1}
$$
Here $\epsilon_m=O(\ln(m+1)/\sqrt m)$. In particular if $\ln r=o(\sqrt m)$ as $m$ tends to infinity, $B_{m,r}\to4L$, or **four bits**. For odd $m$ we have the sharper, uniform statement
$$
 \boxed{\quad
 \sup_{r\ge1}\left|B_{m,r}-\max\{4L,\ 2+C_r/a_m\}\right|
                  \longrightarrow0\qquad(m\to\infty\text{ odd}).\quad} \tag{2}
$$
The specific rate hypothesis is unnecessary when $C_r=o(\sqrt m)$. The unrestricted $C_r$ still occurs in the proof. The argument does not use the earlier computer-assisted threshold switch certificate.

## 1. The largest variance per flip

For the threshold at $t$, let $K$ be a fair binomial of size $m$, $b_t=\Pr(K=t)$, $p_t=\Pr(K\le t)$, $v_t=4p_t(1-p_t)$, $i_t=2(m-t)b_t$, $R_t=v_t/i_t$. Reflect the cut to $0\le t\le c$. The ratio $R_t$ is nondecreasing there. Indeed write $A_t=p_t(1-p_t)$, $D_t=(m-t)b_t$ and set $A_{-1}=D_{-1}=0$. Successive differences obey
$$
 \frac{A_t-A_{t-1}}{D_t-D_{t-1}}
   =\frac{1-p_t-p_{t-1}}{m-2t}
   =\frac{\sum_{j=t+1}^{m-t}b_j}{m-2t}.
$$
In passing from $t$ to $t+1$ one deletes the two outer terms of this average, each no larger than any remaining term by binomial symmetry and unimodality. The denominator differences $(m-2t)b_t$ are positive. Thus $A_t/D_t$ is a nondecreasing running weighted average. This proves $R_t\le\rho_m$. It is enough here to compare individual transition variances because the variance of a whole profile is their sum less a nonnegative cancellation term, whereas influences add [exactly](../radial/TRANSITIONS.md). This establishes the maximum for all symmetric profiles.

For $x=1-2t/m$, the [binomial estimates](../radial/SYMMETRIC.md) give
$$
 R_t\le2/(mx),\qquad
                  3/(4\sqrt m)\le\rho_m\le1.64/\sqrt m.           \tag{3}
$$
For the lower bound the central variance is one for odd size, and $1-b_{m/2}^2\ge3/4$ for even size by the central probability product. The central influence equals the expectation of the threshold sign times $2K-m$, by summing the binomial differences. Apply Cauchy–Schwarz.

## 2. Charging the joint information

For each block regard its weight as one input symbol with binomial law. Use the components $f_A$ from [HALVES](HALVES.md). They pull back to the sums of the original Walsh terms with occupied block set $A$. With $\ell(k)=\ln(1/b_k)$ and $E_j$ the block average,
$$
 P\le\sum_{j=1}^r\mathbb E\left[\ell(K_j)(f-E_j f)^2\right].         \tag{4}
$$
Indeed at a word of weights $k_A$, $f_A^2/p_A\le\prod_{j\in A}1/b_{k_j}$. Multiply the log inequality by $f_A^2$ and average. For each fixed $K_j$, the summands $f_A$ with $j\in A$ are mutually orthogonal in the other inputs. Their sum is $f-E_j f$. This proves (4) even when terms vanish.

Fix the outside inputs. On the resulting sign profile $g(K)$ with transition set $\mathcal R$, let $K'$ be independent with the same law. Jensen gives the first comparison below, with a more precise equality from the conditional variance formula,
$$
 \begin{aligned}
 \mathbb E \ell(K)(g(K)-\mathbb E g)^2
 &=4\mathbb E[\ell(K)\mathbf1_{\{g(K)\ne g(K')\}}]-
                                      \mathbb E\ell(K)\operatorname{Var}g\\
 &\le\sum_{t\in\mathcal R}v_t
   \big(\mathbb E[\ell(K)\mid K\le t]+\mathbb E[\ell(K)\mid K>t]\big).
 \end{aligned}
$$
More precisely, passing to the sum also discards $8\mathbb E[\ell(K)\lfloor N(K,K')/2\rfloor]$ where $N$ counts separating transitions. This follows from the odd/even identity in [TRANSITIONS](../radial/TRANSITIONS.md). Each conditional mean is the conditional entropy plus the negative log of the side probability. Reflect as needed, so $p_t\le1/2$. Put $D(x)=L-h((1-x)/2)$. We have $-\ln p_t\le mD(x)+\ln(m+1)$, since the binomial law of parameter $t/m$ has a mode at $t$ of mass at least $1/(m+1)$ by the consecutive ratio, including $t=0$. Compare its mass with $b_t$. The other negative log is at most $L$. Each conditional entropy is at most $\ln(m+1)$.

By [the conditional position code](../radial/BLOCKS.md), for $d_j=|S\cap B_j|$ and $M_j=\mathbb E[m h(d_j/m)]$,
$$
 H(f)\le H(A)+\sum_j M_j+V\ln m .
$$
Indeed the exact identity subtracts a conditional relative entropy and uses $\ln d_j$ only on active blocks. Now $H(A)\le(C_r+6.4)V+P$. The block activations $v_j$ equal the outside means of the profile variances. The walk price $M_j$ equals the outside mean of the profile price by Parseval in the other bits. The [even-walk estimate](../radial/WALK.md) bounds each profile price by the sum of threshold prices, with the exact cancellation in TRANSITIONS. Thus, putting $K_m=6.4+L+4\ln(m+1)$, the whole numerator is bounded by the sum over blocks and outside-averaged transitions of
$$
         i_t\left[2L+2(1-L)\frac{4(t+1)(m-t-1)}{m^2}
                              + R_t(mD(x)+C_r+K_m)\right].         \tag{5}
$$
The denominator is the corresponding sum of $i_t$ exactly. There is no termwise bound on the actual Walsh probabilities by those of the thresholds.

## 3. Interpolating between the two endpoint bounds

Let $z=R_t/\rho_m$, $b=2/(m\rho_m)$, $u=2L-1>0$. Then $z\le\min(1,b/x)$ by (3). Define
$$
                   F(x)=L-D(x)/x-(1-L)(1-x^2).
$$
On $[0,1]$ use the continuous endpoint values. We have $F\ge0$. In fact $D(x)=\sum_{j\ge1}x^{2j}/[2j(2j-1)]$, so $(D(x)/x)'\ge1/2+x^2/4>2(1-L)x$ on the open interval by the quadratic discriminant. Hence $F$ decreases to zero. Also $D(x)\le L x^2$ by the series and $F(x)\ge u-Lx$. Therefore
$$
            u z\le F(x)+Lb.
$$
To verify this, for $x\le b$ use $z\le1$. For $x\ge u/L$ use $z\le b/x$. On the interval $b\le x\le u/L$ if nonempty, the convex function $ub/x-u+Lx$ is at most its endpoint value $Lb$.

Now the fraction in (5) is at most $1-x^2+4/m$, and $R_t m D(x)\le2D(x)/x$. Thus the bracket in (5) is at most
$$
 4L-2F(x)+8(1-L)/m+R_t C_r+\rho_m K_m
       \le (1-z)4L+z(2+\rho_m C_r)+\epsilon_m .
$$
This proves (1). No transition is needed for constant sections.

## 4. Lower examples

A one-point sign on a single block gives ratio tending to $4L$ by the [direct calculation](../radial/SYMMETRIC.md). Unused blocks are permitted. Together with $C_r\le 2\ln r+4L$ from [TWISTS](TWISTS.md), this gives the stated limit under $\ln r=o(\sqrt m)$.

At odd $m$ the central threshold $g$ is balanced. Substitute independent copies for all inputs of a sign attaining $C_r$, one copy per block. The outer label law is exactly the activation law and given this label the occupied blocks have independent internal laws of $g$, which has no empty mass. Consequently the resulting ratio is
$$
                          C_r/a_m+H(g)/a_m .
$$
This includes $r=1$. The [return-walk limit](../radial/WALK.md) shows $M(g)/a_m\to2$ with $M(g)=\mathbb E m h(|S|/m)$. At each degree $d$ the label is uniform by symmetry and $\ln\binom md\ge m h(d/m)-\ln(m+1)$ by the same binomial mode comparison as above. Thus $H(g)\ge M(g)-\ln(m+1)$. Conversely $H(g)\le M(g)+\ln(m+1)$ by the degree chain rule. As $1/a_m=\rho_m\le1.64/\sqrt m$, we have $H(g)/a_m\to2$. Both lower examples have errors independent of $r$, proving (2). At even $m$ the central threshold has nonzero mean and this balanced composition identity does not apply.
