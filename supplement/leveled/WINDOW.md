# How small can the allowed edge errors be?

Use the common tolerance $U_d(\rho)$ of [LIMITS](LIMITS.md) and keep its amplitude grid. The following results distinguish two rates. They were derived after the local review and are not attributed to it.

## 1. Fewer than two missed changes at every vertex

For all sufficiently large $d$ and $0\le\rho<4/d$,
$$
                  U_d(0)\le U_d(\rho)\le2(1-1/d)\ln2.             \tag{1}
$$
In particular every sequence with this eventual strict inequality has limit $2\ln2$ by [ZERO (2)](ZERO.md), even with positive tolerance.

Indeed $4/d<1/M$ eventually. Every absolute amplitude is the same by the grid, connectedness and the bound on magnitude differences. The mass condition forces amplitude one. No heavy edge changes. Each unchanged light edge contributes two at each incident vertex. With sum strictly below four there can be at most one such neighbor, so every sensitivity $s(x)$ is either $d-1$ or $d$.

The operator $L/2$ has Walsh eigenvalues $|S|$ and $(Lg)(x)/2=s(x)g(x)$ for signs. Under the Walsh law let $D=|S|$. By taking the inner product with $g$ and then the squared norm we get exactly $\mathbb E D=\mathbb E s$, $\mathbb E D^2=\mathbb E s^2$. Hence
$$
             \mathbb E[(D-d+1)(D-d)]=0.
$$
The product is nonnegative on integers, with exactly those two roots. Thus $D$ is supported on the same pair. Apply the degree-denominator argument in TAPER to obtain (1). In fact for any sign with $s\le d$ the same moments give
$$
       \Pr(D\notin\{d-1,d\})
           \le\tfrac12\mathbb E[(d-s)(d-s-1)] .
$$
This probability estimate alone does not imply that the original coefficients of lower degree have the denominator of an exactly low-degree sign.

At $\rho=4/d$ the degree inference fails. Use the three-bit sign with values $(-1,-1,-1,-1,-1,1,1,1)$ in integer word order. Its sensitivities are $(0,1,1,1,2,2,2,1)$ and its raw Walsh transform is $(-2,-2,-2,-2,-6,2,2,2)$. Multiply by parity on $d-2$ fresh bits. The result is balanced for $d\ge3$, has sensitivity in $[d-2,d]$ and degree $d+1$. Include all changing edges in $A$, complete to degree $d$ and pad to $d^2$. The first tolerance is met with equality at a vertex of sensitivity $d-2$. The others have zero deviation. This refutes the support conclusion at the endpoint. It is not a counterexample to the numerical entropy bound.

## 2. Recovering every sign ratio with smaller tolerances

Let $b_d\to\infty$ be any prescribed positive sequence with $b_d=o(\sqrt d)$. Give the common tolerance the value $\rho_d=b_d/\sqrt d$. If
$$
                b_d/(\ln d)^{3/4}\longrightarrow\infty ,
$$
then $U_d(\rho_d)\to C$. More generally for **every** such diverging $b_d=o(\sqrt d)$ the same conclusion holds on replacing the exceptional mass allowance $\epsilon_d$ by $e^{-b_d}$, or even on dropping that condition. These latter two versions are separate tests. The upper limit uses no rarity assumption, since $J\le d+\rho_d d/2$ from the pointwise sum and $T\le C J+3$ by LIMITS (6).

Here is the lower bound. In the amplitude construction keep $M=\lceil\sqrt d\rceil$ but use $w=b_d\sqrt d/20$ instead of $M\ln d$. For each fixed seed we have $w/M\to\infty$, $w/d\to0$ and $m/d\to1/I_0$. Thus the margin $3w-M$ tends to infinity, the cost on original directions is $O_f(\sqrt d)=o_f(w)$, the cost of added edges is at most $14w$, and each amplitude difference and heavy difference is at most $k/M\le\rho_d$ eventually. The probability of an amplitude below one is at most
$$
                   2\exp\{-I_0 b_d^2/(200 k^2)\}.
$$
This is eventually below $e^{-b_d}$ and under the additional growth assumption below $\epsilon_d$.

One must justify the entropy comparison when $b_d$ diverges very slowly. The construction depends on only $n_0=1+mk$ original bits. Both the product sign and the tapered real function have zero Walsh mass on labels using any of the other coordinates. Consequently (4) of LIMITS can use $n_0$ instead of $n$. Here $n_0/d$ stays bounded for a fixed seed. The norm error tends to zero, so $|T(g)-H(F)|/d\to0$ even if the error estimate with $d^2$ in place of $n_0$ fails to vanish after division by $d$. This smaller support comparison is used only in the lower construction. Taking the seed supremum last proves the claims, including the infinite case.

We have not located a complete transition between these rates. In particular (1) and the slow divergence variants do not resolve the case of $U_d$ at a fixed positive multiple of $1/\sqrt d$.
