# A bounded-function test with an exact graph spectral cutoff

This is a second form of [the regular graph limit](REGULAR.md). Use $n=d^2$, $N=2^n$, $d\ge2$, any $d$-regular set of cube edges $A$, and $B$ its complement. In ordinary counting coordinates let $\Pi_\lambda$ project onto the span of eigenvectors of $L_B$ with eigenvalue at most $\lambda$. The **graph spectrum** used in this cutoff differs from the **Walsh spectrum** used to compute entropy.

Let $\lambda_d=e^{-\sqrt d}$. For any real $g$ with $|g|\le1$ write $p_s=\widehat g(s)^2$, $m=\sum_s p_s=\mathbb E g^2$, $P_3(g)=\sum_{s\ne0}p_s(3+\ln(1/p_s))$ and
$$
                 T(g)=\sum_s p_s\ln(m/p_s).
$$
Take $T(0)=0$ and omit zero terms. Then the original Boolean constant $C$ in nats satisfies
$$
 \boxed{\qquad
 C=\lim_{d\to\infty}\max_{A,\ g=\Pi_{\lambda_d}g,\ |g|\le1}
             \frac{T(g)}{d}
  =\lim_{d\to\infty}\max_{A,\ g=\Pi_{\lambda_d}g,\ |g|\le1}
             \frac{P_3(g)}{d}.
 \qquad}                                                          \tag{1}
$$
The test space has rank at most $(1+o(1))2^d$ by [HEAT (2)](HEAT.md), taking time $2\ln d$. A uniform estimate is needed on its whole real unit ball for the supremum norm. A dimension bound on the space is insufficient on its own.

## 1. From the real tests back to signs

We have $0\le T(g)\le P_3(g)$. To see the second inequality the nonempty terms in $T$ are at most their counterparts with $m$ replaced by one, and $p_0\ln(m/p_0)\le m-p_0$ with the zero convention. By [the variance and coarea comparison](../variance/BONUS.md), after converting to nats,
$$
 P_3(g)\le C J(g),\qquad J(g)=\frac1N\sum_{\{x,y\}}|g(x)-g(y)|.
$$
This uses the known equality of the global sign suprema for $P_3/I$ and $H/I$ in that note. For mere finiteness one could instead use the elementary upper factor $C+3$. On $A$ the cost is at most $d$. On $B$ use Cauchy–Schwarz and $g^{\mathsf T}L_B g/N\le\lambda_d m$ to get
$$
                    J_B(g)\le\sqrt{(n-d)\lambda_d m/2}=o(1).
$$
This proves the upper limits for $C$ finite. Note that $m$ need not be bounded away from zero. Dropping the mass multiplier in $T(g)=m H(p/m)$ would change this argument.

## 2. Smoothing before projection

Use any sign $f$ from REGULAR (1), and write $K_t=e^{-tL_B}$. Take $t=2n/\lambda_d$ and $u=\Pi_{\lambda_d} K_t f$. In this paragraph norms $\|\cdot\|_2$ use the uniform probability on vertices. The following comparisons use different norms deliberately.
$$
 \begin{split}
 \|K_t f\|_\infty &\le1,\\
 \|u-K_t f\|_\infty
      &\le\sqrt N\,\|u-K_t f\|_2\le\sqrt N e^{-2n}=:\epsilon_d,\\
 \|K_t f-f\|_2^2
      &\le t f^{\mathsf T} L_B f/N=2t I_B(f)
                              \le4n e^{\sqrt d-d^{2/3}} .
 \end{split}                                                       \tag{2}
$$
The first follows from the Markov property, the second from the exact graph eigenvalue cutoff after smoothing, and the last from $(1-e^{-x})^2\le x$ for $x\ge0$. In particular $g=u/(1+\epsilon_d)$ lies in the exact specified space, satisfies $|g|\le1$, and has $\|g-f\|_2\le 2\epsilon_d+2\sqrt n\, e^{(\sqrt d-d^{2/3})/2}$. This is smaller than every inverse power of $d$ eventually. Directly projecting $f$ would give an $L^2$ error without enough room for the $\sqrt N$ in this supremum-norm check.

For completeness the Walsh law of $g/\sqrt m$ has total variation distance at most $\|g/\sqrt m-f\|_2\le2\|g-f\|_2$ from that of $f$, by factoring the difference of squares and applying Cauchy–Schwarz. Here $m\to1$ by (2). Two laws on $N$ points at total variation $\delta$ can be coupled with disagreement $\delta$ by taking their common part first. Coding the disagreement and then an arbitrary label on disagreement bounds the entropy difference by $h(\delta)+\delta\ln N$, where $h$ is binary entropy. Thus $T(g)=H(f)+o(1)$, including the change due to $m$ since $1-m\le2\|g-f\|_2$. This gives the lower limits in (1) by REGULAR. It also proves the infinite case.

More generally these arguments allow a cutoff $\lambda_d>0$ with $n\lambda_d=o(d^2)$ and $n e^{-d^{2/3}}/\lambda_d$ smaller than every inverse power of $d$ for the same two limiting comparisons. The rank estimate above was stated at the explicit cutoff only.

## 3. The remaining question

Can one uniformly bound $T(g)/d$ just for bounded real functions from these small graph spectral spaces? By (1) any finite numerical answer would give a universal sign bound with the same constant in nats. The question remains open here. The spectral spaces are close to the kernels in eigenvalue scale. Replacing them by kernels in the proof of (2) is unjustified. In particular small positive graph eigenvalues can occur, as in [the two-sheet example](LOCAL.md).
