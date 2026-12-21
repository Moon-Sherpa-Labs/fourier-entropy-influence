# Cutoff quantifiers and uniform error estimates

Use signs on finite binary cubes, natural logs, uniform $L^2$ norms and $C=\sup_{k\ge1}\max_{f:\,I(f)>0}H(f)/I(f)$, possibly infinite. The maximum at fixed $k$ is over signs. Set $n=d^2$, $N=2^n$, $d\ge2$, and let $A$ have degree $d$ everywhere, $B$ be its edge complement. All graphs are spanning subgraphs of the cube. All maxima below include the choice of graph. For real $|g|\le1$ put $p_s=\widehat g(s)^2$, $m_g=\sum_s p_s$, $T(g)=\sum_{s:p_s>0}p_s\ln(m_g/p_s)$ and $P_3(g)=\sum_{s\ne0}p_s(3-\ln p_s)$ with zero terms omitted. Thus $T(0)=0$. These quantities are continuous on the full closed ball.

## 1. Amplitude cutoff

Use $M=\lceil\sqrt d\rceil$, $w=M\ln d$, $\epsilon_d=\exp(-(\ln d)^{3/2})$ as in [TAPER](TAPER.md). Let $U_d(\rho)$ be the maximum of $T(g)/d$ under the following requirements.

* $g$ is mean zero, takes values in $[-1,1]\cap M^{-1}\mathbb Z$ and satisfies $\Pr(|g|<1)\le\epsilon_d$.
* At every vertex $x$, $\sum_{xy\in A}|g(x)+g(y)|+\sum_{xy\in B}|g(x)-g(y)|\le\rho d$.
* On $B$ edges $|g(x)-g(y)|\le\rho$. On all edges $\big||g(x)|-|g(y)|\big|\le\rho$.

Here and below edge sums at $x$ use its neighbors once. The parity on $d$ directions with those directions in $A$ is feasible even at zero. Write $U_d^{\rm tap}$ for the maximum with the exact two tolerances of TAPER. Then
$$
 \boxed{\displaystyle
 C=\lim_{d\to\infty} U_d^{\rm tap}
   =\lim_{d\to\infty}U_d(20w/d)
   =\lim_{\rho\downarrow0}\lim_{d\to\infty}U_d(\rho)
   =\lim_{\rho\downarrow0}\sup_{d\ge2}U_d(\rho).}                \tag{1}
$$
The inner dimension limit at every fixed $0<\rho<2$ is itself $C$. In contrast
$$
        \sup_{d\ge2}\lim_{\rho\downarrow0} U_d(\rho)
            =\sup_{d\ge2}U_d(0)\le2\ln2 <4\ln2\le C.              \tag{2}
$$
Thus exchanging the supremum and zero-error limit here **changes the answer**. The mass tolerance and grid in these definitions are functions of $d$ throughout. The claims are about these particular tests. Exact invariance on $B$ alone is a different condition.

### Uniform upper comparison and a rounding check

For every admissible input at $\rho<2$, choose any sign $b$ agreeing with $g$ wherever $|g|=1$. There is no balancing or local-sensitivity requirement on $b$. Then
$$
 I(b)\le d+2(n-d)\epsilon_d,\qquad
 \|g-b\|_2\le 2\sqrt{\epsilon_d},\qquad
 1-m_g\le\epsilon_d.                                             \tag{3}
$$
The first follows because no $B$ edge between two saturated endpoints can join opposite signs. Every possible changing $B$ edge touches the exceptional set, so there are at most $(n-d)N\epsilon_d$ such unordered edges. The light edges contribute at most $d$. This controls **average** influence only.

Generally for any sign $b$ and $g\ne0$ let $\delta$ be the total variation distance of their Walsh probabilities after normalizing $g$ to $g/\sqrt{m_g}$. By Parseval and Cauchy–Schwarz on the difference of squares,
$$
 \delta\le \|g/\sqrt{m_g}-b\|_2\le2\|g-b\|_2,\quad
 |T(g)-H(b)|\le h(\delta)+(\delta+1-m_g)n\ln2.                    \tag{4}
$$
For the second comparison use a coupling via the common part of the probabilities, then encode disagreement and a label on disagreement, in both directions. The factor $1-m_g$ accounts for the mass multiplier in $T$. For (3) and all sufficiently large $d$, the right side in (4) is at most
$$
    R_d=h(4\sqrt{\epsilon_d})+
             (4\sqrt{\epsilon_d}+\epsilon_d)d^2\ln2=o(1),
$$
as $4\sqrt{\epsilon_d}\le1/2$ eventually. These estimates have **no dependence** on the graph, the real function or its origin. For finite $C$ they yield simultaneously for all $0\le\rho<2$
$$
               U_d(\rho)\le C(1+2(d-1)\epsilon_d)+R_d/d.           \tag{5}
$$
This proof could replace the coarea argument for $T$ in TAPER. It does not assert that $b$ still passes the test.

For clarity, one can also obtain the needed asymptotic upper estimates on $P_3$ without the sharp variance comparison. Put $\phi(z)=z^2(3-\ln z^2)$ with $\phi(0)=0$. It is convex on $[-1,1]$ by $\phi''(z)=-4\ln|z|\ge0$ away from zero and derivative zero at zero. With $t$ uniform on $[-1,1]$, the sign $b_t=2\mathbf1_{g\ge t}-1$ averages to $g$, and $\mathbb E_t I(b_t)=J(g)=N^{-1}\sum_{xy}|g(x)-g(y)|$ by counting the separating interval for each unordered edge. By convexity on every nonempty coefficient,
$$
            T(g)\le P_3(g)\le\mathbb E_t P_3(b_t)
                            \le C J(g)+3 .                         \tag{6}
$$
Here $p_0\ln(m_g/p_0)\le m_g-p_0$ proves the first step, and $P_3(b_t)\le H(b_t)+3$. For the present class $J_B(g)\le 2(n-d)\epsilon_d$ by the same exceptional-edge count. Independently of rarity, (1) of TAPER gives $J(g)\le d+10w$ by summing at all vertices and dividing by $2N$. The stronger bound without the 3 in (6) is in [BONUS](../variance/BONUS.md). Finiteness of $C$ is used only conditionally for upper comparisons.

### Lower comparison, in the required order

For **each fixed** nonconstant seed $f$ on **each fixed** finite $k$, TAPER constructs admissible $g_d$ for **every** integer $d\ge d_0(f)$, with
$$
    T(g_d)/d\longrightarrow H(f)/I(f).
$$
In particular $d_0$ need not work for all seeds. With $I_0=I(f)$ the amplitude exception probability is at most $2\exp(-2I_0(\ln d)^2/k^2)$ since $m\le d/I_0$ and $w^2\ge d(\ln d)^2$. For fixed $I_0>0,k$ this is eventually at most $\epsilon_d$. The dimension needed is at most $1+kd/I_0+d$. The sensitivity margin at a positive amplitude is more than $3w-M$, which eventually exceeds $k$. The total amplitude-difference cost per vertex before the added edges is at most $(1+kd/I_0)k/M=o_f(w)$ and the individual amplitude change at most $k/M\le\ln d/M$ eventually. These checks are at every vertex, even when $a=0$, as detailed in TAPER. In (4) take the original balanced product sign, for which $\|g_d-b\|_2\le\sqrt{\epsilon_d}$. With $H_0=H(f)$ one obtains the explicit eventual error
$$
       \left|T(g_d)/d-H_0/I_0\right|
       \le R_d/d+\frac{H_0(4w+1+I_0)}{d I_0}.
$$
The gate and dimension thresholds and the last fraction are seed dependent. No comparison uniform over a seed chosen as a function of $d$ is being made.

Thus $\liminf_d U_d^{\rm tap}$ is at least each individual ratio, and only **now** take the supremum over seeds. Equivalently choose any real target $L<C$ and first choose a finite seed with ratio above $L$, then take $d$ sufficiently large for that seed. This includes every finite $L$ if $C=\infty$. Since $\ln d/M\le20w/d\to0$, the tapered class is contained in each of the other tests in (1) eventually. This proves the dimension limits using (5). For the supremum over all $d$, (5) handles the entire tail uniformly. On any fixed finite prefix the grid forces the zero-error test as $\rho\downarrow0$ (for example take $\rho d<1/M$ at each dimension in that prefix). In the zero-error test $|g|$ is identically one and the homogeneous-degree denominator proof of TAPER applies. Its bound is below $C$, since the one-point family has ratios tending to $4\ln2$ by its exact coefficients in [POINT](POINT.md). This proves the last equality in (1) and (2). The same dimension limits hold for $P_3/d$ by (6). Equation (2) is stated for $T$.

## 2. No pointwise sign rounding follows

Choose $A$ to be the $d$ light coordinate directions and take $r=\lceil d\ln d\rceil$ heavy directions (there is room eventually). Let $j$ count their ones, let $\chi$ be parity on the light bits and put
$$
                   g=\chi\,a(j),\qquad
              a(j)=\min(1,(2j-1)/M).
$$
This has mean zero, is on the grid and has **no zeros**. The exceptional mass is at most $2^{-r}\sum_{j\le M}\binom rj\le2^{-r}(M+1)r^M$, eventually below $\epsilon_d$. All $A$ contributions in TAPER vanish. The $B$ differences are at most $2/M$ per edge and at most $2r/M$ in sum, so (1) of TAPER holds eventually. Yet the sign of $g$ at an input with $j=0$ changes on all $r$ of those heavy directions. Its maximum sensitivity is at least $d+r$.

Even a single common threshold $b_t=2\mathbf1_{g\ge t}-1$, $-1<t<1$, fails to give a pointwise $O(d)$ guarantee. Fix the light parity so that for $t\ge0$ the sign is positive iff $a(j)\ge t$, and for $t<0$ it is positive iff $a(j)\le -t$. In both cases there is a transition before or at the first saturated layer. From the layer just below the transition at least $r-M$ additions cross it. This diverges relative to $d$. All these thresholds still satisfy (3). This example refutes a maximum-sensitivity inference even in the absence of ties at zero. It does not rule out an arbitrary modification of the exceptional vertices, for instance using $\chi$ here.

## 3. The graph spectral cutoff has a different boundary

Define $V_d(\lambda)$ by maximizing $T(g)/d$ for $|g|\le1$ and $g=\Pi_\lambda g$, where $\Pi_\lambda$ is the projection to eigenvalues of $L_B$ at most $\lambda$. This test uses no grid, no mass lower bound and no mean constraint. For all $d,\lambda\ge0$ in their stated domains, conditional on finite $C$,
$$
        V_d(\lambda)\le C(1+\sqrt{\lambda/2}).
$$
Indeed $J_A\le d$ and $J_B\le\sqrt{(n-d)\lambda m_g/2}$ by Cauchy–Schwarz over unordered edges. Use the sharp $P_3\le C J$ from [BONUS](../variance/BONUS.md) in [SPECTRAL](SPECTRAL.md). Alternatively (6) suffices with an extra $3/d$ for the large-dimension comparison. At fixed $d$ every sufficiently small positive cutoff gives the kernel because there are only finitely many graphs and eigenvalues.

For each fixed seed [REGULAR](REGULAR.md) eventually supplies $I_B\le e^{-d^{2/3}}$. From that point the bound
$$
  \left\|\frac{\Pi_{\lambda} e^{-(2n/\lambda)L_B}F}
                        {1+\sqrt N e^{-2n}}-F\right\|_2
    \le 2\sqrt N e^{-2n}+2\sqrt{n e^{-d^{2/3}}/\lambda}
$$
is uniform over every sign and graph satisfying this energy condition at positive $\lambda$. The denominator controls the sup norm by smoothing **before** projection. At $\lambda=e^{-\sqrt d}$ the error times $n$ tends to zero, enough for (4). Thus
$$
 C=\lim_{d\to\infty} V_d(e^{-\sqrt d})
  =\lim_{\lambda\downarrow0}\sup_{d\ge2} V_d(\lambda)
  =\lim_{\lambda\downarrow0}\liminf_{d\to\infty} V_d(\lambda)
  =\lim_{\lambda\downarrow0}\limsup_{d\to\infty} V_d(\lambda).
$$
For the lower bounds use monotonicity at fixed $\lambda>0$ once $e^{-\sqrt d}\le\lambda$, and take the supremum over fixed seeds after the lower limit as before. No assertion about existence of an inner dimension limit at **every** fixed $\lambda>0$ is needed. The two-sheet graph in [LOCAL](LOCAL.md) shows why substituting $\lambda=0$ into the approximation does not work. It does **not** show strict inequality for $\sup_d V_d(0)$ versus $C$. That question remains unresolved here.

For the sign test of REGULAR alone, $\sup_d$ after exact $I_B=0$ is also a separate question. Its near-saturation window $I_A\ge d-3d^{9/10}$ permits missing light changes. The exact signed relations in (2) above instead force every light edge to change and every heavy edge to agree.
