# A large degree moment forced by independent rare events

Use normalized Walsh coefficients on a fair binary cube, with entropy in nats. Choose $m$ disjoint blocks of $r\ge2$ bits, plus any other independent bits $x$. Let $J_i$ indicate one specified word on block $i$. Put
$$
 p=2^{-r},\quad \lambda=mp\ge1,\quad Z=\sum_{i=1}^m J_i,\quad
             F(x,y)=U(x)(-1)^Z ,
$$
where $U$ is any sign. For another sign $g$ on the same inputs write $B_g$ for a label sampled with probability $\widehat g(s)^2$, and $D_g=|B_g|$. No symmetry or gate dependence is required of $g$.

### A finite comparison

Take integers $\lambda\le N\le m$, $0\le d\le N$. With all the probabilities below under the Walsh law of $g$, define
$$
 T=\Pr(D_g\ge r(d+1)/4),\qquad
 \eta=\sqrt T+e^{-r(d+1)/16},\qquad
 b=\exp[-\lambda-\tfrac N2\ln(N/\lambda)] .
$$
Then
$$
 \boxed{\qquad \eta\le b\quad\Longrightarrow\quad
 |\mathbb E Fg|\le \eta+
       3\exp\big[-2\lambda+2d\sqrt{24e\lambda/N}\big].\qquad}    \tag{1}
$$
In particular at $d=\lfloor\sqrt{\lambda N}/20\rfloor$, correlation greater than $4e^{-\lambda}$ forces
$$
 \Pr\big(D_g\ge r\sqrt{\lambda N}/80\big)
       \ \ge\ \big[b-e^{-r(d+1)/16}\big]_+^2 .                  \tag{2}
$$
Indeed $\eta\le b$ would imply the upper bound $4e^{-\lambda}$ since $2\sqrt{24e}/20<1$. The right side of (2) may be zero. For the proof of (1), it suffices that $|g|\le1$ if $T$ denotes the unnormalized sum of squared coefficients on the stated tail.

## 1. An orthogonal expansion in the original bits

Put $W_i=(J_i-p)/\sqrt{p(1-p)}$. For $0\le j\le m$ let
$$
       P_j(Z)=\binom mj^{-1/2}
                  \sum_{|A|=j}\prod_{i\in A}W_i .
$$
Independence and standardization make these functions orthonormal. They depend only on $Z$ and are polynomials there of degree at most $j$, by expanding into elementary symmetric functions of $J_i$ whose values are $\binom Za$. They span the functions of $Z$, since $Z$ has all $m+1$ values with positive probabilities.

A single $W_i$ has zero constant coefficient and equal squared Walsh masses $1/(2^r-1)$ on all nonempty subsets of the block. Consequently $U P_j$ has label support touching exactly $j$ of the blocks. Within them the label consists of $j$ independent uniform nonempty subsets, conditional on which blocks are touched. Distinct choices have disjoint supports. Thus for $j>d$ the squared norm on degrees below $r(d+1)/4$ is at most $e^{-rj/8}$. The active block sizes stochastically dominate independent $\mathrm{Bin}(r,1/2)$ variables by resampling at zero, and the ordinary lower tail below $rj/4$ has this bound by the [bounded sum estimate](../leveled/REGULAR.md). The independent label of $U$ can only raise degree.

Let $h(z)=\mathbb E[U(x)g(x,y)\mid Z=z]$, and write $P$ for its orthogonal projection in $\mathrm{Bin}(m,p)$ onto the span through $d$. Then
$$
                        \|h-P\|_2\le\eta .                      \tag{3}
$$
In fact the expansion coefficients are $\langle g,U P_j\rangle$. In the vector indexed by $j>d$, the part from the high-degree projection of $g$ has Euclidean norm at most $\sqrt T$ by Bessel. In the remaining part the projected vectors $U P_j$ are still mutually orthogonal across $j$, by their different block counts, and each has norm at most $e^{-r(d+1)/16}$. Apply Bessel to their nonzero normalizations, using $\|g\|_2\le1$. The triangle inequality gives (3). This disjointness avoids a loss growing with $m$.

## 2. Extending boundedness from a grid

For $0\le z\le N$ we have
$$
 \Pr(Z=z)\ge e^{-2\lambda}(\lambda/z)^z
              \ge e^{-2\lambda}(\lambda/N)^N=b^2
$$
with the zeroth power taken as one. Use $\binom mz\ge(m/z)^z$, $\ln(1-p)\ge-2p$, and convexity of $z\ln(z/\lambda)$ to bound its maximum on the interval by the larger endpoint. Since $|h(z)|\le1$, (3) and $\eta\le b$ imply $|P(z)|\le2$ on these grid points.

Let $Q(t)=\mathbb E_{Z'\sim\mathrm{Bin}(m,t/m)}P(Z')$, polynomially extended to all real $t$. It has degree at most $d$, by taking expectations of $\binom{Z'}a$. Newton interpolation expresses $P(z)$ as $\sum_{a=0}^d\binom za\Delta^aP(0)$, where $\Delta$ is unit forward difference. This follows from the difference identity for the binomial basis. All $|\Delta^aP(0)|\le2^{a+1}$ since $a\le d\le N$. Hence for integers $z>N$, $|P(z)|\le 2\cdot3^z$. For $0\le t\le T_0=N/(12e)$,
$$
      |Q(t)|\le 2+2\sum_{z>N}(3et/z)^z\le3 .
$$
This step uses only grid values of $P$ and a binomial average. A bound between grid points of $P$ has not been assumed.

## 3. Evaluating at a negative parameter

The identity $u=\lambda/(1-2p)\le 2\lambda$ gives
$$
            (1-2p)^m Q(-u)=\mathbb E[(-1)^Z P(Z)] .
$$
This follows term by term since $-u/m=-p/(1-2p)$ and $1+u/m=(1-p)/(1-2p)$. For a degree at most $d$ polynomial bounded in magnitude by 3 on $[0,T_0]$,
$$
    |Q(-u)|\le 3\exp[d\,\operatorname{arcosh}(1+2u/T_0)]
             \le3\exp(2d\sqrt{u/T_0}).
$$
Indeed $v^{-d}Q(T_0(2+v+v^{-1})/4)$ is a polynomial in $1/v$ bounded by 3 on $|v|=1$. The maximum modulus principle gives the bound when $|v|\ge1$ by taking $v$ negative with $\ln|v|=\operatorname{arcosh}(1+2u/T_0)$. The second inequality follows from $\cosh x\ge1+x^2/2$.

Finally $|\mathbb E Fg|\le\eta+|\mathbb E(-1)^Z P(Z)|$ by (3) and Cauchy–Schwarz, and $(1-2p)^m\le e^{-2\lambda}$. This proves (1). It does not require a polynomial representation of $g$ in $J_i$ alone. Compare the earlier [gate-output obstruction](../activation/HIDDEN.md) and [exact degree test for events](../vector/LOW-DEGREE.md).

## 4. Growing moment orders

Suppose $\lambda\to\infty$, $r\to\infty$, and an integer $k$ satisfies $h_*=k/\lambda\to\infty$, $h_*\le r$. Let the correlation with $F$ be at least a fixed $\rho_0>0$. Then for all sufficiently large parameters
$$
      \boxed{\displaystyle
         \|D_g\|_k\ \ge\ \frac{e^{-2}}{80\sqrt2}\,
                      r\lambda\sqrt{\frac{h_*}{\ln h_*}}.}      \tag{4}
$$
Choose $N=\lfloor k/\ln h_*\rfloor$, so $\lambda\le N\le m$ eventually, $N\ge k/(2\ln h_*)$ and $-\ln b\le\lambda+k/2$. The ratio $r\sqrt{\lambda N}/k$ tends to infinity since it is at least $r/\sqrt{2h_*\ln h_*}$. Thus $e^{-r(d+1)/16}\le b/2$ eventually, and (2) gives a tail at least $e^{-2\lambda-k}/4\ge e^{-2k}$. Taking the $k$th root gives (4). Higher moment orders can also use (4) at a smaller order by monotonicity.

For $U=1$ this already obstructs a linear degree moment bound at any order comparable to $I(F)=2r\lambda$. The entropy is $m$ times the one-block entropy. In one block the empty mass is $(1-2p)^2$ and each nonempty mass is $4p^2$, so $H(F)/I(F)\to4\ln2$ as $r\to\infty$. Thus the obstruction can arise with bounded entropy ratio.
