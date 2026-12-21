# A lower degree bound when large values of a replacement are controlled

Use the independent blocks and notation of [BLOCKS](BLOCKS.md), with $F=U(-1)^Z$, $p=2^{-r}$, $\lambda=mp\ge1$. Now let $g$ be **real**, $\|g\|_2=1$, and use the law $\widehat g(B)^2$ for its degree $D_g$. All norms are probability norms on their indicated probability spaces. Fix an exponent $u\ge1024$, and set
$$
 t_*=\left(\frac{u}{40\ln u}\right)^2,\quad
 N=\lceil12e t_*\lambda\rceil,\qquad
 d=\lfloor\lambda\sqrt{t_*}/10\rfloor,\qquad
 b=\exp[-\lambda-\tfrac N2\ln(N/\lambda)] .
$$
Assume $N\le m$ and put $M=\|g\|_u\ge1$. Then
$$
 \boxed{\begin{aligned}
 \eta&=\Pr(D_g\ge r(d+1)/4)^{1/2}+\exp[-r(d+1)/16],\\
 \eta\le b&\quad\Longrightarrow\quad
       |\mathbb E Fg|\le\eta+3M e^{-3\lambda/2}.
 \end{aligned}}                                                  \tag{1}
$$
This will give a lower bound of order $r\lambda u/\ln u$ even for a fixed, arbitrarily large $u$ as the blocks grow. [The construction](JACKSON.md) attains that order up to an absolute factor when $U=1$.

## 1. A varying bound on the binomial average

Use $h(z)=\mathbb E[Ug\mid Z=z]$, its degree-$d$ projection $P$ in the binomial law, and the polynomial average $Q(t)=\mathbb E_{\mathrm{Bin}(m,t/m)}P$ of BLOCKS. Its equation (3) uses only the unit norm. Hence the hypothesis $\eta\le b$ implies
$$
 |h(z)-P(z)|\le1\quad (z=0,\ldots,N),\qquad
 \|h(Z)\|_u\le M .
$$
By the pointwise probability bound there, $|h(z)|\le M b^{-2/u}$ on this grid. Since $12e t_*\le N/\lambda\le 34t_*$, one has $b^{-2/u}\le2^N$. Indeed $(2\lambda/N+\ln(N/\lambda))/u\le (2+\ln34+2\ln u)/u<\ln2$. Using the Newton basis through order $d\le N$ now gives $|P(z)|\le 2M2^N3^z$ at integers $z>N$. At $0\le t\le \lambda t_*$ the part of the binomial average on this tail costs at most $2M2^N\sum_{z>N}4^{-z}\le M$ in absolute value.

To handle the rest, put $x=t/\lambda$ and use the likelihood of $m$ independent bits of bias $xp$ relative to bias $p$. It depends only on their count. With $s=u/(u-1)$ its $s$-norm is
$$
         [p x^s+(1-p)y^s]^{m/s},\qquad y=(1-xp)/(1-p).
$$
At $x\le1$ the likelihood is bounded above by $(1-p)^{-m}$ and has mean one, so its $s$-norm is at most $\exp(2\lambda/u)$. If $1\le x\le t_*$ then $0\le y\le1$ and the expression in brackets is at most $1+px(x^{s-1}-1)$. Since $\ln t_*/(u-1)\le1$, $x^{s-1}-1\le2(s-1)\ln t_*$. Thus the norm is at most $\exp(2t\ln t_*/u)$. Applying Hölder to the expectation of $|h|$ and including the error one and the tail bound gives
$$
          |Q(t)|\le 3M\exp(2\lambda/u+2t\ln t_*/u)
                              \quad(0\le t\le\lambda t_*).       \tag{2}
$$
## 2. Extrapolating a polynomial with an affine upper bound on its logarithm

If a polynomial of degree at most $d$ has $|Q(t)|\le A e^{Bt}$ for $0\le t\le T$, $B\ge0$, then for $v>0$,
$$
          |Q(-v)|\le A\exp\big(2d\sqrt{v/T}+B\sqrt{vT}\big).       \tag{3}
$$
To verify this apply the maximum modulus principle in $z$ on the unit disk to
$$
     z^d Q\big(T(2+z+z^{-1})/4\big)\exp[-BT(1+z)/2].
$$
The singularity at zero is removable. On the circle the real part of $T(1+z)/2$ equals the argument of $Q$, so the modulus is at most $A$. Evaluate at $z=-e^{-h}$, $h=\operatorname{arcosh}(1+2v/T)\le 2\sqrt{v/T}$. The point maps to $-v$ and $1-e^{-h}\le h$, proving (3). Replacing the right side of (2) everywhere by its maximum over the interval would lose this square-root dependence.

Apply (3) with $v=\lambda/(1-2p)\le2\lambda$, $T=\lambda t_*$ and $B=2\ln t_*/u$. Use the negative-parameter identity in BLOCKS. Relative to $3M$, the log bound for $|\mathbb E (-1)^Z P(Z)|$ is at most
$$
   -2\lambda+\frac{2\lambda}{u}
       +2d\sqrt{2/t_*}
       +\frac{2\sqrt2\lambda\sqrt{t_*}\ln t_*}{u}
       \le-\tfrac32\lambda .
$$
Indeed the last two positive terms divided by $\lambda$ are at most $\sqrt2/5$ and $\sqrt2/10$, using $\ln t_*\le 2\ln u$. Cauchy–Schwarz on $h-P$ proves (1).

## 3. Consequences

Suppose $\lambda\to\infty$, $r/u\to\infty$, $u\ge1024$ fixed or varying, and $|\mathbb E Fg|\ge \rho_0$ for fixed $\rho_0>0$. Suppose $M\le e^\lambda$. Eventually $N\le m$, $e^{-r(d+1)/16}\le b/2$ and the upper bound of (1) under its premise is less than $\rho_0$. In fact $-\ln b=O(\lambda u^2/\ln u)$ while $r(d+1)\ge r\lambda u/(400\ln u)$. Thus
$$
 \Pr\left(D_g\ge \frac{r\lambda u}{1600\ln u}\right)
                 \ge b^2/4>0 .                                  \tag{4}
$$
It follows that $\deg g\ge r\lambda u/(1600\ln u)$. For any integer $k$ growing faster than $\lambda u^2/\ln u$, the $k$-norm of $D_g$ has the same lower bound up to a $1-o(1)$ factor, by taking the $k$th root. This is uniform over all admissible $g$. In particular, if the allowed ratio of the degree or the order-$\lceil r\lambda\rceil$ norm to $r\lambda$ is a fixed finite number, one can fix $u$ large enough that the normalized replacement must have $u$-norm exceeding $e^\lambda$. No bound on that norm was assumed in [the integer criterion](INTEGER.md).
