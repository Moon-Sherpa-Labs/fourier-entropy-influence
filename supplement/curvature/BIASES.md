# A change of input biases with an explicit signed derivative

Use nats. Identify each input with a sign and let $f$ be any sign on $n$ fair bits. Extend $f$ as a multilinear polynomial, writing $b_A(x)=\partial_A f(x)$ for the mixed derivative at $x\in[-1,1]^n$, with $b_\emptyset=f(x)$. These derivatives are the signed averages on $A$, averaged with biases $x_j$ on the remaining bits. Hence $|b_A|\le1$. Put $u_i=1-x_i^2$, $u_A=\prod_{i\in A}u_i$. At fixed $x$, under the independent sign law of means $x_i$ the expansion into centered products has coefficients $b_A(x)$. Its label masses and a useful raw entropy are
$$
  p_A(x)=u_A b_A(x)^2,\qquad
  G(x)=\sum_A u_A\eta(b_A(x)^2)
       = H(p(x))+\sum_{i:u_i>0} v_i\ln u_i,\qquad
  v_i=\sum_{A\ni i}p_A=u_i\pi_i(x).
$$
Here $\eta(r)=-r\ln r$ with $\eta(0)=0$, and $\pi_i$ is the probability of a change in $i$, averaged over the other biased bits. These statements follow by orthogonality, taking the signed half-difference for the last identity. A deterministic input is fixed and contributes no occupied labels. In particular, $G$ is bounded, continuous and nonnegative, and $G(0,\ldots,0)=H(f)$.

Let $\nu$ be any symmetric probability law on $[-1,1]$ with $q_0=1-\int x^2\,d\nu(x)>0$. For $0\le s\le1$ independently on each coordinate use $\nu$ with probability $s$, otherwise a uniform endpoint. Write $q=sq_0$, $G_s=\mathbb E G(x)$, and let
$$
          D(p)=H(p)-\sum_i H_p(A_i\mid A_{-i})\ge0
$$
be the dual total correlation (each $A_i$ records occupation). We have $\mathbb E\sum_i v_i=q I(f)$ by averaging the flip events. The quantity $G_s$ is polynomial in $s$ even for a continuous $\nu$.

## 1. Signed first derivative

With $m=a^2+b^2$, set
$$
 \Gamma_\nu(a,b)=\frac{\int\eta(m+2xab)\,d\nu(x)
                      -[\eta((a+b)^2)+\eta((a-b)^2)]/2}{q_0}.
$$
It is nonnegative by concavity and vanishes if either amplitude is zero. It is symmetric and homogeneous of degree two. No sign choice of $a,b$ affects it. For every $i$ and $T$ omitting $i$, hold the other biases fixed and write
$$
     b_T(x)=a_{iT}+x_i b_{iT},\qquad b_{iT}=b_{T+i}(x).
$$
Then
$$
  \boxed{\quad sG_s'-G_s
        =q\sum_i\mathbb E_{-i}\sum_{T\not\ni i}u_T
                      \Gamma_\nu(a_{iT},b_{iT})
                             -\mathbb E D(p(x)).\quad}             \tag{1}
$$
The expectation on the first term uses all the other biases under the same rule. For a proof, group $T,T+i$ at fixed exterior. Suppress the indices on $a,b$. Their joint contribution to $G$ is
$u_T[\eta((a+x_i b)^2)+u_i\eta(b^2)]$. Subtract their contribution to $H_p(A_i\mid A_{-i})+v_i\ln u_i$. The remainder is exactly $u_T\eta(m+2x_iab)$, by the binary chain rule since the total pair mass is $u_T(m+2x_iab)$. At a fixed endpoint the conditional term vanishes. Now $sG_s'$ equals the sum over coordinates of the expected $G$ minus its expectation with that coordinate replaced by a fresh endpoint, by the affine dependence on the separate mixture parameters. Use $G=D+\sum_i [H_p(A_i\mid A_{-i})+v_i\ln u_i]$ with zero conventions. This gives (1) including degenerate pairs. No differentiation through a zero of an amplitude occurs.

If $\nu$ is a point at zero, $\Gamma_\nu=U$ in [CURVATURE](CURVATURE.md), and (1) specializes to the [hard restriction identity](../splitting/FLOW.md). For general $\nu$,
$$
  \lim_{s\downarrow0}\frac{G_s}{s q_0}
              =c_\nu I(f),\qquad
       c_\nu=\frac{\int\eta(x^2)\,d\nu(x)}{q_0}\le1 .
$$
Indeed at zero live coordinates the output is constant. With exactly one, a change gives a signed projection with raw cost $\eta(x^2)$ and no change gives zero. Use $\eta(x^2)\le1-x^2$. Consequently
$$
   \frac{G_1}{q_0}=c_\nu I(f)+
              \int_0^1\frac{sG_s'-G_s}{q_0s^2}\,ds .              \tag{2}
$$
Both contributions in (1) vanish for a single live coordinate and have order $O_f(s^2)$. The signed integral is finite for each sign.

## 2. Uniform interior biases

Take $\nu$ uniform on $[-1,1]$, so $q_0=2/3$ and $c_\nu=1/3$. Then
$$
 \frac32\min(a^2,b^2)\le\Gamma_\nu(a,b)\le2\min(a^2,b^2).           \tag{3}
$$
Both constants are sharp. By symmetry and scaling take $b=1$, $0\le a=z\le1$. Integrating $\eta$ over the interval with endpoints $(1\pm z)^2$ and subtracting the endpoint average gives
$$
   \Gamma_\nu(z,1)=\frac34
       \left(1+z^2-(1-z^2)^2\frac{\operatorname{atanh}z}{z}\right)
        = 2z^2-6\sum_{k=2}^\infty
                    \frac{z^{2k}}{(2k+1)(2k-1)(2k-3)}.
$$
For the integral use the primitive $-y^2\ln y/2+y^2/4$. The expansion follows from the geometric series integrated from zero to $z$. Endpoints use continuity, including the limit zero of the product with $(1-z^2)^2$ at one. Dividing by $z^2$ gives a decreasing function with limits two and $3/2$. Equality on the lower side is attained on equal magnitudes and the upper constant is approached at a vanishing nonzero ratio. The positive term in (1) for this law is thus bounded above by $2qI(f)$, using $\sum_T u_T b_{iT}^2=\pi_i(x)$. This particular upper estimate alone would give a divergent integral at zero.

More generally we have $\Gamma_\nu\ge U$ for symmetric laws after division by $q_0$ as follows. At $m>0$ use $z=2ab/m$. The contribution in the power series for $\Gamma_\nu/m$ at degree $2k$ is
$$
      \frac{z^{2k}}{2k(2k-1)}\frac{1-\int x^{2k}\,d\nu(x)}{q_0}.
$$
This follows by expanding the even part of $(1+zx)\ln(1+zx)$ and integrating, with absolute convergence at $|z|=1$. The second factor is at least one. In this comparison one cannot hold the negative term of (1) fixed when changing the bias law.

## 3. A comparison across all bias laws at the same retention

For $F(q)$ the ordinary restriction entropy at retention $q$, one has
$$
            \boxed{\quad |G_s-F(q)|\le 8 q I(f).\quad}             \tag{4}
$$
In fact any two independent symmetric bias rules of the same second moment $1-q$ on each bit obey this estimate. To prove it replace the laws one coordinate at a time. In a pair as in §1 the active term has unchanged expectation. For the inactive term put
$$
       L(x)=\tfrac12[\eta((a+xb)^2)+\eta((a-xb)^2)].
$$
It suffices to subtract any affine function of $x^2$ before comparing expectations. For $b\ne0$ use homogeneity to set $b=1$ (the scaling logarithm is affine after symmetrizing) and $z=|a/b|$. Set $g(y)=L(\sqrt y)$ in these new units. On $0<x\le1$, using $u\ln |u|=0$ at zero,
$$
   g'(x^2)=-1-\frac{(z+x)\ln|z+x|-(z-x)\ln|z-x|}{x}.
$$
For $z\ge2$, by the mean value theorem the quotient differs from $2+2\ln z$ by at most $2\ln2$, so subtract the affine slope $-3-2\ln z$. For $0\le z\le2$ use the following direct integral bound instead of a uniform derivative at $y=0$. For $0<x\le1$ the quotient equals $2+2\ln x+[(r+1)\ln|r+1|-(r-1)\ln|r-1|-2]$ for $r=z/x$. The bracket is $ \int_{-1}^1 \ln|r+t|\,dt$. It is at least $-2$ since it is minimized at $r=0$ by differentiation, and at most $2\ln(r+1)$. Hence the quotient is between $2\ln x$ and $2+2\ln3$. Subtract slope $-3$. The derivative of the remainder is between $-2\ln3$ and $2-\ln y$. On integrating from $y$ to one, the integral of $-\ln u$ is at most $1-y$, including $y=0$. Thus the absolute difference of that remainder from its endpoint is at most $3(1-y)$. Both regimes are covered by $4(1-y)$. For $b=0$ there is no change.

The difference between the two means is at most $8q b^2$. Multiply by $u_T$ and sum. Averaging the remaining coordinates gives $I_i$ because the corresponding biased pivotal probability averages to the original one. Summing over sites proves (4), without any restriction on the number of bits.

For $q_0$ fixed positive, the normalized signed integral in (2) is uniformly bounded above by a constant times influence **if and only if** the universal FEI bound holds. In one direction apply (4) to $F(q_0)\le C q_0 I(f)$ under FEI. For the other use the inequality $H(f)\le F(q_0)/q_0+2I(f)\ln(1/q_0)$ by integrating [FLOW](../splitting/FLOW.md) in nats from $q_0$ to one, then use (4). The cost of the replacement stays bounded even for very small $s$. The open issue is keeping cancellation over all scales.
