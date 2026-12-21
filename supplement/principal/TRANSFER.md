# A quantitative bound at the limiting control price

Use the uniform cube of $k$ control signs and natural logs. Let $r$ be **any real function** of squared norm one. Use two different probability laws
$$
 w(y)=2^{-k}r(y)^2,\quad D(y)=\ln r(y)^2,\qquad
 u(A)=\widehat r(A)^2,\quad a=|A|.
$$
Ignore zero weights. Put $h(p)=-p\ln p-(1-p)\ln(1-p)$ and
$$
 \psi(v)=\ln2-h(1/2+\sqrt{v(1-v)}),\quad
 P(a)=k\psi(a/k).
$$
At $k=0$ set $P=0$. Let $Q(a)$ be either $P(a)$ or $2a$. For $R\ge2$ put $\beta=R\operatorname{atanh}(1/R)$. Then
$$
 \boxed{\quad
 \mathbb E_u(t-\beta Q)_+\le\mathbb E_w(t-D)_+ + c_Q R
 \quad}                                                            \tag{1}
$$
for every real $t$, where $c_P=4$ and $c_{2a}=\ln2$. In particular
$$
 \mathbb E_u(t-Q)_+\le\mathbb E_w(t-D)_+
 + c_Q R+\frac{\mathbb E_u\min(Q,t_+)}{3(R^2-1)}.                  \tag{2}
$$
The last fraction follows by summing the power series for $\beta-1$, and comparing the two positive parts at each label. Thus the remainder is at most $9+5(\mathbb E_u\min(Q,t_+))^{1/3}$ by taking $R=\max(2,(\mathbb E_u\min(Q,t_+))^{1/3})$. The order in $t$ is necessary for general real functions by [the band example](LOWER.md). This is a comparison between two distributions. It makes no coupling or independence assumption.

This uses the comparison of quadratic forms underlying [the earlier selection argument](../lifting/TRANSFER.md). The two reflected affine estimates below are added before applying the scalar cutoff.

## 1. A family of operator inequalities

Let $\mathcal N$ denote the Walsh degree multiplier. For $b\in[0,1/2]$ take the two affine operators with multipliers
$$
 K_b^+(a)=k\psi(b)+\psi'(b)(a-kb),\qquad K_b^-(a)=K_b^+(k-a).
$$
At zero use the right derivative. By [PRICE §1](../lattice/PRICE.md) the first is $c+\lambda a$ with $c,\lambda\ge0$, and dominates $P(a)$. The same domination holds for the second by reflection. In particular $K_0^+=2\mathcal N$. For a one-bit real function of squared norm one and squared nonconstant coefficient $v$, the entropy of its square is exactly $\psi(v)$. The tangent therefore bounds it above. Homogeneity, tensorization of entropy as in [GRAPH §1](../channels/GRAPH.md), and summing the corresponding one-bit forms give
$$
           \operatorname{Ent}(z^2)\le\langle z,K_b^+ z\rangle,
 \qquad \operatorname{Ent}(Y)=\mathbb E[Y\ln(Y/\mathbb E Y)].
$$
All inner products here use uniform measure. The zero function costs zero.

Set $K=K_b^+$. For $p\ge2$,
$$
 \langle |z|^{p-2}z,Kz\rangle\ge
 \frac{4(p-1)}{p^2}\langle |z|^{p/2},K|z|^{p/2}\rangle .
$$
For the constant part this is $4(p-1)/p^2\le1$. For each edge take nonnegative endpoint values $s,t$ and apply Cauchy–Schwarz to the integral of $(p/2)x^{p/2-1}$ between them. Opposite signs only increase the left side for prescribed magnitudes. This proves the form comparison since the coefficient of $\mathcal N$ is nonnegative.

Take $z=e^{-\tau K}z_0$, $z_0\ne0$, and $p=1+e^{4\tau}$. Differentiating $\ln\|z\|_p$ gives
$$
 \frac{p'\operatorname{Ent}(|z|^p)/p^2
             -\langle|z|^{p-2}z,Kz\rangle}{\mathbb E|z|^p}\le0.
$$
Zero coordinates have the continuous derivative contribution zero. At $\tau=\frac14\ln((R+1)/(R-1))$, $p=2R/(R-1)$. By duality $\|e^{-\tau K}z\|_2\le\|z\|_{2R/(R+1)}$. Multiplication by full parity conjugates $K_b^+$ to $K_b^-$ and preserves every norm used. For any strictly positive density $v$ of mean one, Hölder gives
$$
  \|z\|_{2R/(R+1)}^2\le\mathbb E[z^2 v^{-1/R}].
$$
Since $2\tau=\beta/R$, the quadratic form order is
$$
           e^{-\beta K_b^\pm/R}\ \preceq\ M_{v^{-1/R}},           \tag{3}
$$
with $M$ denoting multiplication on inputs. The spatial density is common to all tangents.

## 2. Integrating the comparisons

For positive operators $X\preceq Y$,
$X(1+X)^{-1}\preceq Y(1+Y)^{-1}$. Inversion reverses order, by conjugating the positive definite matrices by the inverse square root of the smaller one and diagonalizing. Subtract the inverses from the identity.

For $Q=2a$ use (3) at $b=0$ with the plus sign, multiplying both sides by $e^{x/R}$ before applying this increasing function. Evaluate on $r$ and pass to $v=(r^2+\delta)/(1+\delta)$, $\delta\downarrow0$. All terms are bounded and the zeros of $r$ have zero weight. With $\sigma(z)=1/(1+e^{-z})$ this proves
$$
 \mathbb E_u \sigma((x-\beta Q)/R)\le\mathbb E_w\sigma((x-D)/R).
$$
Integration from $-\infty$ to $t$ proves (1) by $s_+\le R\ln(1+e^{s/R})\le s_++R\ln2$.

For $Q=P$, assume $k\ge1$ and $t>0$. For each $0<x<\beta k\ln2$ choose $b\in(0,1/2)$ by $x=\beta k\psi(b)$. **Add** the two left sides of (3) before applying the increasing function. The right side doubles inside that function. At a frequency $a$, put $v_a=\min(a,k-a)/k$. The sum on the left includes the term from the nearer end. Following the same comparison and limit gives
$$
 \mathbb E_u \sigma\left(\frac{\beta k(b-v_a)\psi'(b)}R\right)
       \le \mathbb E_w\sigma\left(\frac{x-D}R+\ln2\right).          \tag{4}
$$
This avoids a factor of two on the integrated spatial loss.

Write $t_0=\min(t,\beta k\ln2)$. Integrating the right side over $0<x<t_0$ costs at most $\mathbb E_w(t_0-D)_++R\ln3$ by extending the lower limit to $-\infty$. On the left compare to $\mathbf1_{x>\beta P(a)}$. Only $b>v_a$ can give a deficiency, bounded after integration by
$$
 \int_{v_a}^{1/2}\beta k\psi'(b)
              \exp[-\beta k(b-v_a)\psi'(b)/R]\,db
            \le (2+(\ln2)/e)R.                                  \tag{5}
$$
Indeed for $v_a<1/2$ put $m=(v_a+1/2)/2$. On $[v_a,m]$ the derivative lies between $\psi'(v_a)/2$ and $\psi'(v_a)$. This follows from concavity and the increasing ratio $\psi'(b)/(1/2-b)=4\operatorname{atanh}(z)/z$, $z=2\sqrt{b(1-b)}$, using the series at zero. Integrating the exponential with these bounds costs $2R$. On $[m,1/2]$ use $z e^{-z}\le1/e$ for $z\ge0$, so the integrand is at most $R/(e(b-v_a))$. The interval is empty for $v_a=1/2$. This proves (5), hence (1) at $t_0$. For larger $t$, both sides before adding the error increase by $t-t_0$ since $D\le k\ln2$ and $\beta P\le\beta k\ln2$. The remaining degenerate cases $t\le0$ or $k=0$ are immediate.
