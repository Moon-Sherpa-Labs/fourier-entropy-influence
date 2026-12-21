# Quantifying the entropy change from overlapping frequencies

This note bounds the original term $L_R$ in the [relocation test](RELOCATION.md). It also gives a family of Boolean signs for which the effect of moving a rare pure parity to an unoccupied destination is of order the square root of the probability of the rare event. These signs do not disprove FEI. There is no assumption that they maximize the ratio.

## 1. A centered estimate

Use the notation of RELOCATION. Set $p_J=\widehat w(J)^2/\mu$ and, on its positive support, put $r_J=\widehat v_R(J)/\widehat w(J)$. Under $p$ we have
$$
 \mathbb E r=0,\qquad \mathbb E r^2=x_R=M_R/\mu .
$$
The first identity uses the **input** disjointness of $v_R$ and $w$. With $P(t)=\phi(1+t)-\phi(t)$ and $Z_J=\log_2(1/p_J)-C|J|$, direct expansion gives
$$
 \frac{L_R}{\mu}=\mathbb E P(r)+2\mathbb E[r Z],\qquad
 \boxed{\quad\frac{|L_R|}{\mu}
       \le (9+2\sqrt{\operatorname{Var}_p Z})\sqrt{x_R}.\quad}       \tag{1}
$$
Indeed $\phi(a b)=a^2\phi(b)+b^2\phi(a)$, and the constant $\log_2(1/\mu)$ drops out. Only the variance, with the two parts of $Z$ combined, enters the estimate.

To prove the constant nine let $\log^+ t=\max(0,\log_2 t)$ for $t>0$. For $t\ne0$,
$$
 -8\le P(t)/t+4\log^+ |t|\le 2/(e\ln2).
$$
For $0<t\le1$, $P$ is concave since $P''(t)=4\log_2(t/(1+t))$. Use $P(0)=0$, $P(1)=-8$ and $P'(0)=-2/\ln2$. For $t=-a$, $0<a\le1$, bound $(\phi(a)-\phi(1-a))/a$ using $\phi(a)/a\le2/(e\ln2)$ and $\phi(1-a)/a\le 2/\ln2$. For $|t|>1$ use the identity $P(t)/t+4\log_2|t|=P(1/t)/(1/t)$.

Put $s=(\mathbb E r^2)^{1/2}$. If $s=0$ the result is immediate. Otherwise subtract the midpoint of the displayed interval before multiplying by $r$ and taking expectations. Its contribution vanishes. Also
$$
 \left|\mathbb E r\log^+ |r|\right|
 =\left|\mathbb E r\big(\log^+ |r|-\log^+ s\big)\right|
 \le 2s/(e\ln 2).
$$
Terms at $r=0$ are zero. For the inequality use $|\log^+ u-\log^+ v|\le|\log_2(u/v)|$ and $a|\ln a|\le(1+a^2)/e$ for $a>0$. Thus $|\mathbb E P(r)|\le(4+9/(e\ln2))s<9s$. Center $Z$ and use Cauchy-Schwarz to obtain (1).

If $E$ is one value of $b$ control bits, then $p$ is uniform and $\operatorname{Var}_p Z=C^2 b/4$. In this case one may instead bound the energy part by $C b$ after dividing by $\mu$. In fact the cross term $2\sum_J |J|\widehat v_R(J)\widehat w(J)$ equals $-\mu w(y_*)\sum_{i=1}^b v_R(y_*+e_i)$ at the single point $y_*$. Each summand is bounded by one in magnitude. For the entropy part alone the standard deviation in (1) is zero for a flat spectrum. Consequently
$$
                 L_R/\mu\le9\sqrt{x_R}+C\min(b,\sqrt{b x_R}).
$$
The expression $x_R$ can be extremely large even if the slice at $y_*$ is the only pure parity slice.

## 2. An explicit family where the square root is needed

Let $m\ge2$ be even, $D=2^m$, $N=D^2$, and write $y=(u,v)$ with $u,v\in\mathbb F_2^m$. Use the symmetric matrix $A$ with $m/2$ diagonal blocks $\left(\begin{smallmatrix}0&1\\1&1\end{smallmatrix}\right)$. Then $A^2=A+I$ and $A^3=I$. Define
$$
 b_B(u,v)=(-1)^{u\cdot Bv},\qquad
 F(y)=\tfrac12(1-b_I-b_A-b_{A^2}).
$$
The product of the three signs is one, so $F$ is a sign, with $F(0)=-1$. Write $x$ for three extra bits and $R$ for the set of all three. Let $g(x)$ be $-1$ when the first two bits are both zero and $+1$ otherwise. Then $\alpha=\mathbb E g=1/2$. Consider the two signs
$$
 f(x,y)=
 \begin{cases}
 \chi_R(x), & y=0,\\
 \chi_R(x)\,g(x)F(y), & y\ne0,
 \end{cases}\qquad
 f'(x,y)=
 \begin{cases}
 1, & y=0,\\
 f(x,y), & y\ne0 .
 \end{cases}
$$
The changed region has mass $\mu=1/N$. No other $y$ slice is a pure parity up to sign. The destination $\varnothing$ is absent from the other slices because the third $x$ bit is always present. The source coefficient on other slices is $\alpha F(y)$, and $M_R=\alpha^2(1-\mu)$.

We claim
$$
 \boxed{\displaystyle
           \frac{H(f)-H(f')}{\sqrt\mu}\ \longrightarrow\
                       \frac34\log_2 3 .
 }                                                               \tag{2}
$$
In particular no universal $O(\mu\log(1/\mu))$ upper bound on the entropy lost in this move is possible. The influence of the signs in this example is unchanged except on edges meeting $y=0$, and differs by at most $2(2m+3)\mu$ using the endpoint bound.

**Calculation.** Summing over $u$ first shows that $\widehat b_B(s,t)=D^{-1}(-1)^{t\cdot B^{-1}s}$ for these three invertible $B$. Their inverses permute the same symmetric matrices, so
$$
     N\widehat F(s,t)=\tfrac N2\mathbf1_{(s,t)=0}
              +\begin{cases}-3D/2,& F(s,t)=-1,\\D/2,& F(s,t)=1.\end{cases}
$$
The first alternative occurs $(N+3D)/4$ times, since for each nonzero $s$ the vectors $s,As$ are independent, and $s=0$ imposes no constraint. In particular the two possible values after inclusion of the origin correction can coincide when $m=2$.

Take $w=\mathbf1_{\{0\}}$ and $v_R=\alpha(F+w)$. The ratios of §1 are $r=\alpha(N\widehat F+1)$ under the uniform law. The destination gains precisely $T(w)$. Thus $H(f)-H(f')=\mu\mathbb E P(r)$, by (1) with the energy coefficient set to zero. Taylor expansion, or integrating the first derivative of $\phi$, gives
$$
 P(r)=-4r\log_2|r|-(2/\ln2)r+O(\log(2+|r|))
$$
with a bounded error on compact sets and zero conventions. Since $\mathbb E r=0$, divide by $D$ to get
$$
       \mathbb E P(r)/D=-4\mathbb E[(r/D)\log_2|r/D|]+o(1).
$$
The single origin term in the last expectation is $O(\log D/D)$. Elsewhere $r/D$ tends to $-3\alpha/2$ and $\alpha/2$ with probabilities tending to $1/4$ and $3/4$, respectively. Substitution proves (2).

**Finite checks and their limit.** The [checker](skew_checks.py) evaluates both complete transforms through 19 input bits. At $m=2$ the entropy change has the opposite sign to the limit. At $m=4$ it already has the limiting sign. Both signs are certified by integer powers. The [other reported ratios](skew-checks.txt) are numerical diagnostics. The proof of (2) uses the formula for every even $m$.

The family has a common parity factor in the third data bit before the move, so it cannot be a positive-ratio maximizer. The obstruction applies to a proposed general inequality on the entropy change. It leaves open a stronger inequality using the other optimality conditions simultaneously.
