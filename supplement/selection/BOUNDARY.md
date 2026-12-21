# A bound at the boundary of the weighted moment range

**Written proof for review.** Use a sign $f$ on any finite uniform binary cube, probabilities $p_S=\widehat f(S)^2$ for the expectation-normalized Walsh transform, degree $d=|S|$, and $I=\sum d p_S$. See [the direct flip convention](../extremal/NORMALIZATION.md). Use natural logarithms in this note, $0\ln0=0$, and omit terms of zero mass in logarithms. No pruning is used.

## 1. Result

For every $\beta>1$ there is an explicit finite $B_\beta$ such that, simultaneously for all subsets $E$ of nonempty labels of positive mass, with $m=\sum_E d p_S$,
$$
 \boxed{\displaystyle
  \sum_E p_S[\ln(1/p_S)-2d\ln d]
       \le m[B_\beta+(1+\beta)\ln(I/m)].}                         \tag{1}
$$
Use zero on both sides when $m=0$. In particular, for every $0<\theta<1/2$,
$$
 \boxed{\displaystyle
    \sum_{S\ne\emptyset}d^{\,1-2\theta}p_S^{\,1-\theta/d}
                           \le C_\theta I .}                       \tag{2}
$$
This includes the boundary $\alpha=1-2\theta$ of the [earlier strict range](MOMENTS.md). The subtracted cost in (1) still grows logarithmically per degree. The full degree weight in (2) with a positive $\theta$ would imply FEI. The argument does not give it.

Two changes to earlier restriction arguments matter here. The entropy of the selected mass is taken on nonempty labels without normalization. When a pair projects to a singleton, the selected fraction may differ between the two child signs. The unselected Fourier laws themselves are never changed.

## 2. Quantities and restriction identities

Take arbitrary fractions $0\le\lambda_S\le1$ on nonempty labels. Put $r_S=p_S\lambda_S$, $m=\sum d r_S$ and let $q_2=\sum_{d\ge2}r_S$. A subscript $i$ or $ij$ on $r$ denotes a singleton or a two-element label, respectively. Define
$$
 \begin{aligned}
 H_+&=\sum_{d\ge1}r_S\ln(1/r_S),&
 P&=\sum_{d\ge1}d p_S F(\lambda_S),\quad F(l)=\beta l\ln l+K l^2,\\
 Z&=\sum_{i\ne j}r_i r_j,&
 J&=\sum_{d\ge1}(d-1)r_S .
 \end{aligned}
$$
The sum in $Z$ is ordered. The parameter $K$ will be positive. For each direction $j$ to be fixed, and nonempty $T$ omitting $j$, set $k=|T|$, $a=\widehat f(T)$, $b=\widehat f(T+j)$, and
$$
 w=a^2+b^2,\quad u=b^2/w,\quad c=2ab/w,\quad
 W=r_T+r_{T+j}=wz,\qquad \tau=r_{T+j}/W .
$$
Omit zero $w$ and set selected child masses to zero if $W=0$. All pair expressions multiplied by $W$ are then zero. The uniform fixing of $j$ gives child Fourier probabilities $w(1\pm c)$. Choose selected child masses $W(1\pm h)$, with $|h|\le |c|$, always between zero and the Fourier probabilities. Fractions are the ratios, set to zero on zero probabilities. This gives the projection identity for the **mean** child selected masses. Discard the empty child label. Pairs at $T=\emptyset$ simply lose the singleton contribution. They require no choice of $h$.

For a functional $U$ put $\mathcal L U=(n-1)U-\sum_j\mathbb E_j U^{\rm child}$, averaging over the two values of bit $j$. In sums over pairs below take only $T\ne\emptyset$. Write $H_b$ for binary entropy in nats, $D$ for binary relative entropy,
$$
 \phi(h)=\ln2-H_b((1+h)/2),\qquad
 D_\pm(h\|c)=D((1+h)/2\|(1+c)/2).
$$
Direct expansion gives
$$
 \begin{aligned}
 \mathcal L H_+&=\sum_{j,T}W[H_b(\tau)+\phi(h)]
                        -\sum_{d\ge2}r_S\ln(1/r_S),\\
 \mathcal L P&=\sum_{j,T} k W\left[
    \beta(D(\tau\|u)-D_\pm(h\|c))+
    K z\left(\frac{(\tau-u)^2}{u(1-u)}-\frac{(h-c)^2}{1-c^2}\right)
                                  \right].                         \tag{3}
 \end{aligned}
$$
Use zero for indeterminate variance quotients on a deterministic support. Indeed $u=0,1$ forces $\tau=u$ and $|c|=1$ forces $h=c$. In the first identity the child entropy for one pair is $W\ln(1/W)-W\phi(h)$, and losing singleton $j$ cancels its entry in the subtracted parent entropy. For the second, the extra unit of degree at $T+j$ accounts, on summing, for all of $P$ including the lost singletons. What remains is $k$ times the difference of the parent and child averages of $F$ around the common mean $z$. The logarithmic part produces the two relative entropies. The two weighted variances of the fractions equal $z^2$ times the displayed quotients.

## 3. Controlling the entropy of which member of a pair occurred

Use any dummy mass $M\ge1$ at the empty label, independently of $p_\emptyset$. Put $q=\sum_{d\ge1}r_S\le1$ and $L(t)=(M+t)\ln(M+t)-M\ln M$. Normalize the augmented law by $M+q$. The sum of entropies of each membership bit conditioned on all others is at most the joint entropy, by the chain rule. Multiply back by $M+q$ and subtract the pairs at the empty label. This yields
$$
 \sum_{j,T}W H_b(\tau)-\sum_{d\ge2}r_S\ln(1/r_S)
 \le L(q)-\sum_i L(r_i)
 \le (1+\ln(M+1))q_2+\frac{Z}{2M}.                                \tag{4}
$$
Indeed the empty pairs contribute $r_i\ln(1/r_i)+L(r_i)$ each. The last bound uses $L'\le1+\ln(M+1)$ and $L''\le1/M$ on $[0,1]$, so $L(x+y)-L(x)-L(y)\le xy/M$ for $x+y\le1$.

The second term on the right of (4) is itself controlled by one restriction step. Write $u_{ij},h_{ij}$ for the parameters when fixing $j$ at the pair with $T=\{i\}$. Use zero on absent pairs. Then
$$
 \mathcal L Z\ \ge\ Z-8q_2-4\sum_{i\ne j}r_i u_{ij}.              \tag{5}
$$
To verify this, when fixing $j$ the expected product of distinct surviving singleton masses $i,l$ is
$$
 (r_i+r_{ij})(r_l+r_{lj})(1+h_{ij}h_{lj}).
$$
In the terms with $r_i r_l$, the product of the two $h$ values is at most $2(u_{ij}+u_{lj})$, since $h_{ij}^2\le c_{ij}^2\le4u_{ij}$. On summing ordered pairs this adds at most $4\sum_{i\ne j}r_i u_{ij}$ for fixed $j$. For the rest, use $1+h_{ij}h_{lj}\le2$. The change in the square of the sum of singleton masses when replacing $r_i$ by $r_i+r_{ij}$ for $i\ne j$ is at most $2\sum_{i\ne j}r_{ij}$, since both sums are at most one. Omitting the diagonal only reduces this change. Summing over $j$ costs at most $8q_2$. Every original ordered pair survives in $n-2$ directions, proving (5) for $n\ge2$. It is trivial for fewer bits.

## 4. Choosing the fractions

Let $R_k$ denote $\phi(h)$ minus $k$ times the bracket in (3). We give choices such that
$$
 R_k\le A_k\tau\quad(k\ge2),\qquad
 R_1\le A_1\tau-\delta u,\qquad \delta>0 .                       \tag{6}
$$
We use $\phi(c)\le2u$. One direct proof is to differentiate $\phi(2\sqrt{u(1-u)})$ on $0<u<1/2$. Its derivative is $2\sqrt{1-c^2}\operatorname{arctanh}(|c|)/|c|$, at most two since $\operatorname{arctanh}(x)\le x/\sqrt{1-x^2}$ by differentiating. Use continuity and symmetry for the rest. We also use
$$
 \beta' D(\tau\|u)+A\tau\ge
        -\beta'\ln(1-u+u e^{-A/\beta'})\quad(\beta'>0),            \tag{7}
$$
by subtracting the right side to obtain $\beta'$ times the relative entropy from the law with probability $u e^{-A/\beta'}/(1-u+u e^{-A/\beta'})$.

For $k\ge2$ choose $h=c$, so both child fractions equal $z$ on their support. Use (7) with $\beta'=k\beta$ and
$$
  A_k=-k\beta\ln(1-2/(k\beta))\le2+\frac{2}{(\beta-1)k}.
$$
The right side of (7) is at least $2u$ and the quadratic correction in $R_k$ is nonpositive. The upper estimate uses $-\ln(1-x)\le x+x^2/(2(1-x))$ and $k\ge2$.

For $k=1$ put
$$
 \begin{gathered}
 s=1-2^{-1/\beta},\quad u_*=(s+1/2)/2,\quad v_*=(s+u_*)/2,\\
 z_*=(1-u_*)-\sqrt{u_*(1-u_*)},\qquad K=4/z_*,\\
 A'=\beta\ln(8\beta/(\beta-1)),\quad A_1=4K+A'+\beta\ln(u_*/(u_*-v_*)),\\
 \delta=\min\{1,\ -\beta\ln(1-v_*)-\ln2,\ (\beta-1)/4\}.
 \end{gathered}                                                    \tag{8}
$$
Here $0<s<v_*<u_*<1/2$, so $z_*,\delta>0$. Three cases suffice.

* **$u\ge u_*$.** Use $h=c$. With $\beta'=\beta$ and $A=A_1$, (7) has right side at least $-\beta\ln(1-v_*)\ge\ln2+\delta$. Since $\phi(c)\le\ln2$ and $u\le1$, this proves (6), even at $|c|=1$.
* **$u<u_*$ and $z>z_*$.** Again use $h=c$. If $u=0$ the bound is immediate. Otherwise
$$
 R_1\le 2u-Kz\,\frac{(\tau-u)^2}{u(1-u)}
       \le 2u-\frac{Kzu}{1-u}+\frac{2Kz\tau}{1-u}
       \le -2u+4K\tau .
$$
* **$u<u_*$ and $z\le z_*$.** Use $h=\operatorname{sgn}(c)\sqrt{u/(1-u)}$, taking zero at $u=0$. Then $|h|\le |c|$ and $c=2h/(1+h^2)$. This choice respects the upper constraints on both child masses. In fact
$$
 \min_{\pm}\frac{1\pm c}{1\pm h}
    =(1-u)-\sqrt{u(1-u)}\ \ge z_* .
$$
This follows by substitution and monotonicity for $0\le u<1/2$. At $u=0$ (6) holds directly. Otherwise two further identities are
$$
 \phi(h)+D_\pm(h\|c)=-\ln(1-u),\qquad
 \frac{(h-c)^2}{1-c^2}=\frac{u}{1-u}.
$$
Indeed $(1\pm c)=(1\pm h)^2/(1+h^2)$, giving the first by substitution, and the second follows by squaring the rational expression for $c$. Therefore
$$
 \begin{aligned}
 R_1
 &\le \beta[-\ln(1-u)-D(\tau\|u)]
       -(\beta-1)\phi(h)+4K\tau .                                 \tag{9}
 \end{aligned}
$$
The quadratic terms here were bounded by
$Kz[2u\tau-\tau^2]/[u(1-u)]\le4K\tau$.
Apply (7) with $A'$ to the first term in (9), giving at most
$$
 A'\tau+\beta\ln(1+u e^{-A'/\beta}/(1-u))
      \le A'\tau+(\beta-1)u/4 .
$$
Since $\phi(h)\ge h^2/2\ge u/2$ by its second derivative, this proves (6) with coefficient $A_1$.

The cost in the third case is allowed to be the **sum** of $4K$ and $A'$. The construction needs the quadratic term at large $z$ and the different child fractions at small $z$.

## 5. Induction with the selected influence

Take $M=\max(1,2/\delta)$ and $D_0=1+\ln(M+1)+4/M$. Combining (3)–(6) gives
$$
  \mathcal L(H_+-P-Z/(2M))
     \le D_0 q_2+\sum_{d\ge2}d r_S A_{d-1}.           \tag{10}
$$
In detail, the $Z$ terms cancel. The error $(2/M)\sum r_i u_{ij}$ is covered by $\delta\sum_{i\ne j}(r_i+r_{ij})u_{ij}$ from (6). Each upper label of size $d\ge2$ appears $d$ times and $W\tau=r_{T+j}$.

Let $G(0)=G(1)=0$ and $G(d)=d\sum_{k=1}^{d-1}A_k/k$ otherwise. For a degree cost $g$ vanishing at zero,
$$
  \mathcal L\sum r_S g(d)
      =\sum_{d\ge1} r_S [d(g(d)-g(d-1))-g(d)].
$$
This follows by averaging projected masses, including the loss of a singleton. For $J$ the bracket is $\mathbf1_{\{d\ge2\}}$, and for $G$ it is $dA_{d-1}$ on $d\ge2$ and zero at degree one. Also, $m\ln(I/m)$ has nonnegative $\mathcal L$ by log-sum, since the sums of the mean child values of $m,I$ are $(n-1)m,(n-1)I$. Use the zero convention when $m=0$.

Consequently
$$
 V=H_+-P-Z/(2M)-D_0 J-\sum r_S G(d)-(1+\beta)m\ln(I/m)
$$
satisfies $\mathcal L V\le0$. At zero bits or a constant all terms vanish. On one bit a nonconstant sign has $I=1$, $r_1=\lambda_1=m$, so $H_+-P=(1+\beta)m\ln(1/m)-K m^2$ and $V\le0$. Thus $(n-1)V\le\sum_j\mathbb E_j V^{\rm child}$ proves $V\le0$ in all dimensions.

Take $\lambda=\mathbf1_E$. Then $P=K m$, $Z\le m$, $J\le m$, and
$$
 G(d)\le d[2\ln d+A_1+2/(\beta-1)] \quad(d\ge1)
$$
by $\sum_{k=2}^{d-1}1/k\le\ln d$ and $\sum_{k=2}^\infty k^{-2}\le1$. This proves (1) with
$$
       B_\beta=K+1/(2M)+D_0+A_1+2/(\beta-1).
$$
## 6. Integration and limitations

For $I>0$ use the probability law $\nu_S=d p_S/I$ on nonempty labels and put $Y_S=\ln(1/p_S)/d-2\ln d$. Taking $E=\{Y_S\ge x\}$ in (1) gives
$$
 \Pr_\nu(Y_S\ge x)\le
       \min\{1,\exp((B_\beta-x)/(1+\beta))\}.
$$
Integrate against $\theta e^{\theta x}$ on the whole real line. This proves (2) with
$$
 C_\theta=\frac{\exp(\theta B_\beta)}{1-(1+\beta)\theta},
     \qquad \text{for example }\ \beta=1/(2\theta)>1 .
$$
Constants have both sides of (2) zero. When $I=0$ no probability $\nu$ is needed.

A universal bound on $\mathbb E_\nu[\ln(1/p_S)/d]$ would control the nonempty contribution to entropy. The missing empty-label contribution is at most $1-p_\emptyset\le I$ in nats. It can also be removed entirely from a **universal** estimate by applying it to arbitrarily many independent copies and using entropy additivity. Equation (2) instead controls $\mathbb E_\nu e^{\theta Y_S}$. Its logarithmic correction is unbounded. The proof gives no universal FEI constant.
