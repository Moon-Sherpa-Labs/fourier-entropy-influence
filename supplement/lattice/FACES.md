# The worst entropy ratio after requiring specified frequencies

This is a result on a conditional question for genuine Boolean signs. It does not exhibit unbounded unconditional Boolean ratios. All logs are natural. For $n$ fair data signs $x$ and $k\ge1$ independent fair controls $y$, let $F$ take values $\pm1$ and put
$$
      u(x)=\mathbb E_y F(y,x)\chi_{[k]}(y),\quad \mu=\mathbb E_x u^2.
$$
Require that **all** control frequencies appear in an ordinary Walsh sample of $F$. By Parseval its probability is $\mu$. For $\mu>0$ the conditional data law is $q_S=\widehat u(S)^2/\mu$. Put
$$
 w=\mathbb E_q |S|,\quad W=\mu w,\quad
 J=\sum_i\mathbb E|\partial_i u|,\quad
 R=\frac{H(q)}{w+k},\qquad R_n=\sup_{k\ge1,F:\mu>0} R .
$$
The quantity $w+k$ includes the known control frequencies in the full conditional mean degree. We prove
$$
            \boxed{ R_n=\ln n-2\ln\ln n+\ln(2\ln2)+o(1) . }        \tag{1}
$$
The lower example has $\mu\to1/2$, and the full ratio is at most $2+o(1)$ nats by §4. See also [the finite comparison](OPTIMUM.md) for a lower example using fewer controls and for the necessary degree scale at near equality. The earlier [wave construction](../variance/WAVES.md) has a different feature, with $\mu$ tending to one. The upper bound here has no assumption on $\mu$.

## 1. Two prices for a single derivative

Write $L=\ln n$ and $l=\ln2$. For $W>0$ define $X=W^{-1}\sum_{d>0}d\,\widehat u(S)^2\ln d$ with $d=|S|$. Then
$$
 \begin{aligned}
 H(q)&\le w[2X+2\ln(J/W)+16],\\
 H(q)&\le H_q(d)+w(1+L-X)\le 1+w(2+L-X),\\
 H(q)&\le w\ln(en/w).
 \end{aligned}                                                      \tag{2}
$$
For the first inequality, apply [RANGE §4](RANGE.md) to $u$ of height at most one. The edge entropy sum divided by $W$ is at most $2\ln(J/W)$ by Jensen with weights proportional to squared half-differences, since the weighted mean of $1/|\partial_i u|$ is $J/W$. To recover $\mu H(q)$ from $T_+(u)$ add
$\eta(\widehat u(\emptyset)^2)+\mu\ln\mu\le \mu-\widehat u(\emptyset)^2\le W$.
Indeed putting $p=\widehat u(\emptyset)^2$ yields $(\mu-p)\ln\mu+p\ln(\mu/p)$, with the zero convention. Now $1/2+8+4+5/e+1<16$.

For the second inequality use $\ln\binom nd\le d(1+L-\ln d)$ and compare the degree law to a geometric distribution on nonnegative integers of mean $w$. Its entropy is at most $1+\ln(1+w)\le 1+w$. For the last bound use subadditivity over data bits and concavity of binary entropy.

The half-difference of $u$ is an average of $2^k$ signed zero-one changes, so each nonzero magnitude is at least $2^{-k}$ and at most one. Also the mean absolute value is bounded by the mean absolute value before averaging. Consequently
$$
            1\le J/W\le\min(2^k,I_x(F)/W),                         \tag{3}
$$
where $I_x(F)$ counts just data flips. If $R\ge1$, then $kR\ge1$, so the second line of (2) gives $X\le 2+L-R$. Substituting in the first line gives
$$
  \boxed{\quad R\le \tfrac23[L+\ln(J/W)]+20/3,\qquad
        W/I_x(F)\le e^{10+L-3R/2} .\quad}                           \tag{4}
$$
The first bound is also true for $R<1$, and the second is then trivial. If $W=0$ the conditional entropy and ratio are zero. In particular a sequence with $R\ge L-2\ln L-O(1)$ requires
$$
        k\ge (L/2-3\ln L-O(1))/l,\qquad W/I_x(F)=O(L^3/\sqrt n).
                                                                    \tag{5}
$$
Since the event accounts for $W+k\mu$ units of full influence, (5) alone controls the data part. For such a sequence, $w\le e^{1+L-R}=O(L^2)$ by the last line of (2), and
$k/w\le (1+L-\ln w-R)/R$. Together with $k\gtrsim L$ these imply $w>1$ for large $n$, since the function $w\ln(en/w)$ is at most $1+L$ for $0<w\le1$. Hence $k/w=O(\ln L/L)$ and $(W+k\mu)/I(F)=O(L^3/\sqrt n)$. Near the conditional optimum, the contribution $\mu H(q)/I(F)$ to the original target tends to zero.

## 2. Upper bound in (1)

It suffices to treat sequences with $R\ge L-2\ln L-1$ for large $n$. The last bound of (2) implies
$$
   kR\le w[1+L-R-\ln w]\le \exp(L-R).
$$
The maximum over positive real $w$ is at $w=\exp(L-R)$. Thus $R\le L-\ln k-\ln R$. The lower estimate on $k$ in (5) gives $\ln k\ge\ln L-\ln(2l)+o(1)$ and $\ln R\ge\ln L+o(1)$. This yields the upper estimate including the additive constant.

## 3. An explicit near-extremal realization

For large $n$ take
$$
 k=\left\lceil\frac{L/2+3\ln L}{l}\right\rceil,\qquad
 d_0=L^2/(2l),\quad t=d_0/n,\quad \beta=\arcsin\sqrt t,
 \qquad b(x)=\cos\!\left(\pi/4+\beta\sum_{i=1}^n x_i\right).
$$
Expand $\exp(i\beta x_i)=\sqrt{1-t}+i x_i\sqrt t$. Every amplitude at degree $d$ has squared magnitude
$$
                \widehat b(S)^2=\tfrac12 t^d(1-t)^{n-d}
$$
because $\cos(\pi/4+\pi d/2)^2=1/2$. In particular $b$ has squared norm $1/2$ and $W(b)=d_0/2$.

Round $b$ to a nearest point of the grid $\{-1,-1+2^{1-k},\ldots,1\}$ by a common rule. Call the result $u$. Then
$$
 \|u-b\|_\infty\le 2^{-k}\le n^{-1/2}L^{-3},\qquad
 \mu=1/2+O(2^{-k}),\qquad
 |\sqrt{W(u)}-\sqrt{d_0/2}|\le\sqrt n\,2^{-k}.
$$
This proves $w=d_0+o(1)$.

The normalized squared spectrum $q$ has entropy at least $n h(t)-o(1)$. To verify that precision, write $Q_S=2\widehat b(S)^2$. With $\delta=n^{-1/8}$, the $Q$-probability of $|\widehat u-\widehat b|>\delta|\widehat b|$ is at most $2\cdot 4^{-k}/\delta^2$ by Parseval. The second moment of $\ln(1/Q_S)$ is $O(L^6)$ under $Q$, since it is affine in a binomial variable of mean $d_0=O(L^2)$ and slope $O(L)$. Thus deleting this event loses $o(1)$ of that expectation by Cauchy–Schwarz. Elsewhere $q_S/Q_S=1+O(\delta)$ uniformly. Multiplying out $q_S\ln(1/q_S)$ gives the stated lower bound, since $\delta n h(t)=o(1)$. This argument avoids a continuity estimate proportional to the full dimension.

Consequently
$$
  R\ge\frac{d_0[1+L-\ln d_0]+o(1)}{d_0+k+o(1)}
       =L-2\ln L+\ln(2l)+o(1),
$$
using $k/d_0=1/L+O(\ln L/L^2)$ and $d_0^2/n=o(1)$.

## 4. The full sign and normalization

Number the $2^k$ control words by their binary values and set
$$
              F(y,x)=\chi_{[k]}(y)
               (2\mathbf1_{\{y<2^{k-1}(1+u(x))\}}-1).
$$
The threshold is integral and lies between zero and $2^k$. The signed average is $u$ exactly. By nesting on every data edge $I_x(F)=J$. For $b$ each half-difference has magnitude
$\sin\beta\,|\sin(\pi/4+\beta\sum_{j\ne i}x_j)|$.
The mean square of the sine alone is $1/2$ by sign symmetry, so its mean absolute value lies in $[1/2,1]$. Rounding changes $J$ by at most $n2^{-k}$. Thus $J=\Theta(\sqrt n L)$, $W/I_x(F)=\Theta(L/\sqrt n)$, and $I(F)=J+O(k)$.

Every data section at fixed control word is a permutation-invariant sign. The [entropy comparison for the nested extension](../variance/FIBERS.md) in bits gives $H_{\rm bits}(F)\le\mathbb E_y H_{\rm bits}(F(y,\cdot))+3+5/\ln 2$. Applying the [restricted symmetric result](../radial/SYMMETRIC.md) gives $H(F)\le4l J+3l+5$ in nats. This last conclusion uses the earlier computer-assisted bound. Alternatively [the elementary walk bound](../radial/WALK.md) alone gives $H(F)\le2J+\ln(n+1)+3l+5$, by conditioning the Walsh sample of each section on its degree. In particular the stronger asymptotic upper ratio $2+o(1)$ in nats follows without any finite switch calculation.
