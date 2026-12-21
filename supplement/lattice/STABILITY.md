# Near equality in the unbounded integer problem

Use the notation of [EXTREMES](EXTREMES.md), including $L=\ln n$, the nonconstant mass $v$, and $k$ a nearest integer to the mean. Suppose along a sequence of integer tables that either $T/W$ or $T_+/W$ equals $L-\ln L+2+o(1)$. We obtain
$$
   v/W\sim 1/L,\qquad \ln W/L\to-1,\qquad
   d/L\to1\text{ in probability for both }
          p_S\mathbf1_{d>0}/v\text{ and } d p_S/W .                \tag{1}
$$
On the input side, under probability proportional to $(z-k)^2$,
$$
                        \ln((z-k)^2)/L\to1                         \tag{2}
$$
in probability. Thus large amplitudes on a rare set are necessary in this auxiliary problem. This does not localize the extremizers of Boolean FEI, whose objective is different.

## 1. Retaining the two optimization losses

For $0<\epsilon<1/8$ write $a_\epsilon,x_\epsilon$ for $a_0,x$ in EXTREMES §§2–4. If $0<\epsilon<\delta<1/8$ then $\Gamma_\delta\subseteq\Gamma_\epsilon$. On the complement of $\Gamma_\delta$ the entropy price per unit energy is at most $(1-\delta)L$. Thus, when using the bound on $\Gamma_\epsilon$ and its complement, we can subtract $(\delta-\epsilon)L(1-a_\delta)$ from the upper estimate in §4. Also keep the exact loss from optimizing $x_\epsilon$. With $b_\epsilon=1-5\epsilon$, $t=b_\epsilon L x_\epsilon/a_\epsilon$ this loss is $a_\epsilon(t-1-\ln t)$. All these quantities are well-defined eventually since $a_\epsilon\to1$ at fixed $\epsilon$. Hence
$$
 a_\epsilon(t-1-\ln t)
    +(\delta-\epsilon)L(1-a_\delta)
    +(1-a_\epsilon)(\epsilon L-\ln L)
       \le -a_\epsilon\ln b_\epsilon+o(1).
$$
All left terms are nonnegative eventually. At fixed $\delta$, take an upper limit and then send $\epsilon$ to zero to get $L(1-a_\delta)\to0$. This holds for every fixed $\delta$. It follows that $L(v/W-x_\epsilon)\to0$ for every fixed $\epsilon$ since nonempty mass outside the set is at most the energy there.

Now $t-1-\ln t$ diverges both at zero and at infinity and vanishes only at one. The displayed inequality first confines $Lv/W$ to a compact subinterval of $(0,\infty)$ using one fixed $\epsilon$. Every accumulation point $y$ satisfies $b_\epsilon y-1-\ln(b_\epsilon y)\le-\ln b_\epsilon$ for all such $\epsilon$. Send $\epsilon$ down to zero to get $y=1$.

The estimate $x_\epsilon[(1-4\epsilon)L-\ln W]\le2+o(1)$ now gives $\liminf\ln W/L\ge-1$ by the same limit order. On the other hand the counting estimate on all nonempty labels gives
$$
  L-\ln L+2+o(1)
    \le 1+L+\ln(v/W)-(v/W)\ln v+2v/W .
$$
This implies $\limsup\ln W/L\le-1$, proving the first two conclusions of (1).

## 2. Concentration in frequency and at the input

Let $Q$ be an independent subset with inclusion probability $m/n$ for $m=W/v\sim L$, and let $q$ normalize the nonempty masses. The entropy gap in counting equals
$$
 \mathrm{KL}(q\Vert Q)=n h(m/n)-H(q),\qquad
 H(q)=T_+/v+\ln v .
$$
For either hypothesis $T_+/W=L-\ln L+2+o(1)$, by the empty term bound from above and the proved upper bound on $T_+/W$. Since $n h(m/n)/m=1+L-\ln m+o(1)$ and $(\ln v)/m\to-1$, the gap is $o(m)$. As in [OPTIMUM §2](OPTIMUM.md), $d/m\to1$ in $L^1(q)$. The second law in (1) is the first reweighted by $d/m$, so the probability conclusion transfers.

Write $s=z-k$ and $u,h$ for the clipped and residual parts in EXTREMES §2 for fixed $\epsilon$. Since $\mathbb E s^2\le2v$ and $|\mathbb E s|\le\mathbb E s^2$ by integrality, $\mathbb E s^2\sim v$. Equations (5) and $W(u)=o(W)$ in EXTREMES give $\mathbb E h^2\ge(1-o(1))v$ as $x_\epsilon\sim1/L$. Since $h^2\le s^2\mathbf1_{\{|s|>M\}}$, the tilted probability of $|s|\le M$ goes to zero. Send $\epsilon$ down to zero to obtain the lower side of (2). Finally the two-point log-Sobolev bound gives
$$
 \frac{\mathbb E[s^2\ln(s^2)]}{L\mathbb E s^2}
    \le \frac{2W}{L\mathbb E s^2}+\frac{\ln\mathbb E s^2}{L}=1+o(1).
$$
Under the tilted law the logarithm is nonnegative by integrality. For any $\eta>0$ the negative part of $\ln(s^2)/L-1$ has expectation at most $\eta+o(1)$ by the lower side. Sending $\eta$ to zero and using the mean estimate proves even $L^1$ convergence in (2).
