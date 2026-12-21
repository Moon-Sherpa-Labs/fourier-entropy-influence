# Transferring the first Gaussian component on the original cube

Use nats and [the notation of DUAL](DUAL.md). For one Gaussian vector $G$ with independent standard entries let $F(x)=\operatorname{sgn}\langle G,v_x\rangle$. Denote $\alpha=2/\pi$, $L=\ln2$, $p_s=\|\widehat v_s\|^2$, $v_*=\sum_{s\ne0}p_s$, and
$$
 P_b(p)=\sum_{s\ne0}p_s(b+\ln(1/p_s)).
$$
Write $P_b(F)$ for this expression on the Boolean spectrum. The following estimate uses only this one projection. In particular the dimension of the Boolean sign being tested is $n$.
$$
 \boxed{\quad
      \mathbb E P_3(F)\ \ge\ \alpha P_{1+\ln(1/\alpha)}(p)
                            \ \ge\ \alpha[H(p)+v_*\ln(1/\alpha)] .
 \quad}                                                          \tag{1}
$$
Thus with $C_n$ the best Boolean entropy ratio through $n$,
$$
 A_n\le \frac{\pi}{2}\max_f\frac{P_3(f)}{I(f)}
                           \le \frac\pi2(C_n+3).
                                                                    \tag{2}
$$
Here the maximum omits constants. This gives a finite-dimension comparison with explicit loss, separate from the [asymptotic projection](../vector/ROUNDING.md). By [the stronger Boolean variance comparison](../variance/BONUS.md) the supremum of the middle ratio without $\pi/2$ over all dimensions is $C$. A uniform estimate independent of $C_n$ or $C$ would still be needed.

## 1. Scalar calculation

For a real variable $X$ with $|X|\le1$ and a standard real Gaussian $Z$ on the same probability space put $a=\mathbb E X^2$, $p=(\mathbb E XZ)^2$. No independence is assumed. We claim
$$
      \mathbb E X^2(3+\ln(1/X^2))\ge p(1+\ln(1/p)).               \tag{3}
$$
Use zero by continuity. Suppose $0<p\le a$. For $b=5/2$, $\theta=4/5$, the function
$$
        u\longmapsto\big(b+\theta^{-1}\ln(1/u)\big)^{-1}
$$
is increasing and concave on $0\le u\le1$, with value zero at zero. The second derivative has sign $2-\theta b-\ln(1/u)\le0$. Jensen with density $Z^2$ gives
$$
 \mathbb E\frac{Z^2}{b+\ln(1/X^2)}
   \le\frac{1}{b+\theta^{-1}\ln(1/\mathbb E[Z^2 |X|^{2\theta}])}
   \le\frac{1}{b+\ln(1/a)-\frac14\ln945}.
$$
Indeed the expectation inside the log is at most one, and Hölder also bounds it by $a^\theta(\mathbb E Z^{10})^{1/5}$, where $945=9\cdot7\cdot5\cdot3\cdot1$ by integration by parts. The final denominator is strictly positive even for $a=1$. The case of zero inner expectation forces $p=0$.

Cauchy–Schwarz applied to $X\sqrt{b+\ln(1/X^2)}$ and $Z/\sqrt{b+\ln(1/X^2)}$ bounds the left side of (3) below by
$$
                    p[b+\ln(1/a)-\tfrac14\ln945]+a/2.
$$
With $r=a/p\ge1$, the minimum of $r/2-\ln r$ is $1-\ln2$. The spare constant after subtracting the right side of (3), divided by $p$, is at least $5/2-\ln2-\frac14\ln945>0$. For example $945\cdot16< (8/3)^{10}<e^{10}$. This proves (3). If $p=0$ it is immediate.

## 2. Walsh comparison

Apply (3) to $X=\widehat F(s)$ at any nonempty label with $\widehat v_s\ne0$, and take $Z=\langle G,\widehat v_s/\|\widehat v_s\|\rangle$. The expectation of $G\operatorname{sgn}\langle G,v_x\rangle$ is $\sqrt{2/\pi}\,v_x$, by decomposing along $v_x$ and integrating a single standard normal. Thus $(\mathbb E XZ)^2=\alpha p_s$. Sum (3) over the nonempty labels. This proves the first inequality in (1), including any zero vector coefficients by nonnegativity. The second uses $\eta(1-v_*)\le v_*$.

On every edge the probability that $F$ changes equals the angle divided by $\pi$, by rotational invariance, including both endpoints of the angle range. Thus $\mathbb E I(F)=J(v)\le V(v)$ by the chord inequality. The exact comparison even uses $J$ for the cost in (2). For a sign $P_3(F)\le H(F)+3I(F)$ since nonempty mass is at most influence. On constants every expression vanishes. This proves (2).

The scalar estimate retains the correlation with a linear function of the Gaussian, including the cancellations in the Walsh coefficient before squaring. The concavity of Shannon entropy by itself bounds the mean entropy of rounded signs from above and would give the wrong direction for (1).
