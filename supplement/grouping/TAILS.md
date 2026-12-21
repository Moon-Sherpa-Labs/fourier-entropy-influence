# Which tails pass the single-moment condition?

Use [MOMENT](MOMENT.md) with $m=\mathbb E_+ D$, $L_K=\|D\|_{K,+}$ where the expectation and norm condition on a nonempty label.

## 1. A polynomial tail with order growing like the mean

For example, suppose fixed $A\ge1$ and $a>0$ satisfy
$$
        \Pr(D>A m y\mid D>0)\le y^{-2K}\qquad (y\ge1),
          \qquad K=\max(2,\lceil a m\rceil).
$$
The moment integral split at $Am$ gives $L_K^K\le(Am)^K(1+K\int_1^\infty y^{-K-1}\,dy)=2(Am)^K$. Thus (1) of MOMENT applies with $L_K/m\le\sqrt2 A$. No positive exponential moment at a fixed rate is needed. The illustrated tail assumption is sufficient. The moment itself need not obey this stronger tail.

## 2. Two actual signs with different tails

Let $b\ge2$ be an integer and use two disjoint nonempty parity blocks of sizes $b,b^2$, with characters $P,Q$. On a disjoint selector of $r$ bits put $J=1$ on one word and zero elsewhere, $\delta=2^{-r}$. Take $f=P(1-J)+QJ$. There is no interference between the blocks. The labels and masses are exactly

* the $P$ label alone with mass $(1-\delta)^2$,
* the $P$ label with each nonempty selector subset, mass $\delta^2$ each,
* the $Q$ label with each selector subset, mass $\delta^2$ each.

In particular $v=1$, $m=I=(1-\delta)b+\delta b^2+\delta r$ and
$$
 H=-2(1-\delta)^2\ln(1-\delta)
               +2r\ln2\,(2\delta-\delta^2)
     \le(2+4r\ln2)\delta .
$$
The two choices below both have $m/b\to1$ and $H/I\to0$. Both are balanced. For any $K\ge1$,
$$
    b^2\delta^{1/K}\le L_K\le
       \big[b^K+2\delta(b^2+r)^K\big]^{1/K}.                    \tag{1}
$$
**Long selector.** Take $r=\lceil4 b\log_2 b\rceil$. Then $L_b/b\to1$ by (1) and $b\ge m/2$ eventually. Yet for every fixed $\lambda>0$,
$$
         \frac{\ln\mathbb E e^{\lambda D}}{m}
                   \ge(\lambda b^2-r\ln2)/m\to\infty .
$$
Thus requiring $\ln\mathbb E e^{\lambda D}=O(m)$ at even one fixed positive $\lambda$ would exclude these examples.

**Short selector.** Take $r=\lceil\sqrt b\rceil$. Every fixed-order norm satisfies $L_h/m\to1$ by (1). For every fixed $a>0$, $L_K/m\ge(1-o(1))b$ uniformly for $K\ge a m$. Thus the proposed hypothesis in MOMENT fails badly even in the presence of all fixed-order bounds. The offending branch is removable by taking $P$ as the replacement, which has correlation $1-\delta$. The [rounding obstruction](ROUNDING.md) addresses a requirement that prevents such a replacement.

There is also a failure of a pointwise estimate obtained by simply damping supersets. For the $Q$ label $s$, if $0<z<1$,
$$
      R_z(s)=\sum_{t\supseteq s} p_t z^{|t\setminus s|}
               =\delta^2(1+z)^r,\qquad
      |\widehat f(s)|/R_z(s)=\left(\frac2{1+z}\right)^r.
$$
Take $b$ fixed, let $r\to\infty$. This ratio exceeds any fixed finite factor depending only on $z$ and $|s|$. At $z=1$ it equals one. Hence the usual derivative upper bound on an amplitude by $2^{|s|-1}$ times the inclusion mass cannot simply replace that mass by $R_z$. Averaging the logarithmic loss could still behave differently.

## 3. Why a real projection is insufficient

A normalized real function $g=(\sqrt{15}+\chi_{\{1\}})/4$ has squared coefficient $1/16$ at the occupied singleton. For $k=d=1$ in MOMENT (3) one would require $(1/16)^2\le(1/16)^3$, which fails. The real function is not a sign. Even starting with a sign, the degree-zero projection of $D_{\{1\}}\mathrm{Maj}_3$ is $1/2$, whereas the original one-bit derivative takes values in $\{0,1\}$. Spacing cannot simply be inherited by that projection.
