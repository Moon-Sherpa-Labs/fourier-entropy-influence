# A fixed-order comparison and stability of near-maximal faces

Use $n\ge1$, $k\ge1$ and the all-controls event of [FACES](FACES.md), with data law $q$, conditional mean data degree $w$, and $R=H(q)/(w+k)$ in nats. Write $R_{n,k}$ for the largest such ratio with $n,k$ both fixed. Let $r>0$ solve
$$
                  kr=n\ln(1+e^{-r}),\qquad
            t=1/(1+e^r),\qquad d_*=nt .
$$
Existence and uniqueness follow since the left side increases from zero to infinity and the right side decreases from $n\ln2$ to zero. For $Q$ the independent $t$-subset law,
$$
  \boxed{\ (w+k)(r-R)=\mathrm{KL}(q\Vert Q).\ }                    \tag{1}
$$
Indeed $\ln(1/Q_S)=kr+r|S|$. Thus the best possible value over *all* probability laws is exactly $r$, attained only at $Q$. On the actual Boolean grid we obtain
$$
       0\le r-R_{n,k}
          \le \frac{8\cdot4^{-k}[2+n\ln(1/t)]}{k+(\sqrt{d_*/2}
                                         -\sqrt n\,2^{-k})_+^2}.  \tag{2}
$$
This is an upper estimate on the rounding loss. It need not be accurate for small $k$.

## 1. Proof of the finite comparison

Take the cosine in FACES §3 with $\beta=\arcsin\sqrt t$, round it to the same grid, and use the nested Boolean extension. The unrounded table $b$ has squared norm $1/2$, energy $d_*/2$ and squared spectrum $Q/2$. For $u$ after rounding, $\|u-b\|_2\le2^{-k}$, so $\|u\|_2>0$. Its energy is at least $(\sqrt{d_*/2}-\sqrt n\,2^{-k})_+^2$ by the triangle inequality for the energy seminorm. Since $\|u\|_2\le1$, this also lower bounds $w$.

By the triangle inequality, normalization of $u,b$ to unit length gives distance at most $2\|u-b\|_2/\|b\|_2$. Taking a Walsh transform and then absolute values cannot increase it. Hence
$\sum(\sqrt{q_S}-\sqrt{Q_S})^2\le8\cdot4^{-k}$.
For any $a\ge0$,
$$
   a^2\ln a^2-a^2+1\le(2+\ln_+ a^2)(a-1)^2 .
$$
The value and slope vanish at one. The second derivative is $4+2\ln a^2$ on $a>0$, and continuity settles zero. Use $a=\sqrt{q_S/Q_S}$, so $\ln_+a^2\le n\ln(1/t)$ because $0<t<1/2$. Multiply by $Q_S$ and sum, then use (1) to prove (2).

## 2. Regimes and near equality

Along any sequence with $n4^{-k}=o(k)$ the right side in (2) is $o(1)$. Indeed $\ln(1/t)\le r+\ln2$ and
$$
                 d_*\le kr\le 2d_*
$$
by $t\le-\ln(1-t)\le2t$. If $r\ge1$, then $d_*\ge k/2$ and the positive square in the denominator is at least $d_*/8$ eventually. Otherwise the denominator $k$ suffices.

In particular let $L=\ln n$ and $l=\ln2$. If $k/L\to b\in(0,\infty)$ and $n4^{-k}=o(k)$, then
$$
               R_{n,k}=L-2\ln L-\ln b+o(1).                       \tag{3}
$$
For the upper bound by $r$ the assumption on $4^{-k}$ is unnecessary. Indeed $n/k\to\infty$ forces $r\to\infty$, whence $r+\ln r=L-\ln k+o(1)$ by its defining equation. First $r/L\to1$, then (3) follows. For a lower example at the optimum over $k$ it already suffices to use $k=\lceil L/(2l)\rceil$ instead of the extra precision in FACES. This gives another proof of the asymptotic lower bound there.

If any Boolean sequence attains
$R=L-2\ln L+\ln(2l)+o(1)$, then
$$
 k\sim L/(2l),\quad w\sim L^2/(2l),\qquad
         \mathrm{KL}(q\Vert Q)=o(w).
$$
Indeed the lower bound on $k$ from FACES and $kR\le e^{L-R}$ give the first equivalence. Thus $r-R=o(1)$ by the estimate on $r$, and $d_*\sim kr\sim L^2/(2l)$. With $u=w/d_*$, subadditivity on the data bits gives
$$
   \mathrm{KL}(q\Vert Q)\ge
       w\ln(w/d_*)+(n-w)\ln\frac{n-w}{n-d_*}
       \ge d_*(u\ln u-u+1),
$$
using $x\ln(x/y)\ge x-y$ with the continuous zero convention. By (1) the right side divided by $w+k$ tends to zero. Since $k/d_*\to0$ and $u\ln u-u+1$ vanishes only at one and grows faster than linearly at infinity, $u\to1$.

Finally $|S|/d_*\to1$ in $q$-probability and in $L^1(q)$. Under $Q$, either fixed relative deviation has probability at most $2\exp(-c d_*)$ for some $c>0$, using $\mathbb E_Q e^{s|S|}\le\exp(d_*(e^s-1))$ at a suitable small fixed positive or negative $s$. Relative entropy on the binary deviation event is at least its $q$-probability times $\ln(1/Q(\text{event}))$ minus $\ln2$, so the $q$-probability tends to zero. The means tend to one, giving $L^1$ convergence by writing $|x-1|=x+1-2\min(x,1)$. These conclusions do not require total variation convergence of the full law $q$ to $Q$.
