# How much does the detection time depend on the added noise?

Use the per-coordinate costs of [PRICES](PRICES.md), naturally coupled to the time process in [STOPPING](../channels/STOPPING.md). Under the marked law, $(S=s,i=j)$ has probability $\mathbf1_{j\in s}p_s/I$ for $I>0$. Conditional on that pair, each site outside $s$ is removed after an independent exponential time of rate one. Write $\tau$ for the first time that the posterior $\pi_i$ under the **original** prior reaches at least $1/2$. All expectations with a mark use this law.

**Claim.** For every finite law,
$$
       \mathbb E_{\rm mark}|\tau-d_i(S)|\ \le\ 2+3\ln2.           \tag{1}
$$
This is an average over true labels, occupied sites and removal times. In particular two runs of the noise with the same true marked pair have mean absolute time difference at most $4+6\ln2$. No bounded time or monotone crossing property for individual labels is assumed.

## 1. An integrated conditional variance estimate

At time $t>0$, let $C_{ij}=\operatorname{Cov}(\mathbf1_{i\in S},\mathbf1_{j\in S}\mid Y)$ under the original law. Write $B(t)=\sum_i\mathbb E\pi_i(1-\pi_i)$ under that law. Then
$$
 -B'(t)=\sum_{i,j}\mathbb E\frac{C_{ij}^2}{1-\pi_j},
 \qquad
 \sum_i\mathbb E\operatorname{Var}(\pi_i\mid S)
                           \le (1-e^{-t})(-B'(t)).               \tag{2}
$$
A quotient at zero absence probability is set to zero. For the first identity, $B=I-\sum_i\mathbb E\pi_i^2$ and the posteriors are martingales in the observed removal history by sufficiency of the current set. When a still-present $j$ is removed, the conditional mean at $i$ changes by $-C_{ij}/(1-\pi_j)$ by conditioning on absence. The conditional removal rate of that $j$ is $1-\pi_j$. An already removed site has $C_{ij}=0$. The derivative of $\mathbb E\pi_i^2$ is the rate of the expected squared increment, since the cross term has mean zero. On the event of no removal the mean changes by $O(dt)$ over a time step $dt$ due to the smooth posterior tilt, contributing $O(dt^2)$ to the second moment of the increment. Two or more removals have probability $O(dt^2)$ as well. This argument is at fixed positive time on a finite output space.

For the second inequality, condition on a true label $s$. The remaining noise bits are independent Bernoulli of parameter $q=e^{-t}$ on $s^c$. Apply the product variance bound by the sum of single-site conditional variances, which follows from the martingale differences for successive reveals and conditional Jensen. At $j\notin s$ the summand is $q(1-q)$ times the squared change on toggling the extra site, averaged over the other bits. This toggle from present to absent is precisely the change used in the first identity, evaluated at the output containing $j$. Average first with $j$ present in the output, absorbing the factor $q$, then over all true labels omitting $j$, yielding the conditional factor $1-\pi_j$. This proves (2).

Consequently
$$
 \int_0^\infty\mathbb E_{\rm mark}|\pi_i(t)-r_i(S,t)|\,dt\le2.   \tag{3}
$$
To check it, for a $[0,1]$ variable $X$ of mean $r$, convexity of $|X-r|$ gives $\mathbb E|X-r|\le2r(1-r)$. Here condition on $(s,i)$ and use
$$
 r_i(1-r_i)=\mathbb E[\pi_i(1-\pi_i)\mid S=s]
                       +\operatorname{Var}(\pi_i\mid S=s).
$$
After weighting by the marked law, the first term averages to $I^{-1}\sum_i\mathbb E \pi_i^2(1-\pi_i)$, exactly the diagonal terms in $-B'/I$. For the second term keep the indicator $i\in s$ in the proof of (2). Noise can be toggled only at $j\notin s$, so **every diagonal term is absent**. Drop the membership indicator only on the remaining pairs. This bounds the second average by the off-diagonal terms of $-B'/I$. Integrate from zero by continuity, using $B(0)\le I$ and $B\ge0$.

## 2. Relating the crossing to posterior absence

Under the mark write $L_t=(1-\pi_i)/\pi_i$, finite. The likelihood argument of [STOPPING §1](../channels/STOPPING.md) shows that $e^t L_t$ is a nonnegative supermartingale in the observed history with the marked index known, and permits starting this comparison at $\tau$. Thus for $s\ge0$,
$$
 \mathbb E_{\rm mark}(1-\pi_i(\tau+s))
           \le \frac{e^{-s}}{1+e^{-s}}
$$
by $L_\tau\le1$ and Jensen for $x/(1+x)$. Its integral is at most $\ln2$.

Before crossing, at each $t<\tau$ the conditional remaining time is stochastically bounded above by $\ln L_t+E$ where $E$ is a fresh mean-one exponential, by Markov's inequality applied to $L_{t+s}$ as in STOPPING. Therefore
$$
 \mathbb E_{\rm mark}\left[\frac{1}{1+e^{\tau-t}}\ \middle|\ \mathcal F_t\right]
     \ge\int_0^1 \frac{z}{z+L_t}\,dz\ge \frac{1}{2(1+L_t)}
       =\pi_i(t)/2 .
$$
This gives $2\ln2$ for the mean integral of $\pi_i$ before crossing. Combine this with the after-crossing estimate. The expected integral of $|\mathbf1_{t<\tau}-(1-\pi_i(t))|$ is at most $3\ln2$. Now apply (3) and integrate $\mathbf1_{t<\tau}$ and $1-r_i(S,t)$ to get (1).

This additional uniform control concerns noise around a deterministic cost. The mean cost itself can be arbitrarily large on general laws. For instance for a single Bernoulli bit of parameter $u>0$ with a mark at that bit, $d_i=\ln(1/u)$ by direct integration and $\tau=[\ln((1-u)/u)]_+$ for $u<1$, with $\tau=0$ for $u=1$. A uniform bound on the mean cost for sign spectra is precisely the missing estimate in [PRICES](PRICES.md).

## 3. An error bound over the whole time axis

Retain the conditional entropy in [OBSERVE §1](OBSERVE.md) before Jensen across occurrences. Given $S'=s$, at $i\in s$ the probability of membership in $S$ is $r_i(s,t)$ by exchangeability and conditional independence. Therefore
$$
 0\le F_t-W(t)\le I\mathbb E_{\rm mark} h(r_i(S,t))
        \le 2\ln2\sqrt{I(-B'(t))},\qquad
 \int_0^\infty (F_t-W(t))^2\,dt\le 4(\ln2)^2 I^2.              \tag{4}
$$
Use $\mathbb E_{\rm mark} r_i(1-r_i)\le -B'/I$ proved in §1. For the scalar bound $h(x)\le2\ln2\sqrt{x(1-x)}$, set $y=|2x-1|$ and compare $\ln2-h((1+y)/2)$ to $(\ln2)(1-\sqrt{1-y^2})$. Their difference vanishes at both endpoints. Its derivative has the sign of $z/\sinh z-\ln2$ for $y=\tanh z$, $z>0$. This decreases through zero exactly once by the positive power series for $\sinh z/z$. This proves the inequality, and Jensen gives (4).

For any measurable set $J$ of times of finite length, the integrated error is at most $2(\ln2) I\sqrt{|J|}$ by Cauchy–Schwarz. On $[T,\infty)$, $T>0$, its integral against $dt/t$ is at most $2(\ln2)I/\sqrt T$. These controls follow for each fixed law with constants independent of it. They do not allow the supremum over laws to be moved inside the integral.
