# Quantitative entropy transfer for Gaussian projection

**Post-review proof.** This uses the fourth moment from [the projection note](ROUNDING.md). The estimate below was derived after the drafts were frozen. Write $L_v=\sum_l c_l H(q_l)$ and $N=mn$. For positive $m,n$,
$$
 m L_v-66\sqrt N\ \le\ \mathbb E_G H(f_G)\ \le\ m L_v+H(c).
 \tag{1}
$$
Here $H(c)$ is an absolute finite constant. Thus for $J>0$ some nonconstant sign on $mn$ bits has ratio at least $L_v/J-\epsilon$ whenever
$$
 m\ \ge\ \frac{66^2 n}{\epsilon^2 J^2}.
$$
For a fixed field this is an explicit copy bound. It deteriorates for large dimension and small cost. It has no bearing by itself on finiteness of the optimum.

## A bound on the information lost by averaging

Let $p_T=a_T^2$, $r_T=\mathbb E p_T=\sum_l c_l q_l^{\otimes m}(T)$ as in the projection note. Work only on $r_T>0$, because $r_T=0$ forces $p_T=0$ almost surely. Then
$$
 H(r)-\mathbb E H(p)
 =\mathbb E\sum_T p_T\log_2(p_T/r_T)
 \le\int_0^\infty \mathbb E\sum_T p_T\,\mathbf1_{\{p_T>2^t r_T\}}\,dt .
$$
At $p_T=0$ the contribution is zero. The integral takes only the positive part of the logarithm. For $t>N$, since $p_T\le1$, the integrand is at most $\sum_{r_T<2^{-t}}r_T\le2^{N-t}$.

For $0<t\le N$ and a nonnegative integer $L$ use $B_T=\sum_{1\le l\le L} b_{T,l}$ from §4 of the projection note. By orthogonality and the sign correlation formula,
$$
 \mathbb E\sum_T(a_T-B_T)^2=\delta_L:=\sum_{l>L}c_l.
$$
The triangle inequality in $L^4$, the fixed-degree fourth moment, and Cauchy-Schwarz give
$$
 \|B_T\|_4
 \le\sum_{l=1}^L3^{l/2}\sqrt{c_l q_l^{\otimes m}(T)}
 \le\left(\sum_{l=1}^L3^l\right)^{1/2}\sqrt{r_T}.
$$
For each $T$ the event in the integral has probability at most $2^{-t}$ by Markov. Apply Cauchy-Schwarz on that event and sum over $T$. Using $a_T^2\le 2(a_T-B_T)^2+2 B_T^2$ shows that the integrand is at most
$$
 2\delta_L+ 3^{L+1}2^{-t/2}.
$$
This works also for the empty sum $L=0$. The event is allowed to depend on the whole Gaussian draw.

For completeness, $\binom{2j}j/4^j\le 1/\sqrt{j+1}$ follows by induction using $(2j+1)/(2j+2)\le\sqrt{(j+1)/(j+2)}$. Thus $c_{2j+1}\le(2/\pi)(j+1)^{-3/2}$. The integral test starting at $j_0=\lfloor(L+1)/2\rfloor$ yields $\delta_L\le (6/\pi)/\sqrt{j_0+1}\le 4/\sqrt{L+1}$. This also gives $H(c)<\infty$, since $-s\log_2 s$ is increasing for sufficiently small $s$ and $\sum_{j\ge1} j^{-3/2}\log(j+1)$ converges.

Set $L=\lfloor t/8\rfloor$. The preceding integrand bound is at most $8\sqrt{8/t}+3\cdot2^{-t/4}$. Integrate this from 0 to $N$ and the bound $2^{N-t}$ from $N$ to infinity. The total is at most
$$
 16\sqrt{8N}+13/\ln2\ \le\ 66\sqrt N .
$$
The mixture formula gives $mL_v\le H(r)\le mL_v+H(c)$ by first sampling the common power and then the tuple. Concavity gives $\mathbb E H(p)\le H(r)$. This proves (1). Since $\mathbb E I(f_G)=mJ>0$, the ratio of means is an influence-weighted average over nonconstant signs, which proves the existence statement even at equality. In dimension zero or for constant fields all influence and entropy terms vanish and no ratio is asserted.

## Two invalid shortcuts

For one block on one bit with field values at angle $\theta\in(0,\pi)$, the rounded sign is always constant or a signed character. Its entropy is always zero while $H(r)=h_2(\theta/\pi)$. At a right angle the gap is one bit. Also $a_{\{1\}}^2$ is a Bernoulli variable of mean $\theta/\pi$. Consequently the full coefficient has fourth-to-squared-second moment ratio $\pi/\theta$, unbounded as $\theta\downarrow0$. Applying a uniform fourth moment directly to the entire sign would be false. Only finitely many Hermite degrees are used in the tail estimate.
