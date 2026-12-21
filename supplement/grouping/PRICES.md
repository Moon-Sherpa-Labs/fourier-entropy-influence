# One deterministic cost per occupied coordinate, valid at every cutoff

Let $p$ be any law of a subset of a finite ground set. All logs are natural. Use $I,H,F_t$ as in [SUBSETS](SUBSETS.md). For every positive-probability $s$ and $i\in s$ we construct a single nonnegative real number $d_i(s)$. It depends on the true label and the entire law, independent of the cutoff. Write $D_s=\sum_{i\in s}d_i(s)$. The conclusions are
$$
\begin{aligned}
 &\sum_{s\supseteq A}p_s\exp\Big(\sum_{i\in A}d_i(s)\Big)\le1
                    &&(A\subseteq[n]),                           \tag{1}\\
 &R_s=-\ln p_s-D_s\ge0,\qquad  \sum_s p_s R_s\le I,              \tag{2}\\
 &0\le F_a-\mathbb E\sum_{i\in S}\min(a,d_i(S))
                         \le I\ln(1+e) &&(a\ge0).                \tag{3}
\end{aligned}
$$
In particular the error in (2) is a bound on the mean of a nonnegative discrepancy. Its pointwise size has no such guarantee. For a rare Bernoulli bit the empty label has zero assigned cost and positive surprise. All sums ignore zero-probability labels. For the zero-dimensional ground set and for $I=0$ the array is empty and the claims are immediate.

## 1. What a valid array means

For any proposed nonnegative array, (1) is equivalent to
$$
           \mathsf I(S;A)\ge \mathbb E\sum_{i\in A}d_i(S)         \tag{4}
$$
for **every randomized report** $A\subseteq S$. For sufficiency condition on each possible report $b$ and bound the divergence of its posterior from $p$ below by the posterior mean of $\sum_{i\in b}d_i(s)$, using (1) and nonnegativity of divergence from the normalized tilted law on supersets. For necessity fix a nonempty $b$ with positive inclusion probability. Any law $\nu$ supported on its positive-probability supersets can be the posterior for a report $b$ of probability $\epsilon$ by assigning conditional probability $\epsilon\nu_s/p_s$ and otherwise reporting the empty set. For small $\epsilon$ this is valid. The empty-report posterior has divergence $O(\epsilon^2)$ from $p$ on its finite support, by Taylor expansion. Divide (4) by $\epsilon$ and take the limit. Choosing $\nu$ proportional to $p_s\exp(\sum_{i\in b}d_i(s))$ on supersets proves (1). The empty constraint is automatic. In particular, one term of (1) at $A=s$ already gives $R_s\ge0$.

One example of a valid array consists of the sequential prices in [SUBSETS §3](SUBSETS.md) in any one deterministic order. They achieve (2) by the entropy chain rule, but can violate (3) by an unbounded multiple of $I$ for the repeated-bit law there. The construction below avoids that dependence charge simultaneously for all prices.

## 2. Assigning the costs

Use the [noisy observation](OBSERVE.md), now at every time. Set
$$
 r_i(s,t)=\mathbb E[\pi_i(t)\mid S=s],\qquad
 d_i(s)=\int_0^\infty (1-r_i(s,t))\,dt \quad(i\in s).
$$
In this formula $\pi_i$ always uses the original prior. Let $Q_t$ be the output law given the empty input, $K_{s,t}$ that given $S=s$, and $P_t=\sum_s p_s K_{s,t}$. On positive output support write
$$
 Z_t(y)=P_t(y)/Q_t(y)=\sum_{b\subseteq y}p_b e^{t|b|}.
$$
For $t>0$ the derivative of $L_s(t)=D(K_{s,t}\Vert P_t)=t|s|-\mathbb E_{K_{s,t}}\ln Z_t(Y)$ is
$$
 L_s'(t)= \sum_{i\in s}(1-r_i(s,t))+
 \sum_{j\notin s}\mathbb E_{K_{s,t}}
      \mathbf1_{j\in Y}\big[-\pi_j-\ln(1-\pi_j)\big].            \tag{5}
$$
Indeed at fixed $y$ the derivative of $\ln Z_t$ is $\sum_i\pi_i$. Under $K_{s,t}$ each remaining extra site is removed at rate one, and the change in $\ln Z_t$ on its removal is $\ln(1-\pi_j)$. This is finite since the true label omits that site. Both terms of (5) are nonnegative. The endpoints of $L_s$ are zero and $-\ln p_s$ by the finite channel law. Indeed the likelihood ratio $K_{s,t}/P_t$ is bounded by $1/p_s$, the contribution from $y=s$ tends to $-\ln p_s$, and the other summands vanish by continuity of $z\ln z$ on $[0,1/p_s]$ after weighting by $P_t$. Thus the costs are finite and $R_s$ is the integral of the second term.

For **any** prior $\nu$ on supersets of $b$ supported by $p$, apply the same calculation to $D(K_{\nu,t}\Vert P_t)$. On a given output let $\alpha_i$ be the absence probability with prior $\nu$ and $\beta_i=1-\pi_i$ that with prior $p$. Differentiating the two log densities and using the removal rates $\alpha_i$ under the mixture gives the derivative
$$
     \sum_i \mathbb E_{K_{\nu,t}}
        \big[\alpha_i\ln(\alpha_i/\beta_i)-\alpha_i+\beta_i\big].
$$
For $\alpha_i=0$ use the value $\beta_i$, and $\beta_i=0$ forces $\alpha_i=0$. For $i\notin Y$ the summand vanishes. Each term is nonnegative, and those in $b$ have $\alpha_i=0$. Integrate to get $D(\nu\Vert p)\ge\sum_s\nu_s\sum_{i\in b}d_i(s)$, since the output divergence starts at zero and is bounded by the prior divergence by data processing. Tilting as in §1 proves (1).

## 3. Uniform error

Let $V(t)=W'(t)=\sum_i\mathbb E\eta(1-\pi_i)$ with $\eta(x)=-x\ln x$ as in [the observation identity](../channels/NOISE.md). Averaging (5) gives the first term $B(t)$ from OBSERVE and the second $V(t)-B(t)\ge0$. In fact
$$
                    0\le V(t)-B(t)\le -V'(t) \quad(t>0).        \tag{6}
$$
To see this vary the time at one site $i$ only. The other terms in $V$ can only decrease with this time, by conditional Jensen since the earlier output can be simulated from the later one. Given all the other outputs, put $u=\Pr(i\in S\mid Y_{-i})$ and $z=e^{-t}(1-u)$. The contribution at this site is $z\ln(1+u/z)$, with value zero at $u=1$. Its negative own derivative is exactly this contribution minus $zu/(u+z)$, the latter being the conditional contribution to $B$. Sum the derivatives. At positive finite times the output supports are fixed. At zero use continuity. Integration gives
$$
     0\le W(a)-\int_0^a B(t)\,dt\le V(0)-V(a)\le I-B(a).          \tag{7}
$$
This proves (2) on taking the limit. It also proves an upper bound on the error for any partial integral.

For (3), (4) plus the terms for omissions proves the lower inequality. By definition $\int_0^a B(t)\,dt\le\mathbb E\sum_{i\in S}\min(a,d_i(S))$ using $0\le1-r_i\le1$. Combine (7) and OBSERVE (1) at equal times. The upper error is at most $I(1-\delta+h(\delta))\le I\ln(1+e)$ with $\delta=B(a)/I$. This works without any regularity of the law or bound on the number of sites.

## 4. Consequences and outstanding estimate

For example, if $A$ is optimal at price $a$, (3) and (4) give
$$
  \mathbb E\left[\sum_{i\in A}(d_i(S)-a)_+
              +\sum_{i\in S\setminus A}(a-d_i(S))_+\right]
                                    \le I\ln(1+e).
$$
This estimates errors charged by their distance from the threshold. It does not assert that the deterministic threshold is itself an optimal report.

Let $C=\sup H/I$ over nonconstant sign spectra. Set $P_*=\sup \mathbb E D_S/I$ over the same signs and all nonnegative arrays satisfying (1). Then
$$
                           P_*\le C\le P_*+1.
$$
Indeed the first comparison is valid for every such array, and the second uses the construction. One may use this one array per sign for the second inequality, or any sequential order. The advantage of the construction is (3). **No uniform bound on $P_*$ has been proved.**
