# A first detection time for the Fourier label

**Theorem.** Let $S$ be a random subset of a finite set, $p_s=\Pr(S=s)$, $I=\mathbb E|S|>0$. Use the noisy set process of [NOISE](NOISE.md). Choose a marked pair with
$$
                  \Pr(S=s,i=j)=\mathbf1_{j\in s}\,p_s/I .
$$
Thus choose $i$ with probability $\mu_i/I$, $\mu_i=\Pr(i\in S)$ under the original law, then sample a set from the original law conditioned to contain $i$. The observer always uses the **original** law and sees the shrinking set. The marked coordinate is never removed in this experiment. Define $\tau$ as the first time that its posterior inclusion probability reaches at least $1/2$, including time zero. Then, in nats,
$$
          \boxed{\quad \mathbb E\tau-\ln2\ \le\ H(S)/I\
                       \le\mathbb E\tau+2\ln2 .\quad}               \tag{1}
$$
There is no monotone-posterior assumption. The [four-bit example](EXAMPLES.md) has two more threshold passages after the first. The proof controls the uncertainty after that crossing. For the squared spectrum of any Boolean sign, bounding this mean time by a single finite constant would give FEI, and conversely. This equivalence by itself gives no such bound.

## 1. Likelihoods under a mark

With $i$ fixed and $\mu_i>0$ write
$$
 A_t=\sum_{T\subseteq Y(t)\setminus\{i\}}p_T e^{t|T|},
 \qquad B_t=\sum_{T\subseteq Y(t)\setminus\{i\}}p_{T+i} e^{t|T|},
 \qquad L_t=e^{-t}A_t/B_t .
$$
Under the mark $B_t>0$ and $L_t$ is the posterior odds of absence against presence. Coordinate $i$ stays in $Y$, so the posterior inclusion probability is $1/(1+L_t)$. At zero $L_0=(1-\mu_i)/\mu_i$. Put
$$
          J(x)=x\ln(1+1/x),\quad J(0)=0 .
$$
It is increasing, concave and bounded by one, for instance from the representation $J(x)=\int_0^1 x/(x+z)\,dz$. From (1) of NOISE,
$$
                     V(t)/I=\mathbb E_{\rm mark} J(L_t).           \tag{2}
$$
Indeed $\eta(1-\pi_i)=\pi_i J((1-\pi_i)/\pi_i)$ for a positive posterior, with zero contribution at zero. Weighting by $\pi_i$ and averaging gives precisely the paired law.

With the observation history denoted by $\mathcal F_t$ and $i$ fixed, for $s\ge0$
$$
               \mathbb E_{\rm mark}(L_{t+s}\mid\mathcal F_t)
                                      \le e^{-s}L_t .              \tag{3}
$$
To see this, $A_t/B_t$ is the likelihood ratio on the other observed sites, including their past, for the finite measures of masses $1-\mu_i$ and $\mu_i$ corresponding to absence and presence. Under the second measure, condition on a current history. In summing the ratios for the continuations, one counts at most the total mass of the first measure extending the history. Continuations impossible under presence can lose mass. This proves (3) with the separate factor $e^{-s}$ from observing $i$ itself still present. Equivalently this follows by summing over the finite possible sets at the two times using sufficiency of the current set.

For $\lambda>0$ put $\tau_\lambda=\inf\{t\ge0:L_t\le\lambda\}$. All paths are right continuous and analytic between finitely many jumps. Ratios are bounded on every compact time interval by the reciprocal of the smallest positive $p_s$ times a finite exponential. On every interval the crossing equation is polynomial in $e^t$ after clearing the denominator. Thus one may detect the first crossing from the observed past, with $L_{\tau_\lambda}\le\lambda$ if finite. From (3), for $t<\tau_\lambda$,
$$
    \Pr(\tau_\lambda>t+s\mid\mathcal F_t)
                               \le\min(1,e^{-s}L_t/\lambda).       \tag{4}
$$
In particular the time has finite mean by taking $t=0$ if the starting threshold is not met. Inequality (3) also holds starting at $\tau_\lambda$. For bounded times round the stopping time upward to a mesh, apply (3) on each mesh event, and pass by right continuity and boundedness on compacts. One can first restrict to $\{\tau_\lambda\le M\}$ and then let $M$ grow by monotone convergence. This suffices also with zero likelihood on the absence side.

## 2. Both errors, for any positive odds cutoff

Before the first crossing, (4) says that conditionally the remaining time is stochastically bounded above by
$\ln(L_t/\lambda)+E$ with $E$ a fresh mean-one exponential. Applying the decreasing function $s\mapsto1/(1+\lambda e^s)$ gives
$$
 \mathbb E\left[\frac{1}{1+\lambda e^{\tau_\lambda-t}}\ \middle|\ \mathcal F_t\right]
      \ge\int_0^1\frac{z}{z+L_t}\,dz=1-J(L_t)
                           \qquad(t<\tau_\lambda).
$$
Here $e^{-E}$ is uniform on $(0,1)$. Integrate and use the nonnegative integrands to interchange integration and expectation. Thus
$$
     \mathbb E\int_0^{\tau_\lambda}(1-J(L_t))\,dt
                   \le\int_0^\infty\frac{ds}{1+\lambda e^s}
                   =\ln(1+1/\lambda).                             \tag{5}
$$
After the stopping time, (3) and Jensen give $\mathbb E J(L_{\tau_\lambda+s})\le J(\lambda e^{-s})$. Hence
$$
       \mathbb E\int_{\tau_\lambda}^\infty J(L_t)\,dt
               \le\int_0^\lambda\ln(1+1/x)\,dx
               =(1+\lambda)\ln(1+\lambda)-\lambda\ln\lambda .      \tag{6}
$$
Subtract (5) and add (6) to the expected time in the area identity (2), using zero as the other bound for each error. This proves (1) at $\lambda=1$ and also gives the bounds at every $\lambda$. For example at $\lambda=1/2$ the two-sided error is at most $\ln3$. A fair single occupied-or-empty bit already attains the upper error $2\ln2$ at $\lambda=1$ as a statement about laws. The two-bit sign exceptional at one point has two independent fair spectral bits, so also attains this error.

A comparison uniform in both the sign and the time cutoff $b$ follows by integrating only to $b$. Specifically,
$$
 -\ln(1+1/\lambda)\le W(b)/I-\mathbb E\min(\tau_\lambda,b)
                    \le (1+\lambda)\ln(1+\lambda)-\lambda\ln\lambda .
$$
The same constants work for any time interval if the truncated time is the length of its intersection with $[0,\tau_\lambda)$. In particular, on disjoint intervals, the **sum of absolute discrepancies** is at most the sum of the constants. This follows by integrating the absolute value of the pathwise difference, which has one sign before the crossing and the other after it.

## 3. Relation to a fully revealed deletion cost

Define $A=\ln_+(p_{S-i}/p_S)$ in the marked experiment, with $\ln_+0=0$. It is twice the natural logarithmic cost in [the adjacent-label calculation](../neighbors/TAIL.md). Almost surely, at large times all extras are gone. Under presence of $i$, the leading term of $B_t$ is then $p_S e^{t(|S|-1)}$ and the corresponding coefficient in $A_t$ is $p_{S-i}$. Hence $e^t L_t\to p_{S-i}/p_S$. By (3) at $\tau$ and Fatou,
$$
              \mathbb E[e^{-\tau}p_{S-i}/p_S]\le1,\qquad
              \Pr(A>\tau+s)\le e^{-s}\quad(s\ge0).                 \tag{7}
$$
For each fixed $s\ge0$, $\mathbb E[e^sL_{\tau+s}]\le1$. This gives the first inequality without requiring uniform integrability. Integrating yields $\mathbb E(A-\tau)_+\le1$.

Each conditional entropy $H(S_i\mid S_{-i})$ divided by $\mu_i$ is the conditional marked expectation of $(1+x)\ln(1+x)-x\ln x$ at $x=p_{S-i}/p_S$. This expression lies between $\ln_+x$ and $\ln_+x+2\ln2$ by differentiation on the two intervals split at one. Thus
$$
 \frac{D(S)}I-2\ln2
     \le \mathbb E(\tau-A)
     \le \frac{D(S)}I+3\ln2,\qquad
 \mathbb E|\tau-A|\le \frac{D(S)}I+3\ln2+2 .                       \tag{8}
$$
At an exact Boolean ratio maximizer through its dimension $D(S)\le2I$, so the mean absolute error in (8) is at most $4+3\ln2$. The mark-specific bound (7) applies even without maximality. On a general law, replacing the time by the final log ratio can lose all the dual total correlation. A label supported on two opposite words of large length has $A=0$ if the words differ in at least two sites.
