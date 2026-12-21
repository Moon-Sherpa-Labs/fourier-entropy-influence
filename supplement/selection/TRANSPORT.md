# Transport of a selected part of the spectrum

**Written derivation for review.** Throughout this note use **natural logs**. The Fourier probabilities $p_S=\widehat f(S)^2$ refer to a sign with uniform inputs and expectation-normalized Walsh transform. Write $d=|S|$, $L_S=\ln(1/p_S)$ on its support and $I=\sum d p_S$. This is the usual [flip influence](../extremal/NORMALIZATION.md). We use no enumeration or pruning.

For an arbitrary event $E$ of nonempty Fourier labels with positive probability, set
$$
      q=\sum_E p_S,\qquad m=\sum_E d p_S,\qquad V=\sum_E d(d-1)p_S .
$$
For $0<\kappa\le1$ let $a=2+\kappa$ and $A=2(1+\kappa)\ln((1+\kappa)/\kappa)$. For **every** $0<t\le1$,
$$
 \boxed{\displaystyle
 \sum_E p_S L_S\le
 m\left[3+2\ln(1/t)+a\ln(I/m)\right]+A t V
                         +(4/t+1)q\ln(1/q) .}                    \tag{1}
$$
A useful second bound without the last term is
$$
        \sum_E p_S L_S\le m[1+a\ln(I/m)]+A V .                  \tag{2}
$$
This improves localization in a different direction from [the earlier excess bound](../splitting/LOCALIZED.md). In particular (1) pays for a small event using its own probability, first and second degree moments and a logarithm of its share of the influence. The previous $15I$ additive term could overwhelm a small selection. The two estimates need not be ordered for a specific event.

## 1. A low-degree estimate on any current sign

First let $r_S=p_S\lambda_S$ with $0\le\lambda_S\le1$, allowing the empty label. Use $q,m,V$ for the corresponding sums under $r$ and write
$$
    \mathsf H(r)=\sum_S r_S\ln(1/r_S)+q\ln q,\qquad
    P=\sum_S p_S\lambda_S\ln\lambda_S .
$$
Zero terms are zero. The first expression is mass times the entropy of the normalized selection. The second is **unweighted by degree**. We will need
$$
       \mathsf H(r)\le m(1+\ln q)+a m\ln(I/m)+ A V .             \tag{3}
$$
If $m=0$ the entropy is zero and the right side is defined to be zero. Otherwise put $\mu_i=\Pr_p(i\in S)$ and $m_i=\sum_{S\ni i} r_S$. Omit indices with $m_i=0$. By subadditivity for $r/q$ and the binary entropy bound in nats,
$$
       \mathsf H(r)\le \sum_i m_i[1+\ln(q/m_i)] .
$$
Fix $\rho=\kappa/(1+\kappa)$ and $\delta=1-\rho=1/(1+\kappa)$. The signed derivative on coordinate $i$ takes the values $0,\pm1$, so its first absolute moment and its squared norm are both $\mu_i$. The smoothing inequality of [FIRST §1](../splitting/FIRST.md), at squared correlation $\rho^2$, gives
$$
          \sum_{S\ni i}p_S\rho^{2(d-1)}
                       \le \mu_i^{\,2-\rho}=\mu_i^{1+\delta}.
$$
For clarity, that inequality follows by writing $s(z)=\sum_{S\ni i}p_S(1-z)^{d-1}$. The first absolute moment after smoothing is at most $\mu_i$ by averaging. Jensen under the density proportional to the squared smoothed derivative and the [two-point log-Sobolev inequality](../smoothing/THINNING.md) give $s\ln(s/\mu_i^2)\le-2(1-z)s'(z)$. Thus $\ln(s/\mu_i^2)/\sqrt{1-z}$ is nonincreasing, starting at $\ln(1/\mu_i)$.

Since $r\le p$, Jensen with weights $r_S/m_i$ on $S\ni i$ shows that
$$
      \delta m_i\ln(1/\mu_i)
       \le m_i\ln(\mu_i/m_i)
            +2\ln(1/\rho)\sum_{S\ni i}(d-1)r_S .
$$
Summing with the entropy estimate and using the log-sum inequality
$\sum_i m_i\ln(\mu_i/m_i)\le m\ln(I/m)$ proves (3).
At the original selection $\lambda=\mathbf1_E$ we have $\sum_E p_S L_S=\mathsf H(r)+q\ln(1/q)$. Here $m\ge q$ since the labels in $E$ are nonempty. This proves (2). We will **not** assume $m\ge q$ after restrictions.

## 2. Transport rule and an entropy difference

For a bit $i$ pair $T$ and $T+i$ with $i\notin T$. Write $a_0=\widehat f(T)$, $b_0=\widehat f(T+i)$, $w=a_0^2+b_0^2$, $u=b_0^2/w$ and $z=(1-u)\lambda_T+u\lambda_{T+i}$. As in [the selected-label calculation](../splitting/LOCALIZED.md), give $T$ in each restricted child the same fraction $\lambda_T^\pm=z$. The child probabilities are $(a_0\pm b_0)^2$. Under uniform fixing the child selected mass at $T$ has mean $wz=r_T+r_{T+i}$. Omit $w=0$, and when $z=0$ set terms multiplied by $wz$ to zero. For $z>0$ put $\tau=u\lambda_{T+i}/z$.

Let $\Delta U=\sum_i(U-\mathbb E_i U^{\rm child})$ on the current state, where the bit value is uniform. With $\psi(u)=\ln2-h(1/2+\sqrt{u(1-u)})$ and $h$ binary entropy in nats, we have
$$
  \Delta\mathsf H-\mathsf H\le\sum_{i,T}wz\psi(u),\qquad
  \Delta P=\sum_{i,T}wz D_{\rm KL}(\tau\|u)\ge0 .                 \tag{4}
$$
The first inequality follows from the exact pair entropy loss $wz[h(\tau)+\psi(u)]$ for unnormalized masses, Jensen for $q\ln q$, and $\sum_{i,T}wz h(\tau)\le\mathsf H(r)$ by conditioning each bit on all the others. The second follows by subtracting $wz\ln z$ from $w[(1-u)\lambda_T\ln\lambda_T+u\lambda_{T+i}\ln\lambda_{T+i}]$. Endpoint values use the actual support. These identities include the pair with $T=\emptyset$.

For every $\beta\ge4$,
$$
    \psi(u)\le (2+4/\beta)\tau+\beta D_{\rm KL}(\tau\|u).
$$
In fact minimize $A_\beta\tau+\beta D_{\rm KL}(\tau\|u)$ with $A_\beta=-\beta\ln(1-2/\beta)$. Subtracting the minimum leaves $\beta$ times a relative entropy from the Bernoulli law with parameter $u e^{-A_\beta/\beta}/(1-u+u e^{-A_\beta/\beta})$. The minimum is $-\beta\ln(1-2u/\beta)\ge2u\ge\psi(u)$ by the [binary estimate](../splitting/FLOW.md) converted to nats. The log series gives $A_\beta\le2+4/\beta$ for $\beta\ge4$. As $\sum_{i,T}wz\tau=m$, (4) implies
$$
                \Delta\mathsf H-\mathsf H
                       \le(2+4/\beta)m+\beta\Delta P .            \tag{5}
$$
## 3. Stopping the random restriction at positive retention

Start with the event $E$. Give each coordinate an independent exponential clock of rate one. When it rings, fix that coordinate to an independent fair bit and perform the update of §2. Use $s=e^{-\text{elapsed time}}$, so $s$ is the retention probability. Bars denote expectations at that time. In particular $\bar P(1)=0$. The updated selection can depend on the **order** of earlier restrictions. Keep the full current state when applying the clock rule.

For any functional $U$ of the present state,
$$
                       s\,\bar U'(s)=\mathbb E\Delta U .
$$
Indeed over an elapsed-time interval of length $h$ each still present bit rings with probability $h+O(h^2)$ and two or more rings have probability $O_n(h^2)$. The process is finite and the chain rule gives the identity. At the expectation level each update projects the selected and unselected masses onto the remaining labels separately. Conditional on a fixed order, repeated averaging projects onto the surviving coordinates. Thus
$$
       \bar q(s)=q,\quad\bar I(s)=s I,\quad
       \bar m(s)=s m,\quad\bar V(s)=s^2 V.
$$
No assertion that the selected law is itself a Fourier law is needed. Convexity of $x\ln x$ gives $0\ge\bar P(s)\ge q\ln q$ by averaging first over current labels and then over the process. Also $\bar P'(s)\ge0$ by (4).

For $s\in[t,1]$ use $\beta(s)=4\sqrt{s/t}$ in (5). Then
$$
 \left(\frac{\overline{\mathsf H}(s)}s\right)'
    \le (2+\sqrt{t/s})\frac m s
            +\frac{\beta(s)}s\,\bar P'(s).
$$
Since $\beta(s)/s\le4/t$ and $\int_t^1\sqrt{t/s}\,ds/s\le2$,
$$
     \mathsf H(r)\le\frac{\overline{\mathsf H}(t)}t
           +m[2\ln(1/t)+2]+\frac4t q\ln(1/q).                     \tag{6}
$$
Finally use (3) on the random sign at $t$, discard the nonpositive term $m_{\rm current}\ln q_{\rm current}$, and apply the log-sum inequality over realizations. This gives
$\overline{\mathsf H}(t)/t\le m[1+a\ln(I/m)]+A tV$. Adding back $q\ln(1/q)$ at the original selection proves (1).

The factor $1/t$ in (6) precludes sending $t$ to zero for a small selection. The [level estimates](MOMENTS.md) choose a positive stopping scale and keep the dependence on the probability of the selected set.

## 4. An exact warning about the history

Take the sign on three bits equal to $-1$ except at $111$, with unnormalized Walsh numerators $-6$ at zero and $\pm2$ elsewhere. Select just the label consisting of bit zero. Fix bits zero and one both to zero. If bit zero is fixed first, the child is constant and its sole label has selected fraction $1/(9+1)=1/10$. This fraction then remains unchanged. If bit one is fixed first, the two labels paired into the surviving empty label are both unselected. That child is again constant, and the selected mass remains zero. The two orders give the same final restriction. This rules out treating the fractions as functions of the final restricted sign and free set alone. The [exact history check](transport.txt) records this example. The mean projection formulas in §3 hold for each order after averaging all fair values.
