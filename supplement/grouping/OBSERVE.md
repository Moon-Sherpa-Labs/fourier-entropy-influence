# An observation compared with the best subset report

Take any probability law of a set $S\subseteq[n]$, with $I=\mathbb E |S|$, and use nats. At fixed $t\ge0$ let $Y$ consist of $S$ and independent extra sites, each site outside $S$ added with probability $q=e^{-t}$. Put $W(t)=\mathsf I(S;Y)$ and use [the report cost](SUBSETS.md) $F_t$. Given $Y$, take independent posterior draws $S,S'$, reusing the original $S$ as the first. Write $\pi_i=\Pr(i\in S\mid Y)$ and
$$
       B(t)=\mathbb E|S\setminus S'|
            =\sum_i\mathbb E\pi_i(1-\pi_i),\qquad \delta=B(t)/I .
$$
Omit the ratio and put all costs equal to zero for $I=0$. The following are uniform in the law, dimension and prices. Here $h$ is binary entropy in nats.

## 1. Conditional relative entropy and exact support

For any $a\ge0$,
$$
 \boxed{\quad W(t)\le F_t,\qquad
     F_a\le W(t)+(a-t)B(t)+I h(\delta)
           \le W(t)+I\ln(1+e^{a-t}).\quad}                       \tag{1}
$$
For the first inequality, take any report $A\subseteq S$, independent of the added noise given $S$. Then $W(t)\le\mathsf I(S;A)+\mathsf I(S;Y\mid A)$. Bound the conditional information by the expected divergence of the observation given $S$ from the law obtained by adding noise to $A$. This is $t\mathbb E|S\setminus A|$, by forcing each missed site to appear. This proves the first assertion.

For the reverse bound use the posterior draw as the second label. By conditional independence,
$$
 W(t)=\mathsf I(S;S')+\mathsf I(S;Y\mid S').
$$
The output given $S'$ has the original channel law at $S'$. Its conditional distribution given $S,S'$ is supported on outputs containing $S\cup S'$. This event has probability $e^{-t|S\setminus S'|}$ under the law given $S'$ alone. Thus the last term is at least $tB(t)$ by data processing to this event. The report $A=S\cap S'$ satisfies
$$
  \mathsf I(S;A)\le \mathsf I(S;S')+H(A\mid S')
                  \le\mathsf I(S;S')+Ih(\delta).
$$
Use subadditivity on the positions of $S'$ and Jensen weighted by their occurrences, as in [COLLISIONS §2](COLLISIONS.md). The mean omission from either set is $B(t)$. This proves (1) after optimizing the scalar expression. In particular $0\le F_t-W(t)\le(\ln2) I$. The difference need not vanish. For a single fair bit at $t=\ln2$, $F_t=(\ln2)/2$, $W(t)=h(3/4)-(\ln2)/2$. The two-bit sign exceptional at one input gives two independent copies.

## 2. A second proof by a likelihood estimate

Consider a different observation with independent channel outputs $Y_i$ given $S$, having fixed finite-alphabet laws $P,Q$ for an occupied and empty site respectively. Suppose $P\ll Q$, and write $t=D(P\Vert Q)$, $c=\chi^2(P\Vert Q)=\sum_{y:Q(y)>0} P(y)^2/Q(y)-1$. Then for every $a\ge0$,
$$
  F_a+(t-a)I-I\ln(1+ce^{-a})\le\mathsf I(S;Y)\le F_t .           \tag{2}
$$
The upper bound uses the same reference channel at $A$. For the lower bound let $w$ be any probability admissible at $a$ in [SUBSETS (3)](SUBSETS.md) with finite $D(p\Vert w)$ and write $K_s$ for the channel law at $s$. Use subscripts $p,w$ to indicate mixtures over those priors. The chain rule and data processing give
$$
 tI-\mathsf I(S;Y)=D(K_p\Vert Q^n)
 \le D(p\Vert w)+\mathbb E_{s\sim p}\mathbb E_{K_s}
                         \ln\frac{K_w(Y)}{Q^n(Y)} .
$$
For the second term apply Jensen separately at each $s$. The expectation **before taking the logarithm** of the likelihood ratio under $K_s$ is
$$
  \sum_b w_b(1+c)^{|s\cap b|}
      =\sum_{A\subseteq s}c^{|A|}\Pr_w(b\supseteq A)
      \le (1+ce^{-a})^{|s|}.
$$
Use the dual optimum in SUBSETS (4), made a probability if needed. For the original observation $c=e^t-1$. In particular $F_t-W(t)\le I\ln(2-e^{-t})$. The argument compares the two quantities per unit influence even when $n/I$ is arbitrarily large.

## 3. Order of limits and what the comparison buys

For sign spectra define $\mathcal W(t)=\sup_{n,f:I>0}W(t)/I$. For $t\ge\ln2$ use [SIGN (5)](SIGN.md) with $G(t)=E(e^{-t})/e^{-t}$, where $E$ is the optimal limiting entropy density at the stated mean influence. Then
$$
 G(t)-1-\ln(2-e^{-t})\le \mathcal W(t)
                    \le G(t)+2+\ln(1+2/e).
$$
Taking a single sign first, $W(t)\to H$ by convergence on its fixed finite alphabet. Taking the supremum after that gives the same extended value $C$ as taking the increasing limit of $\mathcal W(t)$, since both operations here are suprema. This statement requires no uniform convergence to $H/I$ and supplies no finite bound on $C$.
