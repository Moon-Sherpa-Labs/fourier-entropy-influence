# Grouping coordinates and keeping the parity in each group

Take a law $p$ as in [SUBSETS](SUBSETS.md) with $I>0$. Assign each site independently and uniformly to one of $M\ge1$ groups by a map $J$, independently of $S$. Let $T=\pi_J S$ be the set of group names with an odd number of occupied sites. Empty groups and cancelled pairs are permitted. Set $K_M(p)=H(T\mid J)$. Throughout the note logs are natural. For $M\ge I$, set $t=\ln(M/I)$.

## 1. Upper bound from reporting a subset

For any $A\subseteq S$ reported with a rule independent of $J$ given $S$, write $\delta=\mathbb E|S\setminus A|/I$. Then
$$
 K_M(p)\le \mathsf I(S;A)+ M h(\min(1/2,\delta I/M))
         \le \mathsf I(S;A)+\delta I(t+1-\ln\delta),              \tag{1}
$$
with the endpoint convention at zero. Indeed $T$ is determined by $A,J$ and $\pi_J(S\setminus A)$. By data processing $\mathsf I(T;A\mid J)\le\mathsf I(S;A)$. Each parity indicator of the residual has mean at most $\delta I/M$ by the union bound, and the sum of their entropies gives the claimed upper estimate. The truncation of the upper bound on the mean at $1/2$ uses the maximum of binary entropy there. The second inequality uses monotonicity of $x(1-\ln x)$ on $[0,1]$. In particular
$$
                       K_M(p)\le F_t(p)+I.                       \tag{2}
$$
The truncation at $1/2$ in (1) matters. For example $M=1$ and a size distribution half zero and half two give $\delta I/M=1$ for the empty report but parity is deterministic there. The law with sizes zero, one, two of probabilities $1/4,1/2,1/4$ at $M=1$ instead has fair parity despite the same parameter one, disproving the proposed untruncated version of (1).

## 2. Lower bound by a collision experiment

Independently resample $S'$ from the posterior given $(J,T)$. Thus $(S',J)$ has the law of $(S,J)$ and the two labels have equal parities under $J$. Define
$$
 A=S\cap S',\quad k=|S\triangle S'|/2,\quad
 \delta=\mathbb E k/I=\mathbb E|S\setminus A|/I\in[0,1].
$$
Here $k$ is integer because parity agrees in every group. The identity
$$
 K_M(p)=\mathsf I(S;S')+\mathsf I(J;S\mid S')                    \tag{3}
$$
holds since $\mathsf I(S;J,S')=\mathsf I(S;J,T)$ by conditional independence and reconstruction of $T$ from $(J,S')$. The conditional term in (3) is the mean divergence of the map given $S,S'$ from its original law, since $J$ and $S'$ are independent. At a pair differing on $2k$ sites its conditional law is supported on the event that all $2k$ sites have even group counts. This event has probability at most
$$
          (2k-1)!! M^{-k},
$$
by pairing sites within each group and taking a union bound over the possible pairings. It has probability one for $k=0$. For $k\ge1$,
$$
 \ln(2k-1)!!\le k\ln(2k)-k+1.
$$
Indeed split the sum of $\ln(j-1/2)$ at $j=1$. For $j\ge2$ the excess over the integral of $\ln x$ on $[j-1,j]$ is at most $1/(24(j-1)^2)$ by Taylor's formula with the linear term integrated out. On $[0,1]$ it is $1-\ln2$. The total excess is less than one, using $\sum j^{-2}\le2$. Therefore
$$
 \mathsf I(J;S\mid S')\ge
         (t+1-\ln2)\delta I-\mathbb E[k\ln(k/I)]-\Pr(k>0).
$$
Negative lower bounds at some individual pairs cause no problem. Also
$$
 \mathsf I(S;S')\ge \mathsf I(S;A)-H(A\mid S')
                      \ge\mathsf I(S;A)-I h(\delta).
$$
For the second estimate, given $S'$ only a selection of its sites is needed. Subadditivity within $S'$ and Jensen over those sites, weighted by their occurrence probabilities, give the stated bound. The expected number omitted from $S'$ is $\delta I$.

Write $d=|S|$. Since $k\le(d+d')/2$ and $v\mapsto v[\ln(v/I)]_+$ is convex and nondecreasing, (3) yields
$$
 \boxed{\displaystyle
 K_M(p)\ge F_t(p)-\ln(1+2/e)I
        -\mathbb E d[\ln(d/I)]_+-\min(1,I).}                    \tag{4}
$$
Use $\max_{0\le x\le1}\{h(x)-(1-\ln2)x\}=\ln(1+2/e)$. The positive logarithm term is bounded by $\sqrt{\mathrm{Var}(d)}+\mathrm{Var}(d)/I$ since $\ln z\le z-1$ and $\mathbb E(d-I)_+\le\sqrt{\mathrm{Var}(d)}$. At $d=0$ take the product zero.

## 3. Many copies at fixed price

Fix any finite law $p$ and finite $t\ge0$. For the concatenation of $m$ independent copies let $M_m=\lceil e^t mI\rceil$. By additivity and the Lipschitz estimate for $F_t$, (2) and (4) imply
$$
 \boxed{\begin{aligned}
  F_t(p)-\ln(1+2/e)I&\le
        \liminf_m K_{M_m}(p^{\otimes m})/m\\
     &\le\limsup_m K_{M_m}(p^{\otimes m})/m\le F_t(p)+I .
 \end{aligned}}                                                  \tag{5}
$$
The deviation error in (4) is $o(m)$ because the variance of the count on $m$ copies is $m\,\mathrm{Var}(d)$. This is a seed-first limit. The variance estimate alone gives no onset uniform over signs. In particular, no existence of a limit between the two extremes in (5) is required.
