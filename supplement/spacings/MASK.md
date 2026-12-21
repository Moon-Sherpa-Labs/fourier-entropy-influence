# Retaining only the number of earlier reports

Here a simpler random experiment removes the need to keep **any** identities on one side of a cut. It also puts the role of the Boolean sign on a single term. Unlike the [spacing bound](GAPS.md), the cut is decided before looking at the sampled label.

## 1. A comparison for all probability laws

Draw $S\sim p$ on subsets of $[n]$, $d=|S|$, $I=\mathbb E d$, $H=H(S)$ in nats. Independently put each site in $P$ with probability $\alpha\in(0,1)$, and let $J=P^c$, $q=1-\alpha$. Observe
$$
             T=S\cap J,\qquad K=|S\cap P|.
$$
For this outcome let $B\sim p$ be a fresh sample and define the mass
$$
          V=V(P,T,K)=\Pr_B(T\subseteq B,\ |B\cap P|\le K).
$$
In particular $V\ge p_S>0$ almost surely. The condition on $J$ is inclusion, with no record of the missed sites there. We have the estimates
$$
 \boxed{\quad qH-I\ln(1/\alpha)\le H(T\mid P)-I\ln(1/\alpha)
                \le\mathbb E\ln(1/V)\le H(T,K\mid P)\le H .\quad}    \tag{1}
$$
The upper bounds use the containment of the event of an exact match of $(T,K)$ and independence of $P$. For the leftmost inequality expand in a fixed site order. On the event $i\in J$, conditioning the next bit on only the previous bits in $J$ gives entropy at least conditioning on all previous bits. Sum with inclusion probability $q$.

For the remaining comparison let $p_P(T)=\Pr(S\cap J=T\mid P)$ and use
$$
             R(P,T)=\alpha^{|T|}\sum_{B\supseteq T}
                                           p_B\alpha^{|B\cap P|}.
$$
On every sampled triple $R(P,T)\ge\alpha^d V(P,T,K)$. Further,
$$
       \mathbb E_P\sum_{T\subseteq J}R(P,T)
       =\sum_B p_B\mathbb E_P\alpha^{|B\cap P|}(1+\alpha)^{|B\cap J|}
       =\sum_B p_B[\alpha^2+(1-\alpha)(1+\alpha)]^{|B|}=1 .
$$
The normalization is averaged over the mask. It need not hold at each mask. In particular
$$
          \mathbb E[\alpha^d V/p_P(T)]\le1.                       \tag{2}
$$
Indeed the ratio with $R$ in place of $\alpha^d V$ averages to at most one by cancellation, omitting any zero-probability outcomes. Taking logs and using Jensen proves (1). Also the probability that $-\ln p_P(T)$ exceeds $\ln(1/V)+d\ln(1/\alpha)$ by more than $s\ge0$ is at most $e^{-s}$. For the opposite difference use $\ln(1/V)+\ln p_P(T)\le-\ln\Pr(K\mid T,P)$ at the observed count.

## 2. A derivative on the original input

Let now $p_B=\widehat f(B)^2$ for a sign with expectation-normalized Walsh coefficients. For a set $T$ define the signed derivative $D_T f=\mathbb E_{x_T}\chi_T f$ on the remaining sites. Put
$$
               W=\|D_T f\|_2^2,\qquad
               M=\ln(W/V).
$$
The quantities here are evaluated at the sampled $(P,T,K)$. Let $\Pi_{\le K}^P$ retain all Walsh labels with at most $K$ sites from $P$, with no constraint elsewhere. By Parseval,
$$
           W=\sum_{B\supseteq T}p_B,\qquad
           V=\|\Pi_{\le K}^P D_T f\|_2^2 .                        \tag{3}
$$
For each fixed $T$ of size $b\ge1$, $D_T f$ has values in $2^{1-b}\mathbb Z$, including negative values and zero. Therefore
$$
 W\ge 2^{1-b}\mathbb E |D_T f|\ge2^{1-b}|\widehat f(S)|
$$
on this sample, since $S\supseteq T$. For $T=\varnothing$ use $W=1$. It follows from (1) that
$$
 \boxed{\quad
 (1/2-\alpha)H-
       [\ln(1/\alpha)+q\ln2] I\ \le\ \mathbb E M\ \le\ H .\quad}     \tag{4}
$$
One may drop the contribution from $T=\varnothing$ at additional cost at most $\alpha I$ in the lower bound, as proved in §3.

Thus for example at $\alpha=1/4$, a uniform estimate $\mathbb E M\le L I$ would give $H\le(4L+11\ln2)I$ in all dimensions. In the other direction any finite FEI bound controls $\mathbb E M$ immediately. The estimate still needed is on the **lower tail** of a degree distribution of a genuine signed derivative. It does not follow from integrality of that derivative, since the projection in (3) need not have integer values.

## 3. Removing the empty derivative

For a fixed mask abbreviate $v_k=\Pr(T=\varnothing,K\le k\mid P)$ and $v_{-1}=0$. When $T=\varnothing$ the condition in $V$ is just $|B\cap P|\le K$. Hence $V\ge v_K$, but charging $\ln(1/v_K)$ can overpay. A sharper bound uses $V_k=\Pr(|B\cap P|\le k\mid P)$, which agrees with $V$ at these outcomes. Conditional on $P$ the distribution of $|S\cap P|$ has CDF $V_k$. Therefore
$$
 \mathbb E[\mathbf1_{T=\varnothing} M\mid P]
 \le\sum_{k\ge0}(V_k-V_{k-1})(-\ln V_k)
 \le V_0(-\ln V_0)+\int_{V_0}^1-\ln x\,dx=1-V_0 .
$$
At $V_0=0$ take the continuous interpretation, and $V_{-1}=0$. Averaging gives at most $\Pr(K>0)\le\alpha I$. This proves the claimed deletion with the stated cost for every mask probability.

## 4. Order of comparison with existing tests

This test concerns the logarithm of the inverse fraction of derivative energy on low **masked** degrees. The [earlier containment comparison](../smoothing/CONTAINMENT.md) and [completion quantiles](../smoothing/SCALES.md) used membership of $T$ alone with a soft weight on **all** the remaining degrees. Formula (2) gives a direct normalized comparison for the hard cutoff at the sampled count. No approximation limit, regularity assumption or conditioning on a high-probability set is used in (1)–(4).
