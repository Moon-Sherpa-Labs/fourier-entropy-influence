# Correlation can vanish against every low-sensitivity sign and every exact kernel

This result uses a **larger ambient dimension** than [PROFILE](PROFILE.md). The initial $d^2$ question about correlated repairs with $O(d)$ maximum sensitivity is not settled by this example. All sensitivity bounds below allow the competing graph or sign to be chosen after the target.

Let $n=\lceil e^{\sqrt d}\rceil$ and $R_d=n^{1/4}/d^{1/8}$. Take the graphs of [SWITCH](SWITCH.md), with $A$ exactly $d$-regular, $B$ connected, and require
$$
   \tfrac12e^{-5\sqrt d}\le\beta=\lambda_2\le3e^{-5\sqrt d},
       \qquad \lambda_3\ge1/6 .
$$
Let $v$ be a mean-zero second eigenvector of probability norm one. We may additionally require **all** of
$$
 \begin{aligned}
     &\|v\|_\infty\le1+d^{-10},\\
     &\sup_{g\ {\rm sign},\ s_+(g)\le R_d}
                   |\langle v,g\rangle|\le d^{-3/2},\\
     &\sup_{B'}\|\Pi_{\ker L_{B'}} v\|_2\le d^{-3/4}.
 \end{aligned}                                                     \tag{1}
$$
The last supremum is over arbitrary spanning subgraphs of this cube with at most $R_d$ missing edges per vertex. With all these requirements the maximum of $H(\widehat v^2)/d$ still tends to the full Boolean supremum $C$, allowing infinity. Here the maximum over an empty class is taken as zero. The **upper** bound uses [COAREA (2)](COAREA.md) for finite $C$, since $n\beta=o(d^2)$. We prove the lower bound for each fixed nonconstant sign seed $f$ on $h$ bits, with entropy $H_0$ and influence $I_0$.

## 1. A product with a rare additional factor

Write $L=\lceil\ln d\rceil$ and choose
$$
 r=\left\lfloor\log_2\frac{n}{16\sqrt d L}\right\rfloor,\qquad
 m=2^r L,\qquad p=2^{-r},\qquad w=d/(\ln d)^{1/4},\qquad
 j=\left\lfloor\frac{d-4w}{I_0}\right\rfloor.
$$
Then $n/(32\sqrt d)<m\le n/(16\sqrt d)$, $r\sim\sqrt d/\ln2$ and $mp=L$. In each copy in SWITCH use
$$
                     P=z\prod_{i=1}^j f_i\,(-1)^Z ,
$$
with $Z$ the count of exceptional words on $m$ more independent $r$-bit blocks. All sites are disjoint and $z$ is a fresh sign. The input count in the two copies fits since $2rm\le n/(8\ln2)+o(n)$ and the remaining sites, including the $k=\lceil5\sqrt d/\ln2\rceil$ markers in each copy, use only $O_f(d)$ positions. Use the prescribed word on those markers to omit a matching of fraction $q=2^{-k}$. Thus $e^{-5\sqrt d}/2<q\le e^{-5\sqrt d}$.

For the rare product the influence is $2rL=o(d)$ and its entropy is $O(rL)$ by the [one-block probabilities](../replacements/BLOCKS.md). Thus $I(F)/d\to1$ and $H(F)/d\to H_0/I_0$ for the switched sign $F$. The independent sign gives exact balance.

## 2. Bounding all discarded changes

At an input of the active copy its extra rare sensitivity is $r Z+Y$, where $Y$ counts blocks at distance one from the specified word. Marginally $Z$ and $Y$ are binomial with means $L$ and $rL$, respectively. Independence between these two counts is not needed. For a binomial variable of mean $\nu$ the probability of being at least $u\ge\nu$ is bounded by $(e\nu/u)^u$, by exponential Markov at $\ln(u/\nu)$. Hence
$$
    \Pr(Z>w/r)+\Pr(Y>w)=e^{-\omega(\sqrt d)}.
$$
Indeed $w/r$ has order $\sqrt d/(\ln d)^{1/4}$ and $\ln(w/(rL))\sim\tfrac12\ln d$. The seed sum exceeds its mean by more than $w$ with probability at most $\exp[-2w^2/(jh^2)]=e^{-\omega(\sqrt d)}$. Elsewhere outside these three bad events the sensitivity is at most $2+jI_0+3w\le d$ eventually. Even using $s_F\le n$ on the bad events gives $\Delta=2\mathbb E[s_F\mathbf1_{s_F>d}]=e^{-\omega(\sqrt d)}$. In particular (4) of PROFILE gives $\beta\sim2q$ with the required bounds. SWITCH (5)–(6) imply $\|v-F\|_2=O(e^{-5\sqrt d/2})$ for one orientation, the required sup-norm estimate and $H(\widehat v^2)=H(F)+o(1)$.

## 3. Excluding all correlated signs and kernel vectors

Restrict any sign $g$ of maximum sensitivity at most $R_d$ by fixing just the selector. Its maximum sensitivity cannot increase. By [RESET (3)](RESET.md) its degree is at most $R_d^2$, even if it uses all inactive and padding sites. Conditional on either selector value, apply RESET (5) on the active rare blocks with the other active factors as the independent sign. This gives
$$
  |\langle F,g\rangle|
   \le (1-2p)^m \exp\big[R_d^2\operatorname{arcosh}(1/(1-2p))\big]
   \le \exp[-2L+O(\sqrt L)]=d^{-2+o(1)} .
$$
Here $R_d^2\sqrt p=\sqrt{n L/(m\sqrt d)}\le\sqrt{32L}$. The bound holds uniformly without prescribed input agreements. Passing to $v$ proves the second inequality of (1).

Given a candidate graph $B'$, let $D$ be the orthogonal projection onto its kernel, namely conditional expectation on its connected components. The sign of $D F$ with a common tie rule is constant on components. It has maximum sensitivity at most $R_d$, so
$$
         \|D F\|_2^2\le\mathbb E|D F|
           =\langle F,\operatorname{sgn}(D F)\rangle
           \le d^{-2+o(1)} .
$$
Here $|D F|\le1$. Projection contracts the norm of $v-F$, giving the last claim of (1). All conclusions are unchanged by replacing $v$ by $-v$. Taking the seed supremum **after** the lower dimension limit proves the result.

Thus changing the heavy graph before projecting onto an exact kernel cannot in general retain positive correlation in this test. This is a separation of possible approximations. It gives neither a strict inequality between the two FEI constants nor an example of an unbounded entropy ratio. Even for a single fixed seed these approximations can fail.
