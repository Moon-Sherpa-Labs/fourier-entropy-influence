# Hidden degrees with exponential weights

Use the observation law of [MASK](MASK.md) with $0<\alpha<1$, $q=1-\alpha$, and the budget of [BUDGET](BUDGET.md). With natural logs define
$$
 W_s(P,T)=\sum_{B\supseteq T}p_B e^{-s|B\cap P|},\qquad
 \ell_p(s)=\mathbb E\ln(1/W_s),\qquad s\ge0.
$$
In particular $W_0=W$ and $L(s)=\ell_p(s)-\ell_p(0)$ in BUDGET. Subscripts with a sign or a law both refer to its label probabilities. The function $\ell_p$ is increasing in the weak sense, concave and differentiable, with derivative the mean number of hidden hits under the corresponding tilted completion. The term removed at zero is essential for the value on one sign.

## 1. Optimizing the normalization

For $s>0$ take $c=\alpha(1-e^{-s})/q>0$, which need not be a probability. Then
$$
   \mathbb E_P\sum_{T\subseteq J} c^{|T|} W_s(P,T)
       =\sum_B p_B\big[\alpha e^{-s}+q(1+c)\big]^{|B|}=1 .
$$
By log-sum on the joint mask and report, and by restricting $W_s$ to exact reports and applying Jensen on the posterior count,
$$
 H(T\mid P)+qI\ln c\ \le\ \ell_p(s)\
                      \le\ H(T\mid P)+s\alpha I.                 \tag{1}
$$
Indeed $W_s\ge p_P(T)\mathbb E[e^{-sK}\mid P,T]$. Thus for $\beta\ge\alpha$,
$$
 \begin{split}
 R_\beta(p)&=\sup_{s\ge0}(\ell_p(s)-\ell_p(0)-s\beta I),\\
 \Theta-A(\alpha,\beta)I&\le R_\beta(p)\le\Theta,\\
 A(\alpha,\beta)&=(q+\beta)\ln(q+\beta)-\beta\ln\beta-q\ln\alpha .
 \end{split}                                                     \tag{2}
$$
For the lower estimate minimize $s\beta-q\ln c$ at $s=\ln(1+q/\beta)$ by differentiation. At $\beta=\alpha$ this gives the same $\ln(1/\alpha)$ as BUDGET (1). At larger budgets it improves that bound, with only logarithmic growth in $\beta$ for fixed $\alpha$. In particular if $R_\beta\le L I$ for all signs at **one fixed** $\beta\ge\alpha$, then $C\le(L+A)/q$ in nats. This implication still requires an unproved premise.

## 2. A limit that removes the subtraction

Here and below the supremum over signs permits any finite number of bits and requires $I>0$. Set
$$
 \mathcal A(s)=\sup_f\frac{\ell_f(s)}{I(f)},\qquad
 \mathcal R_\beta=\sup_f\frac{R_\beta(f)}{I(f)} .
$$
Then, in extended numbers,
$$
 \boxed{\displaystyle
 \mathcal R_\beta
   =\sup_f\frac{R_\beta(f)+\ell_f(0)}{I(f)}
   =\sup_{s>0}(\mathcal A(s)-\beta s) .}                         \tag{3}
$$
We prove the potentially difficult direction with a sequence of actual signs. For a fixed nonconstant seed $f$ on $n$ bits, form $m$ copies on separate inputs, multiplied together. Add $m^2$ unused input bits and one fresh bit $z$. Let $r=\lceil 4\log_2(m+1)\rceil$ and $\delta=2^{-r}$. Switch on the all-positive word of $r$ further selector bits to parity of **all** $N=mn+m^2+1$ nonselector bits, including $z$. Call the resulting sign $g_m$. The main branch is independent of $z$. Exactly as in BUDGET §2,
$$
 I(g_m)=(1-\delta)m I(f)+\delta(N+r),\qquad
 0\le\ell_{g_m}(0)\le 2r\ln2.
$$
Thus $I(g_m)/m\to I(f)$ and $\ell_{g_m}(0)/m\to0$.

We claim for each **fixed positive** $s$ that
$$
                     \lim_{m\to\infty}\ell_{g_m}(s)/m=\ell_f(s). \tag{4}
$$
The squared Walsh law includes a component of mass $a=(1-\delta)^2$ with product labels and no other sites. Condition the sampled label on this component. At the resulting observations put $U=\prod_{j=1}^m W_s(P_j,T_j)$ from the seed blocks. If $D$ of the $m^2$ unused main-branch bits belong to $P$, then
$$
                  a U\ \le W_s^*(P,T)\le U+\delta e^{-sD}.
$$
Indeed the other main-branch labels differ only on selector sites, their total weight together with the first component being $1-\delta$. Each parity-branch label contains every padding bit. These facts follow by expanding the selector indicator, with the two branches on disjoint supports distinguished by $z$.

Write $b_f=\max_{S:p_S>0}\ln(1/p_S)$. We have $U\ge\exp(-m(b_f+sn))$ using the actual labels. On $D\ge\alpha m^2/2$, the logarithm of $1+\delta e^{-sD}/U$ tends uniformly to zero. The complementary event has probability tending to zero by the variance of the binomial count. There the possible loss in the lower estimate for $-\ln W_s^*$ is at most $m(b_f+sn)$. The upper estimate costs just $-\ln a$ on this entire component. For labels outside the component use $0\le-\ln W_s^*\le (2\ln2+s)(N+r)$, since any nonzero sign coefficient in dimension $N+r$ has magnitude at least $2^{-(N+r)}$. Their weight is at most $2\delta$. Taking expectations proves (4).

Using any fixed $s>0$ in (2), the lower limit of $R_\beta(g_m)/I(g_m)$ is at least $\ell_f(s)/I(f)-s\beta$. Take the supremum in $s$ after this limit, with continuity for each seed including $s=0$. The reverse bound of (3) follows by dropping $\ell_f(0)\ge0$ in (2) and interchanging two suprema.

In fact the limit for each seed is exact,
$$
       \lim_{m\to\infty} R_\beta(g_m)/m=R_\beta(f)+\ell_f(0).      \tag{5}
$$
For the upper bound use the same component decomposition. Given the observation, randomize the component according to its true posterior. In the first component apply the $m$ seed budget optimizers independently. In the second take the exact posterior within it. The mean cost in hidden hits is at most $a m\beta I(f)+\alpha(I(g_m)-a m I(f))\le\beta I(g_m)$. For a law supported on completions, its KL to the inclusion reference equals its KL to the unconditional spectrum plus $\ln W^*\le0$ as a correction. Bound the latter KL to the unconditional spectrum using convexity over the two components and dominance of each weighted component by the full law. The mean is at most
$$
    h(a)+a m(R_\beta(f)+\ell_f(0))+(1-a)(N+r)\ln2 .
$$
Here $h$ is binary entropy in nats. The first component's price uses the KL to the **unconditional** seed law. The second costs at most the entropy of a label conditional on being in that component, by the posterior identity. This gives the matching upper limit. In particular, (5) has no hidden appeal to a uniform choice of optimizing $s$.


## 3. Large budgets and the order of optimization

For each fixed sign the reference law meets the budget once $\beta\ge\ell'_f(0)/I(f)$, and then $R_\beta(f)=0$. In fact for every law
$$
                  \ell'_p(0)\le\alpha(1+qn)I.                   \tag{6}
$$
For any $i\notin T$, conditional on $T$ the hidden probability is $\alpha+q\,\Pr(i\in S\mid T)$, since a site outside $S$ still has its independent hidden coin. Under the fresh inclusion law the completion depends only on $T$ and is conditionally independent of the mask given $T$. Write $a_i(T)=\mu_T(i\in B)$, $u_i(T)=\Pr(i\in S\mid T)$. Then
$$
 \ell'_p(0)=\mathbb E\sum_{i\notin T}a_i(T)(\alpha+q u_i(T)).
$$
Use $\sum_{i\notin T}a_i(T)\le n-|T|$ for nonempty $T$, and the exact $I$ for empty $T$. Using $a_i\le1$ only in the other term gives
$$
 \ell'_p(0)\le \alpha I\,\Pr(T=\varnothing)
 +\alpha n\,\Pr(T\ne\varnothing)-\alpha\mathbb E|T|
 +q\,\mathbb E|S\setminus T|\le\alpha I+\alpha qnI .
$$
Here $\Pr(T\ne\varnothing)\le qI$ and the last two terms cancel. The subtraction of $|T|$ matters for this calculation. In particular the finite-dimensional budget threshold is uniform over all laws in that dimension.

The two orders of taking limits give
$$
 \boxed{\displaystyle
 0=\sup_f\lim_{\beta\to\infty}R_\beta(f)/I(f)
 < q\ln2\ \le\
 \lim_{\beta\to\infty}\sup_f R_\beta(f)/I(f)
 =\lim_{s\downarrow0}\mathcal A(s).}                             \tag{7}
$$
The two-bit sign taking one exceptional value has a uniform law on four labels, $I=1$, $W=2^{-|T|}$, so $\mathcal A(0)\ge q\ln2$. The right limit is at least $\mathcal A(0)$. To prove equality of the limits in (7), (3) gives the lower bound by letting $s\downarrow0$ at fixed $\beta$. If $C=\infty$, then $\mathcal A(s)=\infty$ for every $s>0$ by (1) and $H(T\mid P)\ge qH$. Otherwise $\mathcal A(s)\le C+\alpha s$, so for $s\ge u>0$ the objective of (3) is at most $C-(\beta-\alpha)u$. For $s<u$ it is at most $\mathcal A(u)$. Take $\beta\to\infty$ and then $u\downarrow0$.

Thus finiteness of the common limit on the right of (7) is **equivalent** to finite FEI. There is no conclusion that $\mathcal A(0)$ equals that limit. The pointwise derivative estimate of MASK only shows $\ell_f(0)\le H(f)/2+qI\ln2$. The signs of §2 with the two-bit seed have $\ell_{g_m}(0)/I(g_m)\to0$, whereas for each fixed $s>0$ their normalized values tend to $q\ln2+\alpha\ln(2/(1+e^{-s}))$. In particular convergence to the zero-tilt value is not uniform over signs. By concavity, the mean hidden hits at zero divided by influence are unbounded on this family. Their $H/I$ stays bounded since the exceptional component has weight $O(\delta)$ and entropy at most $(N+r)\ln2$.

The same family gives unbounded conditional means without any need for a growing entropy ratio. This prevents a uniform replacement of the optimized completion by the unchanged reference for any finite budget.
