# Comparing noise levels and conditioning on supersets

**Direct upper-bound route for review.** One can choose different noise levels for different Fourier labels with a dimension-free loss. A probabilistic condition on the low-degree mass given containment would suffice for FEI. It is also necessary, and the most direct proof using conditional means fails on an explicit Boolean family.

## 1. Moving each label to a different scale

Use the [thinning definitions](THINNING.md) with retention $0<t<1$. In particular, for $S$ of law $p_S=\widehat f(S)^2$,
$$
 s_T(t)=\sum_{S\supseteq T}p_S(1-t)^{|S|-|T|},\quad
 \nu_t(T)=t^{|T|}s_T(t),\quad u_T(t)=\mathbb E|g_T(t,X)| .
$$
Include $t=0$ by continuity. Let $k=|T|$, $r_T(t)=\log_2(u_T(t)/s_T(t))$, $R_q=\mathbb E_{\nu_q} r_T(q)$ and $I=\mathbb E_p|S|$. Omit labels of zero $\nu_q$ mass. For $0<q<1$,
$$
 \boxed{
 R_q\le\frac{(1/2+1/e)q I}{\ln 2}
 +\sum_{T\ne\emptyset}\nu_q(T)
       \inf_{0<t\le q}\left[r_T(t)+k\log_2(q/t)\right].
 } \tag{1}
$$
The time can be chosen separately for every nonempty label, with no discretization. Conversely the sum of infima is at most $R_q$ by taking $t=q$.

For a proof, $u_T(q)\le u_T(t)$ because the additional averaging with correlation $\sqrt{(1-q)/(1-t)}$ contracts the first absolute moment. Consequently
$$
 r_T(q)\le r_T(t)+k\log_2(q/t)+\log_2(\nu_t(T)/\nu_q(T)).
$$
For nonempty labels $\nu_0(T)=0$ and $\nu'_t(T)\le k\nu_t(T)/t$. Thus
$$
 \sum_{T\ne\emptyset}\sup_{0<t\le q}\nu_t(T)
 \le\int_0^q\sum_{T\ne\emptyset} k\nu_t(T)/t\,dt=qI.
$$
Equivalently, give each member of $S$ a uniform independent arrival time. A nonempty label seen by time $q$ must be visited at an arrival, and the expected number of such arrivals is $q I$. Using $x\log_2(y/x)\le y/(e\ln2)$ bounds the sum of the last terms after weighting by $\nu_q$. For the empty label use $u_\emptyset\le\sqrt{s_\emptyset}$ and $-x\ln x\le1-x$ to bound its contribution by $(1-\nu_q(\emptyset))/(2\ln2)\le q I/(2\ln2)$. This proves (1).

## 2. Costs for the original conditional law

Let $P_T$ be the law of a **fresh** label $S'$ drawn from $p$ conditional on $S'\supseteq T$. This law is generally different from the posterior of the label which yielded $T$ by thinning. For $L\ge0$ put
$$
 b_T(L)=P_T(|S'|-k\le L),\qquad d_T=\mathbb E_{P_T}(|S'|-k).
$$
At zero retention the signed derivative takes values in $2^{1-k}\mathbb Z$ when $k>0$. Hence $u_T(t)\le u_T(0)\le 2^{k-1}s_T(0)$. Also
$$
 s_T(t)/s_T(0)\ge b_T(L)(1-t)^L,\qquad
 s_T(t)/s_T(0)\ge (1-t)^{d_T}
$$
by restriction and by Jensen respectively. Taking $t=\min(q,k/(k+L))$ yields $L\log_2(1/(1-t))\le k/\ln 2$, including $L=0$. Write $\log^+ x=\max(0,\log_2 x)$. Define
$$
 Q_q=\sum_{T\ne\emptyset}\nu_q(T)\inf_{L\ge0}
       \left[\log_2(1/b_T(L))+k\log^+\big(q(1+L/k)\big)\right]
$$
where a zero fraction gives infinite cost. Equation (1) implies
$$
                R_q\le Q_q+q I\left(1+\frac{3/2+1/e}{\ln2}\right).
 \tag{2}
$$
The same upper bound is valid if $Q_q$ is replaced by the mean-based expression $\sum_{T\ne\emptyset}\nu_q(T)\,k\log^+(q(1+d_T/k))$, by the second estimate with $L=d_T$. Section 4 rules out bounding this replacement by a multiple of $I$.

For comparison put $\Theta_q=\mathbb E_{\nu_q}\log_2(s_T(0)/s_T(q))$. Directly,
$$
 R_q\le qI+\Theta_q,\qquad 0\le\Theta_q\le H(\nu_q)+qI\log_2 q
       \le H(f)-(1-q)I\log_2(1-q).
 \tag{3}
$$
The first inequality also uses $u_\emptyset(0)=s_\emptyset(0)=1$. For the posterior of the original $S$ given the actual thinned $T$, let $m_T$ be its conditional mean of $|S|-k$. This posterior weights $P_T$ by $(1-q)^{|S|-k}s_T(0)/s_T(q)$. By Markov, $b_T(2m_T)\ge s_T(q)/(2s_T(0))$, including $m_T=0$. The mean of $m_T$ is $(1-q)I$. Taking $L=2m_T$ and using $\log_2(1+x)\le x/\ln2$ gives
$$
                    Q_q\le\Theta_q+qI+2(1-q)I/\ln2.             \tag{4}
$$
Thus finiteness of the optimal ratios for $Q_q,\Theta_q,R_q$ and $H$ are all equivalent at each fixed $q$. No direction in these comparisons proves finiteness.

## 3. A fixed-mass test using only containment

Fix $0<q<1$. The following condition for all Boolean signs is equivalent to FEI. There must be absolute $K<\infty$ and $\delta>0$ with
$$
 \boxed{\quad
  \Pr_{T\sim\nu_q}
  \left\{P_T(|S'|\le K I)\ge 2^{-K I}\right\}\ge\delta .
 \quad} \tag{5}
$$
On the indicated event $k\le K I$ and $s_T(q)/s_T(0)\ge2^{-K I}(1-q)^{K I}$. Apply this bound to arbitrarily many independent copies of a fixed $f$. The logarithms defining $\Theta_q$ add as independent identically distributed random variables. By the weak law, (5) implies $\Theta_q\le K(1-\log_2(1-q))I$. By (3) and (4) of [THINNING](THINNING.md), this would give
$$
 H(f)\le\left[2+\log_2(1/q)+\frac{2(1-q)}{q\ln2}
                     +\frac{2K(1-\log_2(1-q))}{q}\right]I .
$$
For necessity suppose $H\le C I$. For $I\ge1/2$, the two nonnegative quantities $\log_2(s_T(0)/s_T(q))$ and $k+m_T$ have means at most $(C+1)I$ and $I$. With probability at least $1/2$ they are simultaneously at most $4(C+1)I$ and $4I$, respectively. Then $k+2m_T\le8I$ and $b_T(2m_T)\ge2^{-(4(C+1)+2)I}$. For $0<I<1/2$ the empty label has probability at least $1-q I>1/2$, and $P_\emptyset(|S'|=0)\ge1-I\ge2^{-2 I}$ by concavity of $\log_2(1-I)$ on $[0,1/2]$. Constants satisfy the test directly. This proves necessity with $\delta=1/2$ and $K=\max(8,4(C+1)+2)$.

At $q=1/2$ any proof of (5) would therefore give $C=3+2/\ln2+8K$. The bound is conditional. The normalization by $P_T$ and the distinction between the two conditional laws are essential to deciding whether the test has been met.


## 4. Counterexample to the conditional-mean estimate

Take $r\ge2$, $M=2^r$, $\delta=1/M$. Use $r$ address bits, $M$ data signs, and $r$ additional selector bits. Let $g$ be the data sign at the chosen address and $h$ be parity of all address and data bits. Let $J$ indicate the all-zero selector word and set
$$
                            f=(1-J)g+Jh .
$$
The two summands have disjoint Fourier supports since their numbers of data labels are one and $M$. The spectral law is therefore a mixture as follows.

* With probability $1-\delta$, draw a uniform data singleton and an independent uniform address subset, since every address indicator has coefficients of absolute value $1/M$. Independently choose the empty selector label with probability $1-\delta$ or each nonempty selector label with probability $\delta^2/(1-\delta)$.
* With probability $\delta$, take every address and data coordinate and an independent uniform selector subset.

By summing the selector contributions, each of the two branches contributes $r\delta/2$ to the total expected selector degree. Thus
$$
 \begin{aligned}
 I(f)&=(1-\delta)(1+r/2)+\delta(M+r)+r\delta,\\
 H(f)&=h_2(\delta)+(1-\delta)(2r+h_2(\delta)+\delta\log_2(M-1))+\delta r.
 \end{aligned}
$$
Both are of order $r$. The rare parity branch is inexpensive for the true entropy.

Now retain with $q=1/2$. With probability bounded below independently of large $r$ the thinned label $T$ contains exactly one data bit, no selector, and $r/8\le a\le r/2$ address bits. Indeed choose the first branch with empty selector and retain the singleton, of joint probability $(1-\delta)^2/2$. The address count then has law $\mathrm{Binomial}(r,1/4)$ and lies in the indicated interval with probability tending to one by Chebyshev. For every label of this form,
$$
   k=1+a,\quad s_T(0)=\delta+(1-\delta)\delta\,2^{-a},\quad
   P_T(\text{parity branch})\ge1/2,\quad d_T\ge(M-1)/2.
$$
Therefore
$$
 \sum_{T\ne\emptyset}\nu_{1/2}(T)k\log^+\left((1+d_T/k)/2\right)
                        =\Omega(r^2).
$$
In contrast, $b_T(2r+1)\ge2^{-a-2}$ for these same labels by counting the first branch. Its negative logarithm and the second term of the quantile cost together are $O(r)$ there. Equation (4) proves an $O(r)$ bound on the entire quantile cost. The construction disproves a proposed strengthening even for genuine signs. It does not disprove (5).

**What remains.** A successful proof using (5) needs a Boolean reason that some sufficiently large fraction of the retained labels have low-degree completions of substantial relative weight. The expected degree under unweighted containment can be dominated by completions of enormous size.
