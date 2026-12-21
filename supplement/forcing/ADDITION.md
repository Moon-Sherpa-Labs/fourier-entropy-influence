# The exact additive price of an ambient dimension budget

Let $C$ denote the unknown all-cube supremum of $H/I$ for Boolean signs in nats. Fix any real $\tau>0$. For $d\ge2$ let $Y_d(\tau)$ be the **supremum over all integers $n\ge d$** and all connected $(n-d)$-regular spanning subgraphs $B$ of the $n$-cube subject to the following conditions.
$$
 0<\beta=\lambda_2\le1/12,\qquad
 \lambda_3\ge1/6,\qquad \frac{\beta\ln n}{2d}\le\tau .              \tag{1}
$$
Use the counting Laplacian, unit probability norm and mean-zero second eigenvector $v$. Require that **some** Boolean sign $g$ on that cube satisfies
$$
            \|(\mathrm{Id}+\mathcal N)(v-g)\|_2\le1/d,\qquad
                             \mathcal N=L_{\square}/2 .          \tag{2}
$$
The objective is $H(\widehat v^2)/d$. Use zero in an empty class.

**Theorem for review.** In the extended reals,
$$
                  \boxed{\displaystyle
                      \lim_{d\to\infty}Y_d(\tau)= C+\tau .}        \tag{3}
$$
The equality persists when $\beta\le1/12$ is further restricted to $\beta\le d^{-10}$ eventually. The graph norm in (2) is part of the claim. No sup-norm constraint on the unit eigenvector is used. This is a different test from the earlier bounded amplitude and graph cutoffs. It shows a nonzero price can persist even at very small positive eigenvalues when the ambient dimension grows sufficiently fast.

**Upper bound.** For finite $C$, [TRANSFER (2)](TRANSFER.md) yields
$$
    Y_d(\tau)\le C(1+O(1/d))+(1+d^{-1/2})\tau+O(d^{-1/2})
$$
since $\beta\ln(2/\beta)$ is bounded. This is uniform over $n$, the graph and the witnesses in (2). For $C=\infty$ the lower bound alone suffices.

## 1. Refining the marker construction

Use $D,T,t,p,K_h,\beta_h,w_h$ from [LOGARITHM §§2–3](LOGARITHM.md) on $m$ marker bits. Now take
$$
 k=\lceil10\ln d\rceil,\quad h=k^2,\qquad
  \exp(\exp(2.05 k))\le m\le\exp(\exp(2.15 k)),                 \tag{4}
$$
with $m$ even. Let $w=w_h$ and $b_m=\beta_h$. The estimates (3) of LOGARITHM hold uniformly here, since their proof only needs $m$ large compared with fixed powers of $k$. Moreover
$$
         p=\exp[-2k+o(k)],\qquad b_m=\exp[-2k+o(k)]
                                         =d^{-20+o(1)}.          \tag{5}
$$
For the refined lower bound on $p$, write the central-to-tail product of successive probabilities through $t+W$ steps, with $W=\lfloor\sqrt{m/k}/4\rfloor$. At step $0\le u<t+W$ the log ratio is
$$
       \ln(1-2u/m)-\ln(1+2(u+1)/m)
          =-(4u+2)/m+O((u+1)^2/m^2)
$$
by integrating the derivative of the logarithm on $[-1/2,1/2]$. Its sum is $-2(t+W)^2/m+O((t+W)^3/m^2)=-2k+O(1)$. Use the central lower bound and $W$ terms as in LOGARITHM. This proves (5) by the upper tail estimate and (3) there.

For this fixed value $h=k^2$ one has
$$
         I_w=\tfrac12\langle w,L_m w\rangle=(1-o(1)) b_m/2       \tag{6}
$$
uniformly over (4). Here is a proof avoiding a choice of $h$ depending on $m$. Write $w_j$ for its value at weight $j$, $P_j=2^{-m}\binom mj$. Sum the eigenvalue equation up to level $j$ to obtain the exact identity
$$
 P_j(m-j)(w_j-w_{j+1})
            =\sum_{i=0}^j (b_m-2h\mathbf1_{i\ge T})P_i w_i
                       \qquad(0\le j<m).
$$
Internal edges cancel. The right side increases up to the cap and decreases to zero when extended to $j=m$, since $0<b_m<2h$ and $w_i>0$. It lies between zero and $b_m$ using $\mathbb E w\le1$. In particular $w$ is nonincreasing and $w_T\le\sqrt2$.

For $T\le j\le T+W$ we have $P_j\ge c\,p\sqrt{k/m}$ for an absolute $c>0$. Indeed the decreasing forward ratios give $p\le P_T/(1-P_{T+1}/P_T)$ and $1-P_{T+1}/P_T\ge c'\sqrt{k/m}$. The first $W$ ratios beyond $T$ have product at least $e^{-4}$ as in LOGARITHM. Thus each drop in that band is $O(\sqrt{k/m})$ by the identity and $b_m=O(kp)$. If $w_T\ge\epsilon>0$ along a subsequence, then at least $c_\epsilon W$ of these successive weights have $w_j\ge\epsilon/2$. That would give $\mathbb E \mathbf1_D w\ge c_\epsilon' p$. But $2h\mathbb E\mathbf1_D w=b_m\mathbb E w=O(kp)$ by summing the full equation. Thus $w_T=o(1)$ uniformly, and $h\mathbb E\mathbf1_D w^2\le w_T b_m/2=o(b_m)$. This proves (6).

## 2. Placing the budget for every sufficiently large d

Fix a nonconstant seed $f$ on $r$ bits with entropy $H_0$ and influence $I_0>0$. Put
$$
    j=\left\lfloor\frac{d-h-1-d^{3/4}}{I_0}\right\rfloor,\qquad
    P=\chi_{[h]}\prod_{i=1}^j f_i,\qquad
    n_0=1+2(h+rj+d)=O_f(d).
$$
Use independent inputs, two copies, $d$ dummy sites per copy and a selector $F=P_t$ as in [SWITCH](SWITCH.md). The parity uses the $h$ new sites in the corresponding copy. Set $n=m+n_0$.

There is an even $m$ in (4) for which
$$
       \frac{b_m\ln(m+n_0)}{2d}=\tau-1/d-o(1/d),
       \qquad \frac{b_m\ln(m+n_0)}{2d}\le\tau-1/d.               \tag{7}
$$
At the smallest and largest even endpoints the expression tends to zero and infinity, respectively, by (5) and $\ln d=k/10+O(1)$. To bound upward steps use $w$ on $m+2$ inputs ignoring the two new ones, with $k,h$ fixed. A new cap point from outside the old cap must have old weight $T-2$ or $T-1$ since the threshold cannot decrease. Both values of $w$ are bounded by $\sqrt2$ eventually by monotonicity and the unit norm. Each layer probability is $O(1/\sqrt m)$ since the central probability at $m=2l$ is at most $1/\sqrt{l+1}$ by induction using the ratio $(2l+1)/(2l+2)$. Hence
$$
                  b_{m+2}\le b_m+O(h/\sqrt m).
$$
Even after multiplication by $\ln(m+n_0)$ the upward error tends to zero uniformly, and the change of this logarithm is at most $2/(m+n_0)$. Use the step immediately before the first crossing of $\tau-1/d$. No monotonicity of the eigenvalue in dimension was assumed. This is an existence argument. No large graph search is involved.

## 3. Inserting the seed without losing graph-norm accuracy

Use the common-marker construction from LOGARITHM, retaining all active parity flips on $D$. As in SWITCH delete other changing edges only when **both** sensitivities are at most $d$. Complete to $d$ deleted directions at each vertex with active dummies. All marker flips remain. The gap $\lambda_3\ge1/6$ and connectivity follow as before, including on the auxiliary graph $B_0$ obtained by temporarily dropping the extra retained changes outside the designated parity flips. The unit vector $V=F w$ is exactly its second eigenvector at $b_m$. For the full $B$, let $e_x$ count extra incidences. Each is on a payload or selector direction, never a marker, so
$$
 \max_x e_x\le n_0,\qquad
 \mathbb E[e_x\mid y]\le\Delta=
  2(h+1+rj)\exp[-2d^{3/2}/(jr^2)]
$$
for **every** marker word $y$ by the same endpoint charging and fixed-seed sum estimate as in [PROFILE §3](PROFILE.md). The omitted count uses just the active data and the selector at an input. The margin is $d^{3/4}$. Consequently
$$
         \|(L_B-b_m)V\|_2^2\le4n_0\Delta\mathbb E w^2=4n_0\Delta .
$$
This estimate does not use the giant ambient dimension. By the mean-zero spectral decomposition as in [FIXED §4](FIXED.md), $\beta-b_m\ge0$ by energy monotonicity and $|\beta-b_m|+\|v-V\|_2=O(\sqrt{n_0\Delta})$ for the correct orientation. Each error beats every inverse power of $d$ for the fixed seed. Since $\ln n=d^{O(1)}$ by (4), (7) gives (1) eventually with $\beta\ln n/(2d)\to\tau$. Also $\beta\le d^{-10}$ eventually.

For every fixed $K>0$,
$$
        \|\mathcal N(v-V)\|_2
           \le d\|v-V\|_2+\tfrac12\|L_B(v-V)\|_2=o_f(d^{-K})
$$
by the degree bound on the missing operator and the same residual estimate. The full Laplacian on $F(w-1)$ splits across the two sets of variables. Since $\|w-1\|_2^2\le b_m$ by the marker Poincaré inequality and positive mean, and $\|L_m w\|_2^2\le b_m^2+2hb_m$,
$$
    \|(\mathrm{Id}+\mathcal N)(V-F)\|_2
           \le(1+n_0)\sqrt{b_m}+\tfrac12\sqrt{b_m^2+2h b_m}
           =o_f(1/d).
$$
Thus $g=F$ is a witness to (2). This does not claim that the pointwise sign of $v$ passes the same test.

## 4. Keeping both entropy terms

By simplicity $v$ is invariant under marker permutations. Indeed those permutations preserve $B$ and fix $V$, which has nonzero inner product with $v$. Write a squared Walsh label as $(X,Y)$ on the $n_0$ payload and $m$ marker sites. The marginal on $X$ is within $\|v-V\|_2$ in total variation of the law of $F$. Therefore $H(X)=H(F)+o_f(1)=jH_0+\ln4+o_f(1)$ by the coupling estimate **on this marginal only**. Given $X$ and $|Y|$, the marker label is uniform by symmetry.

The marker multiplier $\mathcal N_m=L_m/2$ is dominated by $\mathcal N$ in the common Walsh basis, including for squared norms. Hence $J=\mathbb E|Y|=I_w+o_f(d^{-K})$ for every fixed $K$, by applying the graph-norm estimate on $v-V$ to the difference of the two Rayleigh quotients. Also $\mathbb E|Y|^2\le(d+\beta/2)^2$. Using (5)–(7) and size-biased Jensen as in LOGARITHM,
$$
 \begin{aligned}
 H(\widehat v^2)&\ge H(X)+\mathbb E\ln\binom m{|Y|}\\
      &\ge jH_0+\ln4+o_f(1)+J\ln\frac{mJ}{(d+\beta/2)^2}\\
      &\ge jH_0+(\tau-o_f(1))d .
 \end{aligned}
$$
Here $J\sim\beta/2$, $\ln m\sim\ln n$ and $|\ln J|+\ln d=o(\ln m)$. Dividing by $d$, taking the lower limit for this fixed seed and then taking the supremum proves (3) including $C=\infty$. In fact TRANSFER applied to $F$ gives convergence to $H_0/I_0+\tau$ for the particular constructed sequence even without assuming finiteness of $C$.

## 5. Orders at the new boundary

For this test,
$$
        \lim_{\tau\downarrow0}\lim_{d\to\infty}Y_d(\tau)=C .
$$
At $\tau=0$ the connected class is empty since $\beta>0$ and $\ln n>0$. At any fixed pair $(d,n)$ there are finitely many graphs and each connected candidate has positive $\beta$, so sending the tolerance to zero first at fixed $(d,n)$ also empties the class. At fixed $d$ with the **supremum over $n$ still inside** the tolerance limit, a separate argument is necessary. [REPAIR §5](REPAIR.md) proves that the resulting limit as $d$ grows is the maximum-sensitivity constant $C_0$. The older bounded cutoff problems, including their nonempty zero endpoints, have [different definitions and limits](../leveled/LIMITS.md).
