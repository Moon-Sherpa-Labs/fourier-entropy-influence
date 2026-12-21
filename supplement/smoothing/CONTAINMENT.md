# How much information can a random superset retain?

**A worst-case identity and a sharper implication.** The containment statistic in [SCALES](SCALES.md) can be as large as the full entropy of a retained label, after the known correction for the thinning coins. This remains so after optimizing the order in which the bits of the retained label are predicted. We give an explicit obstruction and improve the constant one would get from a successful low-degree test. We have no proof of that test.

## 1. A sharper thinning inequality

Fix $q\in(0,1)$. As before $S$ has law $p=\widehat f^{\,2}$ and $T$ comes from retaining each member of $S$ independently with probability $q$. Write
$$
 H_q=H(T),\quad \Phi_q=H_q+qI\log_2 q,\quad
 C_*=\sup_{f:I>0}H(f)/I(f).
$$
For every law $p$ we have
$$
                          qH(S)\le \Phi_q .                     \tag{1}
$$
In the chain rule for $H(T)$, condition on the previous $S$ bits as well. If the conditional probability of the next $S$ bit is $a$, the corresponding conditional entropy of the $T$ bit is $h_2(qa)$. The bound $h_2(qa)\ge q h_2(a)-qa\log_2 q$ follows from concavity of $-(1-u)\log_2(1-u)$ and its value zero at zero. Sum over the coordinates. In particular (2) of [THINNING](THINNING.md) implies
$$
                    H(f)\le 2R_q/q+\frac{2(1-q)}{q\ln 2} I .
 \tag{2}
$$
This removes the $\log_2(1/q)$ loss in the first comparison there.

For signs we also have
$$
 \Phi_q\le q C_* I+(1-q)\big(2/\ln2-\log_2(1-q)\big) I            \tag{3}
$$
if $C_*$ is finite. To see this draw an independent random mask $A$ retaining each index with probability $q$, and take $T=S\cap A$. Then $I(T;A)\le I(T;A\mid S)=h_2(q)I$, since $A$ is independent of $S$. Here $I(\cdot\,;\cdot)$ denotes mutual information. For a fixed $A$, average the Fourier laws of the signs obtained by fixing the input bits outside $A$ to a uniform word $x$. Their mean is exactly the law of $S\cap A$ by Parseval in $x$. The increase in entropy over the average of their entropies is at most $(2/\ln2)\sum_{i\notin A} I_i$. Indeed apply the logarithmic Sobolev inequality in §2 of THINNING to each coefficient as a function of $x$, then add. The squared coefficients of all these functions, before summing over the outside frequencies, are exactly the original $p_S$. The average influence of the restrictions is $\sum_{i\in A} I_i$. Apply the definition of $C_*$, average over $A$, and add the mask information. This gives (3).

## 2. Conditioning on containing the retained label

Given $T$, independently resample a completion $S'$ according to $P_T=p(\cdot\mid S'\supseteq T)$. Write $c(T)=s_T(0)=\Pr_p(S'\supseteq T)$ before conditioning, and $L=\mathbb E_T\log_2(1/c(T))$. Direct calculation gives
$$
 \Theta_q=\Phi_q-L,\qquad
 L= I(T;S')+D_{\rm KL}(\mathcal L(S')\Vert p).
 \tag{4}
$$
The second equality follows by expanding the mean of $D_{\rm KL}(P_T\Vert p)$ in bits, first using the constant likelihood ratio on its support and then inserting the marginal of $S'$. These identities hold for arbitrary $p$. In particular the information about $T$ supplied by $S'$ is at most $L$.

Consider a predictor choosing the next coordinate in any order using previous answers about membership in $T$. Before predicting $T_i$ it may also see whether $i\in S'$. It can use all previously seen data. Its cost is expected logarithmic loss in bits. The same argument applies if the order is fixed, or if it may see all of $S'$ from the start. Let $J$ be the infimum of the expected total cost in any such model. Then
$$
                        H_q-L\le H(T\mid S')\le J\le H_q.      \tag{5}
$$
For a fixed $S'$ any prediction tree assigns probabilities to leaves indexed by $T$ summing to one, by multiplying branch probabilities. Nonnegativity of relative entropy bounds the cost below by $H(T\mid S')$. Independent private coins can be fixed before applying this argument. Ignoring $S'$ and using the true conditional probabilities in a fixed order costs $H_q$. A full look at $S'$ allows equality with the middle entropy. Here prediction is required for every coordinate, with each coordinate predicted once.

## 3. A rare added parity makes the inequalities tight in the supremum

For every fixed $q$,
$$
 \boxed{\quad
 \sup_f\frac{\Theta_q}{I}=\sup_f\frac{\Phi_q}{I},\qquad
 \sup_f\frac{H(T\mid S')}{I}=\sup_f\frac{J}{I}=\sup_f\frac{H_q}{I}.
 \quad}                                                         \tag{6}
$$
All suprema here and below use nonconstant signs and allow infinity. In particular the first optimum is between $q C_*$ and $q C_*+(1-q)(2/\ln2-\log_2(1-q))$, by (1) and (3).

Start with any nonconstant $n$-bit sign $f$ and its $m$-fold product $F_m$. Add a new input bit $z$ and $r=\lceil 3\log_2(m+1)\rceil$ selector bits. Put $\delta=2^{-r}$ and let $B$ indicate the all-zero selector word. On the $mn$ original bits and $z$ let $P$ be parity of **all** these bits. Define
$$
                         G_m=(1-B)F_m+B P .
$$
The two summands have disjoint Fourier supports because only the second uses $z$. The law on the original bits and $z$ is the mixture of the original product law with $z$ absent, of weight $1-\delta$, and the full label, of weight $\delta$. The full label on the entire enlarged cube, selectors included, has probability $\delta^2$. Consequently
$$
 L(G_m)\le 2r,\qquad
 I(G_m)=(1-\delta)m I(f)+\delta(mn+1)+r\delta .
$$
Each summand contributes $r\delta/2$ to the selector energy. The entropy $H_q(G_m)$ is at least $(1-\delta)mH_q(f)$ by dropping selectors and conditioning on the branch. It is at most that quantity plus $h_2(\delta)+\delta(mn+1)+r$ by revealing the branch and counting the remaining bits. Thus $H_q(G_m)/m\to H_q(f)$, $I(G_m)/m\to I(f)$ and $L(G_m)/m\to0$. Equations (4) and (5) prove all the reverse inequalities in (6). The other directions follow from $L\ge0$ and (5).

One can even require exact balance on the left by multiplying $G_m$ by one more independent sign bit. This adds one to influence, $h_2(q)$ to $H_q$ and zero to $L$. The full-label probability remains $\delta^2$. For each fixed $f$ the fraction of entries changed by the parity switch before balancing is only $\delta/2$, since $z$ was unused.

**Meaning of the obstruction.** The probability of *every* containment event is bounded below by a common inverse polynomial after an arbitrarily small change to many copies. A strategy that tries to remove a fixed fraction of $H_q$ solely by revealing a fresh completion must account for this loss. Nothing in (6) forces the common optimal ratios to be unbounded.

## 4. A better implication of the low-degree condition

Allow the two parameters in (5) of SCALES to differ. Suppose there are fixed $A,B_0<\infty$ and $\eta>0$ such that every sign satisfies
$$
       \Pr_{T\sim\nu_q}\{P_T(|S'|\le A I)\ge 2^{-B_0 I}\}\ge\eta.
 \tag{7}
$$
Necessarily $A\ge q$ by the law of large numbers on products, since $|T|\le |S'|$ for any completion. In fact
$$
 \boxed{\quad \sup_f H_q(f)/I(f)\le B_0+A h_2(q/A),\qquad
 C_*\le \frac{B_0+A h_2(q/A)}q+\log_2 q .\quad}                  \tag{8}
$$
At $q=1/2$ and $A=B_0=K$ this gives $C_*\le 2K+2K h_2(1/(2K))-1\le4K-1$. This improves the initial implication in §3 of SCALES.

Apply (7) to $G_m$ and write $I_m=I(G_m)$. For every successful $T$ the unconditional weight of its completions of size at most $A I_m$ is at least $2^{-B_0 I_m-2r}$. At each size $k$ the sum of these unconditional weights over all $k$-sets is at most $\binom{\lfloor A I_m\rfloor}{k}$ by counting subsets of each completion. A binomial coefficient is zero if the lower index exceeds the upper index. Thus the number of successful labels at size $k$ is at most
$$
                   2^{B_0 I_m+2r}\binom{\lfloor A I_m\rfloor}{k}.
$$
With probability $1-o(1)$, the draw comes from the first branch with no selector label, since that event has probability $(1-\delta)^2$. Conditional on this event the retained label has the product law $\nu_q(f)^{\otimes m}$ on the original bits. Hence the product law gives probability at least $\eta-o(1)$ to the successful labels on those bits. Under that law $k=m q I(f)+o(m)$ and the negative log probability is $mH_q(f)+o(m)$ on sets of probability tending to one, by concentration of independent bounded summands at fixed $f$. For example both widths can be taken to be $m^{2/3}$.

The number of successful labels in those windows must therefore be at least $(\eta-o(1))2^{mH_q(f)-o(m)}$. The upper count summed over those $k$ is at most $2^{m I(f)(B_0+A h_2(q/A))+o(m)}$, by the usual binomial entropy bound and continuity, also at $A=q$. This proves the first inequality of (8). Use (1) for the second. Constants cause no division in (7) and were excluded from the ratios.

The condition (7) is still unproved. The construction shows how a successful universal proof of a condition stated in terms of **relative** completion weights would also control the number of probable labels in the original problem.


## 5. Exact maximality, small edits, and balance

**The switch in §3 fails exact maximality.** The disjoint support calculation gives
$$
 H(G_m)=(1-\delta)mH(f)+h_2(\delta)
      +(1-\delta)\big(h_2(\delta)+\delta\log_2(2^r-1)\big)+\delta r.
$$
Indeed the selector on the first branch has probability $1-\delta$ of being empty, and otherwise is uniform on the nonempty subsets. On the second branch it is uniform on all subsets. The entropy added to the first term is $O(\delta r)$, whereas the influence added to $(1-\delta)m I(f)$ is at least $\delta mn$. Thus for $H(f)>0$ this ratio is strictly below the ratio of $F_m$ for all sufficiently large $m$. The two signs may be compared in the same dimension by padding $F_m$. If $H(f)=0$ the switched ratio tends to zero, also excluding maximality since the sign flipping one vertex of a square has ratio two. One more independent sign to enforce balance leaves entropy unchanged and increases influence. This computation strengthens the restriction from the [affine switch inequality](../activation/PARTITIONS.md) for this example.

**The small loss $L$ can also be imposed without any selector.** Let $f$ be exactly balanced in dimension $N$ and let $\chi$ be parity of all its bits. For sufficiently large $N$ there is an exactly balanced sign $g$ in the same dimension satisfying
$$
 \Pr(f\ne g)\le N^{-4},\quad |\widehat g([N])|\ge N^{-4},\quad
                 L(g)\le8\log_2 N .                             \tag{9}
$$
If the coefficient is already large enough use $f$. Otherwise orient parity by a constant sign to have correlation $a\ge0$ with $f$. Both signs are balanced, hence each of the two disagreement types has fraction $(1-a)/4$. Change one point of each type to agree with the oriented parity and repeat until the coefficient reaches the threshold. This keeps balance and gains $4/2^N$ per pair. The number of changes as a fraction is at most $N^{-4}/2+2/2^N\le N^{-4}$ eventually. Every containment event then has weight at least $N^{-8}$, proving (9).

Each influence changes by at most $2N^{-4}$ since one of the two endpoints must change. Total variation of the spectral laws is at most $\|f-g\|_2\le2N^{-2}$ by Cauchy-Schwarz applied to the difference of squares. Thinning cannot increase this distance. Hence both $H$ and $H_q$ change by $o(1)$, using $h_2(2N^{-2})+2/N$ as an upper bound by coupling. On the equal part of a maximal coupling there is no conditional uncertainty, and on the remainder there are at most $2^N$ choices.

Consequently, **if FEI fails**, the [balanced regular reduction](../vector/REGULAR.md) and (9) together give a sequence of exactly balanced signs with
$$
 \max_i |N I_i/\ln N-1|\to0,\qquad H/I\to\infty,\qquad
 \frac{\Theta_q}{H_q}\to1,\quad \frac{H(T\mid S')}{H_q}\to1
$$
for every fixed $0<q<1$. Indeed $I\sim\ln N$, $H_q\ge qH$ and $L=O(\log N)$. The same sequence works for all these fixed $q$. No extra bits are involved. This conclusion is conditional on a divergent sequence and supplies no such sequence by itself.

Even without assuming divergence, a near-maximality issue persists. Pick any nonconstant sign $f$ of positive entropy, repeat it $m$ times and multiply by a fresh sign bit to ensure balance. Apply (9) to this result. The ratios tend to $H(f)/I(f)$ and the corresponding $\Theta_q/I$ tend to $\Phi_q(f)/I(f)$ because $L=O(\log m)$. This is an alternative proof of the first identity in (6), with the additional feature that every edit preserves balance in a fixed dimension. It does not require any estimate of the entropy loss on taking a branch.

**Remaining distinction.** Near extremality and uniform small influences alone offer no guaranteed improvement in (6) by this method. A proof specialized to signs attaining the exact maximum up to their own dimension can exploit inequalities that an arbitrarily small perturbation might destroy. The switch calculation eliminates one artificial obstruction in that class. It does not exclude other reasons for a high containment cost.
