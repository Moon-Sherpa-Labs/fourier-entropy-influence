# A reduction to exactly balanced signs near logarithmic total influence

This upper-bound reduction supplies no finite bound on the reduced class. Write $\ln$ for natural logarithms and use bits for all entropies. The proof includes the precision required to make the final signs exactly balanced.

## 1. Statement

For every nonconstant Boolean sign $f$ let $R=H(f)/I(f)$. For any fixed $\alpha>0$ there are exactly balanced signs $G$ in dimensions $N$ tending to infinity with
$$
 \boxed{\quad
 \frac{H(G)}{I(G)}\longrightarrow \frac{R+4\alpha}{1+\alpha},
 \qquad \max_{1\le i\le N}\left|\frac{N I_i(G)}{\ln N}
                                      -(1+1/\alpha)\right|\longrightarrow0 .
 \quad} \tag{1}
$$
In particular, the universal FEI bound is equivalent to the following restricted assertion.

> Every sequence of exactly balanced signs on $N_j\to\infty$ bits for which
> $\max_i |N_j I_i/\ln N_j-1|\to0$ has bounded $H/I$ along that sequence.

The bound in this assertion may depend on the sequence. Indeed if $C_*=\infty$, choose $f_j$ with $H/I\ge j^3$, apply (1) with $\alpha=j$ and take one sufficiently late output with both errors $<1/j$ and dimension larger than all previous ones. This gives an unbounded sequence satisfying the displayed hypothesis. The converse follows directly from FEI.

There is also a **quantitative transfer for a fixed window**. If every sufficiently large exactly balanced sign satisfying
$$
 (1-\epsilon)\ln N/N\le I_i\le(1+\epsilon)\ln N/N
 \quad\text{for all }i
$$
has ratio at most $B$, for a fixed $\epsilon>0$, then $C_*\le (1+\alpha)B-4\alpha$ for any $\alpha>1/\epsilon$ by (1). For example the target limit $2\ln N/N$ at every coordinate would give $C_*\le 2B-4$ given a bound $B$ valid in a fixed neighborhood of that limit. The argument does not establish any such $B$.

## 2. Indicator normalization

For a nonempty proper set $A$ in a $d$-bit cube write
$$
 \mu=\Pr(A),\quad b=\log_2(1/\mu),\quad
 \sigma_A(S)=\widehat{\mathbf1_A}(S)^2/\mu,\quad
 h=H(\sigma_A),\quad w_i=\sum_{S\ni i}\sigma_A(S),\quad w=\sum_i w_i .
$$
By Parseval $\sigma_A$ is a probability law with $\sigma_A(0)=\mu$. In particular $w>0$. The squared half-difference formula gives $\mu w_i=\Pr[\mathbf1_A(x)\ne\mathbf1_A(x+e_i)]/4$. Both $h$ and $w$ add under Cartesian products, as does $b$.

We first prove the following intermediate statement for **any** such $A$. Append at least one unused uniform coordinate and as many more as needed so that $d$ is a power of two and $d>3b$. This leaves $b,h,w$ unchanged. The parity of all bits of a uniformly sampled element of the enlarged set is now fair. It is invariant under permutations of the coordinates. There are exactly balanced signs on $N\to\infty$ bits with
$$
 \frac{H(G)}{I(G)}\to\frac{h+b}{w},\qquad
                 \frac{NI_i(G)}{\ln N}\to\frac{2w}{b}\quad\text{uniformly in }i .
 \tag{2}
$$
## 3. Rotation on independent blocks

Let $A_j$, $0\le j<d$, be all cyclic coordinate rotations of $A$. For $k$ independent $d$-bit input blocks use a selector $J$ taking values $0,\ldots,d-1$. Its $\log_2 d$ digits are majorities of disjoint groups of an odd number $r_k$ of block parities, with $r_k\to\infty$ and $s_k=r_k\log_2 d=o(k)$. For instance take the largest odd integer at most $\sqrt k$ for large $k$. The same selector definition is used for every rotation. Put
$$
                C_k=\bigcup_{j=0}^{d-1}\bigl(A_j^k\cap\{J=j\}\bigr).
$$
These events are disjoint. Under the uniform law on each $A_j^k$, the selected block parities are independent fair bits by the padding step. Thus $J$ is exactly uniform under each of those laws, and $\Pr(C_k)=a=\mu^k$.

We claim
$$
 H(\sigma_{C_k})/k\to h,\qquad
 \max_i|w_i(C_k)-w/d|\to0. \tag{3}
$$
Here $i$ runs over all $dk$ coordinates, including those used in the selector.

Normalize the summands to $U_j=a^{-1/2}\mathbf1_{A_j^k}\mathbf1_{\{J=j\}}$, with $\|U_j\|_2^2=1/d$. Distinct summands are orthogonal on the input side. The following argument avoids distinguishing equal and unequal spectra of rotations.

Write $x$ for all $k-s_k$ untouched blocks, $y$ for the $s_k$ selector blocks. Then $U_j=G_j(x)W_j(y)$ with $G_j$ the normalized indicator of $A_j^{k-s_k}$ and $W_j$ the normalized product on the selector blocks multiplied by $\mathbf1_{\{J=j\}}$. The $W_j$ have disjoint supports and squared norms $1/d$. On summing out **all** selector frequency labels $T$, Parseval gives the exact marginal on the untouched labels $S$,
$$
 \sum_T\left(\sum_j\widehat G_j(S)\widehat W_j(T)\right)^2
    =\frac1d\sum_j\sigma_{A_j}^{\otimes(k-s_k)}(S).
$$
By entropy concavity and the entropy of choosing one among $d$ modes, and since at most $ds_k$ bits of selector labels remain,
$$
        (k-s_k)h\le H(\sigma_{C_k})\le(k-s_k)h+\log_2 d+d s_k.
$$
This proves the first part of (3) and gives the exact one-block law for every untouched block, with no distinctness condition on the spectra.

For influence, in each individual summand we can remove the selected input block from the selector by setting its parity to zero **in the selector alone**. If the block was used, its majority can change only at a tie among $r_k-1$ fair bits under the conditional law on $A_j^k$. This has probability $O(1/\sqrt{r_k})$. Hence the change in the normalized summand is $o(1)$ in $\ell^2$, uniformly in the chosen block and mode. Make this modification simultaneously in every mode. It is the same modified selector for all of them.

For a chosen block $x$ and the remaining inputs $y$, the modified normalized indicator is
$$
                  \sum_j g_j(x)V_j(y),\qquad g_j=\mathbf1_{A_j}/\sqrt\mu.
$$
Here $V_j$ is the normalized product on the remaining blocks multiplied by the modified selector indicator. Thus $\|V_j\|_2^2=1/d+o(1)$ uniformly. The $V_j$ have disjoint input supports, regardless of whether the squared spectra of any two rotations coincide. Consequently the marginal at label $S$ of the chosen block equals
$$
 \sum_T\left(\sum_j\widehat g_j(S)\widehat V_j(T)\right)^2
 =\sum_j\sigma_{A_j}(S)\|V_j\|_2^2
$$
by Parseval on the remaining blocks. The original and modified normalized arrays are $o(1)$ apart in $\ell^2$ since the number $d$ of modes is fixed, so their squared Fourier measures are $o(1)$ apart in $\ell^1$ by Cauchy-Schwarz. The resulting one-block law tends uniformly to $d^{-1}\sum_j\sigma_{A_j}$. Every coordinate of this mixture has inclusion probability $w/d$. This proves (3).

There is also a direct error bound. For a used block let $\tau=\binom{r_k-1}{(r_k-1)/2}2^{1-r_k}$ and take $\tau=0$ otherwise. The original and modified selector digits differ with probability $\tau/2$ under each product law. Their joint law is the same under every rotation. Hence the modified cell has density exactly $a$, and the symmetric difference has mass at most $a\tau$ by summing the probabilities of change of each mode indicator under its product law. The edge formula bounds the change in $w_i$ by $\tau/2$. The modified weights $\|V_j\|_2^2$ have total variation distance at most $\tau/2$ from the uniform weights. Since $0\le w_i(A_j)\le1/2$ (the change probability is at most $2\mu$), the mixture changes by at most $\tau/4$. Together this gives $|w_i(C_k)-w/d|\le3\tau/4$.

For clarity, the entropy continuity estimate used here on $2^D$ atoms is
$$
 |H(p)-H(q)|\le h_2(\Delta)+D\Delta,\qquad \Delta=\|p-q\|_1/2 .
$$
Couple the common mass on the diagonal and the remaining masses arbitrarily. The variables disagree with probability $\Delta$. Conditioning on disagreement bounds each conditional entropy by the right side, giving the claim.

## 4. Tuning the event and making a balanced sign

The naive choice of a whole number of trials can leave bias of order $a$, which is comparable to an individual influence. We tune the cell size **before** changing the final sign.

Put
$$
 M=\left\lceil\frac{\ln(1/2)}{\ln(1-a)}\right\rceil,\qquad
 a_0=1-2^{-1/M},\qquad a'=2^{-dk}\lfloor2^{dk}a_0\rfloor .
$$
Then $M a\to\ln2$, $a_0\le a$ and $a-a_0=O(a^2)$ by the ceiling bound and the mean value theorem for $1-2^{-1/x}$ at $x\asymp1/a$. Take any subset $C'_k\subseteq C_k$ of mass $a'$. It exists and is nonempty for large $k$, since $a'/a\to1$. The two normalized indicators have squared distance $2-2\sqrt{a'/a}=o(1)$, so their spectral laws differ by $o(1)$ in $\ell^1$. Thus (3) persists for $C'_k$. Write $h'=H(\sigma_{C'_k})$, $w'_i=w_i(C'_k)$, $w'=\sum_i w'_i$. We have $h'/k\to h$, $w'/k\to w$.

Let $B$ be the complement of $C'_k$. Its normalized spectral law has mass $1-a'$ at zero, and away from zero the same conditional law as $\sigma_{C'_k}$ with total mass $a'$. Hence
$$
 H(\sigma_B)= h_2(a')+\frac{a'}{1-a'}(h'-h_2(a')),
 \qquad w_i(B)=\frac{a'}{1-a'}w'_i .
$$
Take $M$ independent copies and the sign $G_0=1-2\mathbf1_{B^M}$ in dimension $N=Mdk$. Put $u=(1-a')^M$. We have $u\to1/2$ and
$$
 |u-1/2|\le M2^{-dk}=O(2^{-(d-b)k})=o(a^2)
$$
because $d>3b$. Directly from the constant coefficient and the remaining conditional law,
$$
 \begin{split}
 I_i(G_0)&=4u\,\frac{a'}{1-a'}w'_i
       \quad\text{for the corresponding coordinate in each copy},\\
 H(G_0)&=h_2(4u(1-u))+4u\,[M H(\sigma_B)-h_2(u)] .
 \end{split}
$$
Since $\ln N/k\to b\ln2$, $M a'\to\ln2$ and $h_2(a')/(a'k)\to b$,
$$
 H(G_0)/k\to2\ln2\,(b+h),\quad
 I(G_0)/k\to2\ln2\, w,\quad
 N I_i(G_0)/\ln N\to 2w/b
$$
uniformly in $i$ for the last limit.

Finally flip the output on a fraction $\delta=|u-1/2|$ of all inputs, taken from the larger sign class. This is an integral number of inputs and makes $G$ exactly balanced. Each flip probability changes by at most $2\delta=o(a)$ and the total by at most $2N\delta=o(k)$. Parseval gives $\|\widehat G^{\,2}-\widehat G_0^{\,2}\|_1\le4\sqrt\delta=o(a)$, so the entropy change is $o(k)$ by continuity. This proves (2).

## 5. Encoding an arbitrary sign

Take the product of $l$ independent copies of $f$ and multiply by one more independent sign bit. Call this balanced sign $F$. Then $I(F)=lI(f)+1$ and $H(F)=lH(f)$. Form its graph $D=\{(x,z):(-1)^z=F(x)\}$. Its density is $1/2$, and every coordinate is fair conditional on $D$. From $\mathbf1_D=(1+(-1)^zF(x))/2$, its normalized spectral law is a half atom at zero and a half copy of $p_F$ marked by the last bit. Thus
$$
 b_D=1,\qquad h_D=1+lH(f)/2,\qquad w_D=(l I(f)+2)/2 .
$$
Take also the set of two opposite vertices $0^t,1^t$ on $t\ge2$ bits. Its normalized spectrum is uniform on the even subsets, so it has $b=h=t-1$, $w=t/2$, and fair input marginals. For $A$ the Cartesian product of the graph and this set,
$$
         b=t,\qquad h=t+lH(f)/2,\qquad w=(l I(f)+2+t)/2.
$$
Take $t=\max(2,\lceil\alpha l I(f)\rceil)$. Applying (2) first with $l,t$ fixed gives the targets $(4t+lH(f))/(l I(f)+2+t)$ and $1+(l I(f)+2)/t$. Let $l\to\infty$, choosing dimensions in the first limit sufficiently large for both errors to be below $1/l$ at each stage. This proves (1) with no simultaneous uniform convergence assumption.

**Remaining question.** Even with exact balance and the uniform asymptotic $I_i\sim\ln N/N$, the usual marginal entropy bound gives only $O((\ln N)^2)$ for $H$. A linear bound in $\ln N$ on this class would settle the original problem. The reduction does not justify exchanging that open step for a typical example with these influences.
