# Degree moments from faces with a nonzero derivative

We strengthen [the degree limit](GEOMETRIC.md) for a choice of the symmetric signs. In particular this supplies the fifth moment needed in [the incidence argument](INCIDENCE.md). No bound on the entropy of the seed is assumed.

Let $L=\ln N$, $G$ be the projective group, $M=2|G|$ and $R=13$ as in [SELECTOR](SELECTOR.md). Use fixed $f,z$ and $m=\lfloor zL/I(f)\rfloor$ as in [TRIPLES](TRIPLES.md). Choose a template of distinct positions with
$$
       H_0=\lceil100(\log_2 N)^2\rceil
$$
word positions followed by $mn$ data positions. Require overlap at most $R$ between full templates of distinct images. The random-set proof works since $b=H_0+mn$ satisfies $b^8/N\to0$. On a tie of the largest full word use the same majority fallback. Denote this extended sign by $B$. Truncating each word to $\lceil14\log_2 N\rceil$ positions while leaving the data fixed gives the earlier construction. They differ with probability $O(N^{-8})$ by SELECTOR (2). The difference in influence is at most twice $N$ times this probability by comparing endpoint flips. The total variation of the squared spectra is at most the $L^2$ distance of the signs by Cauchy–Schwarz, hence $O(N^{-4})$. Their entropy difference is $o(1)$, since laws at distance $u$ on $2^N$ labels can be coupled to disagree with probability $u$ by matching their common masses. Given one label, recording disagreement and then the other label if needed costs at most $h(u)+uN\ln2$, with $h$ binary entropy in nats. Thus the law and means of [SPECTRUM](SPECTRUM.md) transfer. For the surprise assertion on individual labels, under either law the mass where the other probability is less than half its value or more than twice its value is $O(u)$, by summing absolute differences. This handles zero masses also.

With $P_S=\widehat B(S)^2$ and $d=|S|$, the following holds with a numerical $C_0$ for all sufficiently large $N$ for each fixed seed and $z$:
$$
 \boxed{\displaystyle W_l=\sum_S P_S\binom dl\le [C_0(L+mn)]^l
                        \qquad(1\le l\le L/100).}                   \tag{1}
$$
For every fixed integer $r\ge1$ this implies
$$
   \mathbb E(d/L)^r\longrightarrow
       \sum_{j\ge1}2^{-j}(z+aj/2)^r,\qquad a=3/\ln2.               \tag{2}
$$
Indeed expand $d^{r+1}$ into falling factorials and apply (1) for orders through $r+1$. This gives uniform integrability of $(d/L)^r$ at fixed seed since $mn/L$ is bounded. Truncation and GEOMETRIC prove (2). The limiting moments are independent of $n/I(f)$ even though (1) is not.

## 1. An avoidance estimate from independent bits

Use all-positive prefixes of length $k$ in just the positive orientation. Write $A_g$ for these increasing events and take any deterministic subcollection $G'$. With $\mu=|G|2^{-k}$,
$$
 \Pr(\text{none in }G')\le
    \exp\{-|G'|2^{-k}+O(2^R\mu^2 k^2/N)\}.                         \tag{3}
$$
To verify this, order the subcollection. At position $i$ let $V$ be avoidance of the earlier events whose prefixes do not meet this one, and $U$ avoidance of the other earlier events. By independence $\Pr(A_i\mid V)=\Pr(A_i)$. Dropping the factor $\Pr(U\mid V)\le1$ from the denominator and using a union bound in the numerator gives
$$
  \Pr(A_i\mid V,U)\ \ge\
     \Pr(A_i)-\sum_{j<i:\ {\rm meets}\ i}\Pr(A_i\cap A_j\mid V)
     \ \ge\ \Pr(A_i)-\sum_{j<i:\ {\rm meets}\ i}\Pr(A_i\cap A_j).
$$
The last step holds because the intersection is increasing and $V$ is decreasing. On independent bits their covariance is nonpositive by induction, conditioning on the last bit and using the opposite monotonicity of the two conditional means on that bit. Avoidance has positive probability for $k\ge1$ by taking all bits negative. Multiply the conditional avoidance probabilities and use $1-x\le e^{-x}$. At most $|G|^2 k^2/N$ ordered pairs meet by transitivity. For distinct images a joint probability is at most $2^{R-2k}$. This proves (3). We did not apply this monotonicity to a mixture of both orientations.

Set
$$
 k_-=\lfloor\log_2(|G|/(30L^2))\rfloor,\qquad
 k_+=\lfloor\log_2 M\rfloor,\qquad h_0=\lceil50\log_2 N\rceil .
$$
Throughout $k_-\le k\le k_+$ we have $\lambda=M2^{-k}\in[1,120L^2]$ and the error in (3) is $o(1)$ uniformly, including at length $k+1$. If at most $l+2$ specified full templates are forbidden and we only keep images disjoint from all of them, at most a fraction $(l+2)b^2/N=o(1)$ is lost by transitivity. Thus at length $k+1$ the probability of no retained positive-orientation prefix is bounded by $C e^{-\lambda/5}$, since the full expected count there is $\lambda/4$. This estimate uses only bits outside all forbidden templates and is independent of any conditions imposed on their bits. For $k=k_+$ we can replace the probability by one and retain this upper bound with a larger $C$, since $\lambda<2$.

## 2. A face must have a cover

For $|T|=l$ let $\partial_T B$ be the average over the $T$ face against $\chi_T$, leaving the other inputs fixed. Orthogonality gives
$$
               W_l=\sum_{|T|=l}\mathbb E |\partial_T B|^2 .
$$
The absolute derivative is at most one. A face is bad if any of its $2^l$ completions has no positive-orientation prefix of length $k_-$ or has any full word tie. By (3), SELECTOR (2) and the union bound the total cost of bad faces in this sum is at most
$$
        \binom Nl 2^l [e^{-30L^2+o(1)}+M^2 2^{R-H_0}]=o(1)
$$
uniformly over the stated range of $l$. The argument for good faces requires no unjustified independence after selection.

On a good face let $k$ be the **largest** value up to $k_+$ for which every completion has some all-positive signed prefix of that length. Then $k\ge k_-$. Let $h$ be the **smallest** value from $h_0$ to $H_0$ such that no two signed words tie through $h$ at any completion. Both values exist and $h>k$. Each winner uses one of the indices with all-positive prefix of length $k$ at some completion. Call these indices possible. For each possible index its prefix constraints hold off $T$. Every completion's value can be computed by comparing just these indices through $h$ positions and using their data. If a coordinate in $T$ is absent from the union of these shortened templates, the function on the face is independent of that coordinate and $\partial_T B=0$.

Consequently a nonzero derivative has a cover by $1\le p\le l$ distinct possible indices, by choosing a witness for each member of $T$. They have distinct group images because $k_->l$ and opposite orientations cannot both have their prefix positive off $T$. For a specified unordered cover the number of choices for $T$ is at most $\binom{p(h+mn)}l$. For its $p$ prefix supports write $v=pk-|\bigcup {\rm prefixes}|$. Their constraints off a fixed $T$ cost probability at most $2^{-pk+v+l}$. Conflicting signs give probability zero. The loss from deleting $T$ is at most $l$ distinct positions, regardless of multiplicities.

## 3. Summing over covers, prefix scales and word lengths

The overlap loss has the uniform bound
$$
      \sum_{\text{unordered signed covers of size }p}2^v
                           \le 2 M^p/p!,                          \tag{4}
$$
where the sum may include all choices with distinct images. Expose ordered indices successively. For each fixed partial tuple, the fraction of all next choices that meet any earlier prefix is at most $p k^2/N$. For allowed next choices the increment of $v$ is at most $Rp$. Choices repeating a group image are discarded. Thus the sum for ordered choices divided by $M^p$ is at most $(1+p k^2 2^{Rp}/N)^p=1+o(1)$ uniformly since $p\le L/100$. Divide by $p!$. Using $2^{R\binom p2}$ on all tuples would give an inadequate bound at growing orders.

When $k<k_+$ at least one completion lacks a signed candidate through $k+1$. In particular no positive-orientation candidate through $k+1$ is present on the images disjoint from the specified cover. These do not touch $T$. If we additionally specify two images to witness a tie below, exclude them too. For any such fixed choices the independent avoidance factor is at most $Ce^{-\lambda/5}$ from §1. No enumeration of completions is needed for this factor.

When $h>h_0$ there must in addition be a pair of distinct images with tied signed prefixes of length $h-1$ at some completion. For each of at most $M^2$ choices condition first on the off-face cover prefix constraints and reveal the first of the two words off $T$. The second has at least
$$
                   h-1-l-R-k-pR
$$
fresh positions off $T$. Indeed it may itself be a cover image, costing $k$ bits, it meets other cover images in at most $pR$ positions, and meets the first word in at most $R$. Some fresh positions might correspond to positions of the first word on $T$. To avoid any such issue, use a union bound over the $2^l$ assignments on $T$ and for each assignment require all the fresh bits to agree. This gives an additional factor at most
$$
               M^2 2^{1+2l+R+k+pR-h}\le 2^{-h/2}
$$
for large $N$, since $k\le\log_2 M$, $M\le 2N^3$, $R=13$ and $h\ge50\log_2 N$. Opposite orientations of the same image cannot tie. A union bound over tie pairs is compatible with the avoidance factor because that factor was estimated separately outside each fixed collection of templates.

Combining the estimates, apart from the bad-face term, $W_l$ is bounded by
$$
 C 2^l\sum_{p=1}^l \sum_{k=k_-}^{k_+}
      \frac{\lambda^p e^{-\lambda/5}}{p!}
    \sum_{h=h_0}^{H_0} c_h\binom{p(h+mn)}l,\quad
    c_{h_0}=1,\quad c_h=2^{-h/2}\ (h>h_0).
$$
The $k$ sum is at most a constant times $10^p$ by keeping $e^{-\lambda/10}$ for the dyadic sum and using $(\lambda/10)^p/p!\le e^{\lambda/10}$. In the $h$ sum use $\binom{p(h+mn)}l\le[e(h+mn)]^l$ and $(h+mn)^l\le(h_0+mn)^l e^{(h-h_0)l/h_0}$. The geometric tail is bounded since $l/h_0\le1/100$. This proves (1). The estimate counts all potentially nonzero derivatives, even if many cancel exactly.
