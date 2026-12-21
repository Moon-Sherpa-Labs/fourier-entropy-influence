# Why a fixed power of the spectral probabilities is too expensive

Consider the regular graphs of [REGULAR](REGULAR.md), without a sign restriction except as explicitly specified. A natural sufficient estimate for the entropy would use constants $0<\alpha<1$ and $a\ge0$ and bound
$$
               \ln\sum_s p_s^\alpha e^{-a|s|}\le K d .
$$
Indeed Jensen gives $(1-\alpha)H(p)\le a I+\ln\sum_s p_s^\alpha e^{-a|s|}$. The proposed bound fails for **every** such pair of constants, even if only the single level $|s|=d$ enters the sum. The signs below are balanced, all their changing edges are in $A$, and $I_A/d\to1$ within the optional window of REGULAR. Their ordinary entropy ratios stay bounded. The argument concerns the fixed-power method only.

## 1. A family with many coefficients at the maximum sensitivity

Take $t\ge2$, $k=t^2$, $b=2t-1$. On $k$ inputs arranged in $t$ rows of length $t$, let $u$ be $-1$ when some row consists entirely of ones, $+1$ otherwise. It has maximum sensitivity exactly $t$. When there is no complete row, only a row missing one entry can become complete, with one possible flip per row. With exactly one complete row only its $t$ positions matter. With multiple complete rows a single flip cannot remove the event. The coefficient on all $k$ sites has magnitude $2^{1-k}$ by expanding $2\prod_{\rm rows}(1-\mathbf1_{\rm complete})-1$.

Replace each site by an independent odd majority on $b$ bits, with either consistent choice of output-to-bit conversion. Call the result $G$. Its maximum sensitivity is $k$, since each sensitive outer site contributes at most $t$ inner changes, and either majority outcome can be attained at a configuration with $t$ pivotal sites. In particular it can reach $k$ at an outer configuration of sensitivity $t$. Each majority is balanced, with every singleton coefficient of magnitude
$$
                       u_t=4^{1-t}\binom{2t-2}{t-1}.
$$
This is the probability the other bits tie. Every label taking **one** site of each of the $k$ blocks has squared coefficient
$$
                    4^{1-k} u_t^{2k}.
$$
In the composition only the full outer label can contribute. There are $b^k$ distinct such labels. Thus, regardless of the much larger possible full degree, this level has large cardinality with an explicit lower mass per atom.

## 2. Enforcing the remaining hypotheses

Take $r=\lceil\log_2 k\rceil$ new selector bits, a disjoint parity $P$ of $k$ bits and one more bit with sign $z$. Set $F=z G$ on the all-zero selector and $F=zP$ otherwise. Put $d=k+r+1$. The sign is balanced and its sensitivity is at most $d$. It reaches $d$ by taking a maximally sensitive input of $G$ on the zero selector and the opposite value for $P$. Further,
$$
        I(F)=1+2^{-r} I(G)+(1-2^{-r}) k+r2^{-r} .
$$
For each selector bit the other selector bits must be zero and the two independent outputs must disagree, of probability $1/2$ because of the parity. In particular $I(F)\ge k$, so $d-I(F)\le r+1$. As in REGULAR add $d$ dummy bits, completing all the changing edges to a $d$-regular set $A$. Pad with unused bits to $n=d^2$ for large $t$. This is possible because the original number of inputs is $O(t^3)$. Thus $I_B=0$ exactly.

Take the labels of §1 together with all selector positions and the new sign bit. They have size exactly $d$ and probability
$$
                  p_*=4^{1-k-r}u_t^{2k}.
$$
The other branch cannot contribute at any of these labels. Since $u_t\ge 1/(2\sqrt{t-1})$ by induction on the central binomial ratio, $b u_t^2\ge1/2$. Hence
$$
 \begin{split}
 \ln\sum_{|s|=d}p_s^\alpha e^{-a|s|}
 &\ge (1-\alpha)k\ln b
          +\alpha k\ln(b u_t^2)-\alpha(k+r-1)\ln4-a d\\
 &\ge (1-\alpha)k\ln b-\alpha k\ln2-\alpha(k+r-1)\ln4-a d.
 \end{split}
$$
Dividing by $d$ yields a divergent lower bound of order $(1-\alpha)\ln d/2$. More generally the same exclusion holds along this sequence whenever $(1-\alpha_d)\ln d\to\infty$ and $a$ is bounded. The mass $b^k p_*$ of the exhibited labels is at most $4^{1-k-r}$ by Parseval on majority. Very small probabilities are decisive in the power sum.

The true entropy is small. The total probability of labels involving any data bit of $G$ is at most $2^{-r}$ by partial Parseval. At all other labels the support has size at most $2^{r+1}$, since the parity data are either absent or the full parity and $z$ is fixed in frequency. On the first part there are at most $2^{kb+r}$ labels. Coding this split gives
$$
        H(F)\le \ln 2+(r+1)\ln2+2^{-r}(kb+r)\ln2=O(t).
$$
Thus $H(F)/I(F)\to0$.

## 3. Failure even for the graph diagonal

In [HEAT](HEAT.md) the vector $F/\sqrt N$ here is in the kernel of $L_B$. The heat kernel dominates the rank-one projection onto that vector at every time, so $q_s(u)\ge p_s$ for all $u\ge0$. Thus even a proposed estimate on the power sum of the **graph** diagonal entries on the same single level fails. In particular the sharp heat trace bound at the first power cannot simply be extended to fixed smaller powers with exponential degree damping. A proof by splitting off tiny probabilities would need a separate Shannon estimate on the main part.
