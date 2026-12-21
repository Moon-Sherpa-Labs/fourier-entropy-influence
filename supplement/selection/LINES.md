# An obstruction to choosing coordinate groups, even separately for each label

**Result.** The sufficient condition based on $g_*$ in [PIECES](PIECES.md) fails on general signs. The infimum of its mean cost per unit of influence grows as $(2+o(1))\ln r$ on the family below, whereas the actual entropy per influence tends to zero. The lower bound persists with full Fourier support, and separately in products approaching any fixed achieved entropy ratio. These are counterexamples to a proposed proof strategy. They are not counterexamples to FEI.

## 1. The signs and their spectra

Take any prime $p\ge2$, $r=\lfloor\log_2 p\rfloor$, $Q=2^r$ and $D=\{0,\ldots,Q-1\}$. We let $p$ tend to infinity through primes. Only unboundedness of primes is needed, which follows by considering one plus the product of any finite list of primes. Use $pQ$ binary data inputs $x_{ij}$ indexed by $i\in D,\ j\in\mathbb Z/p\mathbb Z$ and $2r$ binary control inputs $y$ uniformly specifying a pair $(a,b)\in D^2$. Put
$$
       A_y=\{(i,a i+b\bmod p):i\in D\},\qquad
       f(x,y)=\chi_{A_y}(x).
$$
Every line contains $Q$ data positions and every position occurs on at most $Q$ lines. Two distinct data positions occur together on at most one line. Indeed equal first coordinates make this impossible and distinct ones determine the slope by division modulo the prime. The lines are distinct since $0,1\in D$.

Use $P_S$ for the squared Walsh law, to distinguish it from the prime. Taking the transform first in $x$ gives
$$
 \widehat f(U,R)=Q^{-2}\sum_{y:A_y=U}\chi_R(y).
$$
Thus a Fourier label consists of a uniform line $A_y$ and an independent uniform subset $R$ of the controls. The $Q^4$ allowed labels all have mass $Q^{-4}$. Consequently $H=4r\ln2$ in nats and $I=Q+r$. Directly, a data flip matters exactly when its position is on the selected line. A control flip switches to a distinct parity so changes the value with probability $1/2$ by orthogonality. This independently gives the same influence.

## 2. Cost that cannot be removed by an assignment

Fix $\beta>1$. Use any available groups, assignment of disjoint nonempty pieces $T=S\cap B$ covering $S$, and priors as in PIECES. A group may contain inactive positions. Attribute to each $i\in S$ in group $B$, with $t=|T|$, $b=|B|$, the charge
$$
 C_i(S)=\min\{2\ln t,\ t^{-1}\ln\binom bt\}
       +J_B(T)/t+(1+\beta)\ln(1/\pi_{iB}).
$$
Their sum is $g_*(S)$. All the terms are nonnegative. Infinite costs can be omitted when considering a finite upper bound. The proof below allows the choice of groups to depend arbitrarily on $S$.

Let $i$ be a **data position** of $T$ and $h$ the number of controls in $B$. We first claim
$$
                 J_B(T)\ge (r-h)_+\ln2.                            \tag{1}
$$
If an exterior assignment of the controls cannot be extended to a line through $i$, the restricted sign ignores $i$ and $v_T=0$. The probability that such an extension exists is at most $Q/2^{2r-h}=2^{h-r}$. The density $v_T^2/P_B(T)$ in the definition of $J_B(T)$ therefore lives on an event of at most this probability. Relative entropy from the uniform exterior law is at least the logarithm of the inverse of its supporting event's probability, by conditioning or log-sum. This proves (1).

### Counting inexpensive positions

Fix $0<\gamma<2$ and ask how many active data positions can have $C_i(S)\le\gamma\ln r$. For a given $i$ only groups with $\pi_{iB}\ge r^{-\gamma}$ can qualify. There are at most $r^\gamma$ of them. This list is fixed before the random label is drawn, even if the **assignment** on that label uses a minimization.

First, the number of active data positions in pieces containing more active controls than active data is at most $2r$, by disjointness on $S$. For the other pieces $s=|A_y\cap B|\ge t/2$. Put $L=r^{\gamma/2}$.

* **$t\le L$.** By (1), an inexpensive position requires $h\ge r-\gamma L\ln r/\ln2\ge r/2$ for all sufficiently large $r$. For each fixed candidate group the active control count $X$ is binomial with parameters $h,1/2$, independent of the line. Hence
$$
             \Pr(X\le L)\le 2^L\mathbb E2^{-X}
                             \le 2^L(3/4)^{r/2}.
$$
Take a union bound over the candidate groups for each data position conditional on it being active. Summing the probabilities of being active gives $Q$, so this case contributes at most $Qr^\gamma 2^L(3/4)^{r/2}=o(Q)$ in expectation.
* **$t>L$.** Since $2\ln t>\gamma\ln r$, we need $b/t\le r^\gamma$, using $\binom bt\ge(b/t)^t$. For large $r$, $s-1\ge t/4\ge b/(4r^\gamma)$. For a fixed group containing position $i$, the sets of other data positions in $B$ on distinct lines through $i$ are disjoint. Their total size is at most $b$. Thus at most $4r^\gamma$ of the $Q^2$ equally likely lines can qualify for this particular $i,B$. Summing over the $pQ<2Q^2$ data positions and the candidate groups gives at most $8 r^{2\gamma}=o(Q)$ in expectation. No conditioning on a rare position or uniformity of its incidence count is assumed.

It follows that the expected number of inexpensive active data positions is $o(Q)$, uniformly over all assignments and priors. Since $I=Q+r$, for every fixed $\gamma<2$ we obtain
$$
           \mathbb E g_*(S)/I \ge (\gamma-o(1))\ln r .
$$
The same estimate holds for the larger cost (3) of PIECES. Label-dependent choices alone cannot resolve this loss.

## 3. Matching the leading term

Take $m=\lceil Q/r\rceil$ possible groups for the data, putting each data position in one independently and uniformly. Discard empty groups and keep the controls as a separate group. This is a fixed partition once the construction is sampled, so each prior can be one at the assigned group. On any line, an active position sees a data piece of size distributed as $1+\operatorname{Binomial}(Q-1,1/m)$. Thus averaging over the construction and the label,
$$
        \mathbb E \sum_{\text{data pieces}} 2t\ln t
                  \le 2Q\ln(1+r)
$$
by Jensen. For any realized nonempty data piece the projected mass is at least $Q^{-2}$, as it occurs for an entire line irrespective of the control labels. For the control piece it is exactly $Q^{-2}$. The bound $v_T^2\le1$ gives $J_B(T)\le\ln(1/P_B(T))\le2r\ln2$. There are at most $m+1$ pieces, and the degree cost on the controls is at most $4r\ln(2r)$. Therefore some fixed partition has mean cost bounded by
$$
         2Q\ln(1+r)+2r(m+1)\ln2+4r\ln(2r).
$$
This proves the claimed leading constant two together with §2. This particular upper bound even works for the larger cost (3) in PIECES.

## 4. A full-support version

For the exact family one might try replacing $\binom bt$ by the number of positive projected probabilities of that size. On a single full group there are at most $Q^4$ such labels, giving a short description. The following perturbation defeats this support-count repair when it is applied to the projected law.

Let $n=pQ+2r$, $N=2^n$ and flip $f$ at just the all-zero input. The new Fourier coefficients are the old ones minus $2/N$. All are nonzero for large $r$. On each old label the new mass is within a factor $(1\pm2Q^2/N)^2$ of the old one, meaning between the two corresponding bounds. The total mass off the old support is at most $4/N$. The new entropy is at most $\ln2+4r\ln2+(4/N)n\ln2$ by splitting on the old support. Each flip probability changes by at most $2/N$, so the new influence differs from $Q+r$ by at most $2n/N$. Thus its entropy ratio still tends to zero.

For any old label and any chosen data-containing piece $T$, use the same event of possible control extensions as in §2. Off this event the original $v_T$ vanishes. On the entire exterior space the mean square of the change to $v_T$ is $4/2^{n+|B|}$, since just one exterior assignment changes a coefficient by magnitude $2/2^{|B|}$. The new projected mass is at least $(Q^{-2}-2/N)^2$ by retaining the original full label. The normalized squared density thus puts at most
$$
              \epsilon_r=(4/N)/(Q^{-2}-2/N)^2=o(1)
$$
off the old event. Applying log-sum to the event and its complement gives
$$
              J_B^{\rm new}(T)
                    \ge (1-\epsilon_r)(r-h)_+\ln2-\ln2 .
$$
This still forces $h\ge r/2$ for inexpensive pieces of size at most $L$ for large $r$. All counts in §2 can therefore be made under the old uniform label law with the assignments and priors of the new sign. The new masses on the old support are at least $(1-2Q^2/N)^2$ times those masses. Nonnegativity elsewhere proves the same leading lower bound. Every projected law now has full support, so the replacement by projected support counts gives no gain. This argument does not address a code that also uses coefficient sizes.

## 5. Proximity to any fixed achieved ratio

Let $g$ be any fixed nonconstant sign and $a>0$ fixed. Take the product of $f$ from §1 and $\lfloor aQ/I(g)\rfloor$ independent copies of $g$. Entropies and influences add. The ratio tends to
$$
                         \frac{a}{1+a}\frac{H(g)}{I(g)} .
$$
This can be made arbitrarily close to the chosen ratio by choosing a sufficiently large fixed $a$. It still has divergent minimum mean description cost per influence.

Indeed, for any group $B$ in the enlarged input the normalized squared density for the piece factors over the independent signs. Their relative entropies add, so (1) still holds for each active line position. Choose a fixed $K>2+2a$. The expected number of line positions in pieces of size $t>K s$ with $s$ line positions is at most $(2r+aQ)/(K-1)$ by disjointness. For all other pieces use $s\ge t/K$ in §2. The small-size estimate is unchanged. For $t>L$ and $r$ large we have $s-1\ge t/(2K)$ and at most $2K r^\gamma$ eligible lines per position and group. Both counts are still $o(Q)$ after the respective sums. A positive fraction of the $Q$ data positions must therefore pay at least $\gamma\ln r$ in expectation while total influence is $(1+a)Q+o(Q)$. The argument does not require a product partition.

These examples leave open an approach that actually uses **exact** maximality or allows a different description of a sparse but highly correlated label. The most direct repair for this family is to account for the control assignment before coding the data. The line itself can be identified by $2r$ bits. The number of unrelated active data positions alone cannot capture this common choice.
