# Combining local hypotheses and tolerating edits

All costs are in nats. Two distinct operations are useful. One allows different structure on different parts of the spectrum. The second compares to an edited Boolean sign where that structure is present. An approximate independence claim for the original coefficients is unnecessary in the second operation.

## 1. Fractional covers by affine sets

Let $p$ be a Boolean Walsh law. Take affine sets $U$ of binary labels with weights $a_U\ge0$, satisfying
$$
             \sum_{U\ni s} a_U=1\qquad(p_s>0).
$$
First draw $S\sim p$, then $U\ni S$ with these weights. The law given $U$ is exactly $p$ conditioned on $U$, and the chance of $U$ is $a_U p(U)$. Omit zero-weight outcomes. This includes adaptive parity decision trees by taking their nonempty leaves with weight one. Different sets may use different rules below.

For each $U$ suppose one of the following holds for its conditional law on the original bits, assigning zero outside $U$.

* There is an order and parent list satisfying [WITNESS §2](WITNESS.md). Use its $F_U(s)$ and put $c_U(s)=|s|$.
* There is a graph satisfying the simultaneous addition condition of [COMPONENTS](COMPONENTS.md). Use its closed neighborhood $F_U(s)$ and put $c_U(s)$ equal to the number of components of $s$ in that graph.

Let $r_U(s)$ be the rank of the equations for $U$ **together with** coordinate queries for $F_U(s)$. Repeated or implied queries do not increase it. Then
$$
     H(p)\le 2\mathbb E c_U(S)
                  +2(\ln2)\mathbb E(r_U(S)-1)_+.                 \tag{1}
$$
In particular if $\mathbb E\,\operatorname{codim}U\le b I$ and $\mathbb E|F_U(S)|\le a I$ the coefficient is at most $2+2(a+b)\ln2$. No sign representation of the conditional laws is required. The same estimate permits the log excess of [COMPONENTS §3](COMPONENTS.md) as an extra conditional cost, counted twice.

To see this let $w$ be the **unconditional** mass of $U$ intersected with the fiber specified by $F_U(s)$ at $s$. Apply [WITNESS (1)](WITNESS.md) to this affine class using the original sign. This bounds $\ln(1/p_s)$ by $2\ln(w/p_s)+2(\ln2)(r_U(s)-1)_+$. In the ratio $w/p_s$ the probability of $U$ cancels. For the graph rule, (3) of COMPONENTS applies to the conditional distribution. For the parent rule its extension probability is at most the product of the occupied conditional probabilities. Dividing by the atom leaves an upper bound on the log ratio equal to the total cost of the zeros, of conditional expectation at most $\mathbb E[|S|\mid U]$. Now average. Replacing $a_U$ by arbitrary assignment probabilities depending on $s$ within $U$ could change the conditional law and invalidate this proof.

For example, after an adaptive sequence of parity queries, the remaining law might factor along different forests at different leaves. One may charge the expected rank of the transcript plus at most $2I$ for the parent lists by using leaf elimination in each forest. This would imply a uniform bound if the former cost were $O(I)$. Nothing here establishes the existence of a cheap cover for all signs.

## 2. A comparison that charges the squared discrepancy

For probability laws $p,q$ on the same finite set write $d_j=(\sqrt{p_j}-\sqrt{q_j})^2$, $e=\sum d_j$. If $e>0$, put $r=d/e$. Then
$$
        \sqrt{H(p)}
          \le \sqrt{H(q)+\ln(1+e)}
             +\sqrt{e\,[H(r)+\ln(1+1/e)]}.                        \tag{2}
$$
At $e=0$ take the second term to be zero. More generally any $d_j$ dominating that square works. Indeed compare $p$ to the probability vector $u=(q+d)/(1+e)$ by nonnegativity of relative entropy. Using $\sqrt{p_j}\le\sqrt{q_j}+\sqrt{d_j}$ and the Euclidean triangle inequality after weighting by $\sqrt{\ln(1/u_j)}$ gives
$$
 \sqrt{H(p)}\le
      \sqrt{\sum q_j\ln(1/u_j)}+\sqrt{\sum d_j\ln(1/u_j)} .
$$
Omit sites with $u_j=0$, where all the laws vanish. Use the lower bounds on $u$ from its two summands separately.

For signs $f,g$ in dimension $n\ge1$ use $p=p^f$, $q=p^g$ and $d_s=(\widehat f(s)-\widehat g(s))^2$. With $\epsilon=\Pr(f\ne g)$ we have $e=4\epsilon$. At a positive edit size $\epsilon\ge2^{-n}$, $H(r)\le n\ln2$ and $\ln(1+1/e)\le n\ln2$. Therefore if $H(g)\le C I(g)$ and $n\epsilon\le b I(f)$ then
$$
 H(f)\le \left(\sqrt{C(1+2b)+4b}+\sqrt{8b\ln2}\right)^2 I(f).     \tag{3}
$$
Use $I(g)\le I(f)+2n\epsilon$ from the two endpoints of each flip. When the two signs agree everywhere the original entropy estimate applies directly. One may replace (3) by the finer (2) when the error has small spectral entropy. The term proportional to $n\epsilon$ inside the square root permits a transfer on a larger scale than bounding the entropy difference by a constant times $n\sqrt\epsilon$.

For example, the edited products of [FLAT](FLAT.md) with a two-bit one-exception base inherit a constant bound by (3) from the products, even though the adjusted affine statistic on the edited signs is $o(I)$. This transfer requires an actual comparison sign or a comparison law with a separately justified entropy estimate. The price inequality for a Boolean sign cannot be applied merely because some other distribution is close to its spectrum.
