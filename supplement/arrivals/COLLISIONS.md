# A probability bound in place of counting every value

This is a second estimate for a fixed order. It gives a logarithmic dependence on the state count when the reachable states have comparable probabilities. It can also work with unequal probabilities and variable layer sizes. We retain the sign notation $a=g_{i,A}$, $b=g_{i,A\cup\{i\}}$ of [PREFIX](PREFIX.md). Write $t=|a(y)|$, $d=|b(y)|$ and set
$$
 \pi_{i,A}(y)=
      \Pr_{y'}\big\{\,\big||a(y')|-t\big|\le d/4\,\big\},
$$
where $y'$ is uniform and independent on the same suffix as $y$. This probability is positive because $y'=y$ is possible. It can be replaced by any smaller positive lower bound. Then
$$
 \boxed{\displaystyle
     H\le\frac{28}3 I+
          2\sum_i\sum_{\varnothing\ne A\subseteq[i-1]}
                         \mathbb E_y b^2\ln(1/\pi_{i,A}(y)).}      \tag{1}
$$
In particular no cardinality appears. The average in this formula is weighted by actual squared coefficients, which may differ greatly from the underlying uniform probabilities of the states.

## 1. Proof

Fix a run $A$ after a positive report. Use the martingale $X_s$ of PREFIX §2 and an independent copy $X'_s$ with the same law. Its next values at the current node of the first process are $a\pm b$. Consider
$$
                \Phi(x,x')=\max\{|x|^2,|x'|^2\}.
$$
This is convex. The conditional mean increase given the two current histories is nonnegative. By Jensen we can first leave the second process unchanged in a lower estimate. When $v=|X'_s|$ differs from $t$ by at most $d/4$, the conditional increase is at least
$$
        \tfrac12(t+d)^2+\tfrac12 v^2-\max(t^2,v^2)
                          \ \ge\ \tfrac34 t d .                 \tag{2}
$$
Indeed one of the two outcomes has magnitude $t+d$, and the other maximum is at least $v^2$. If $v\le t$, use $v^2\ge t^2-td/2$. If $v\ge t$, use $v\le t+d/4$. These inequalities include $d=0$ and $t=0$. Averaging and telescoping from the constant initial value to the terminal $g$ gives
$$
       \sum_{i>\max A}\mathbb E_y \pi_{i,A}(y)\,t d
                          \le(4/3)\mathbb E \max(g^2,{g'}^2)
                          \le(8/3)m_A.                            \tag{3}
$$
No upper bound for the number of martingale states is used.

For $d>0$ we have
$$
       d^2\ln(1+t^2/d^2)\le 2d^2\ln(1/\pi)+2\pi t d,
$$
by bounding $1+(t/d)^2$ by $\pi^{-2}(1+\pi t/d)^2$. The second terms sum to at most $16I/3$ by (3) and $\sum_{A\ne\varnothing}m_A=I$. The empty run costs at most $I$ by PREFIX §5. Combining with (2) of PREFIX gives (1).

## 2. A program version and its limits

Read a deterministic program in its original order $1,\ldots,n$ and use the reverse Walsh test order as in PREFIX §6. At step $j$ of the original program let $R$ denote the state before reading bit $j$ on uniform earlier inputs, with probabilities $p_{jr}$. Let $\theta_{jr}$ be the flip probability of that bit in the residual sign reached from state $r$, with uniform remaining inputs. Thus $\sum_r p_{jr}\theta_{jr}=I_j$. Equality of states forces equality of $a$ for every frequency history. The lower bound $\pi\ge p_{jr}$ in (1) and Parseval on the remaining variables give
$$
                  H\le(28/3) I+
                       2\sum_{j,r} p_{jr}\theta_{jr}\ln(1/p_{jr}). \tag{4}
$$
Indeed on each fixed assignment of earlier inputs, summing $b^2$ over all Walsh histories including the empty one gives exactly the conditional flip probability. Unreachable states contribute zero. One can also merge states whose residual functions agree up to a global sign, since only absolute values are compared.

For example if every state with $\theta_{jr}>0$ has probability at least $1/W$, then $H\le(28/3+2\ln W)I$. If $\theta_{jr}\le B I_j$ on all states and there are at most $w$ states per layer, then $H\le(28/3+2B\ln w)I$ by the ordinary entropy bound for the state distribution. For arbitrary states there is the linear bound in PREFIX. More generally one may replace the $2\ln(1/p_{jr})$ in (4) by $\min\{2\ln(1/p_{jr}),164(\ln2)w_{j-1}\}$ at the cost of adding $(4\ln33+4/e)I$ on the right. Apply the pointwise better of the two leading terms and pay both nonnegative remainders globally.

The weight $\theta_{jr}$ in (4) cannot be moved outside the average for free. For a sign that differs at just one vertex, test whether all bits so far match that vertex. On the only state with positive next influence at step $j$, $p=2^{1-j}$ and $\theta=2^{j-n}$. Indeed matching all the other remaining bits is necessary and sufficient for a change. Thus $I_j=2^{1-n}$ and the weighted logarithmic cost divided by $I$ is $(n-1)\ln2/2$, even though there are at most two states. This disproves the shortcut of estimating the weighted average surprise by the logarithm of the state count in general. The linear-width method covers these signs.

## 3. A further test for a possible counterexample

The proof actually controls a **truncated excess** in the nonempty runs. On the marked measure with masses $b^2/I$ over the full test history, next site and suffix, (3) gives
$$
        \mathbb E_{\rm mark}\mathbf1_{A\ne\varnothing}\,\pi\,|a/b|
                            \le 8/3 .
$$
Consequently the marked probability of $A\ne\varnothing$ and
$\ln(1+a^2/b^2)>2\ln(1/\pi)+s$ is at most $(8/3)/\sqrt{e^s-1}$ for every $s>0$. This follows from $\pi^2 a^2/b^2>e^s-\pi^2\ge e^s-1$. At the empty run the same mass of large prices has total first moment at most one after normalization. To prove the universal bound using (1) alone, a dimension-free bound on the weighted log probabilities would still be needed. We have no such estimate.
