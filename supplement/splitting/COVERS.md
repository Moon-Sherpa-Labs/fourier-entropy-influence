# Keeping or removing the logarithmic cost on different parts of a spectrum

This note uses **nats**, including for restriction information. The derivation below transfers the [selected-label bound](LOCALIZED.md) to arbitrary fractional coordinate covers. It also identifies which labels the current proof still needs to handle.

## 1. Transferring a cap

Put $G_0(0)=G_0(1)=0$ and $G_0(d)=2d\mathcal H_{d-1}$ for $d\ge2$. For a finite probability law $p$ and nonnegative costs $g(s)$ put
$$
     Z(p,g)=\sum_s p_s[\ln(1/p_s)-g(s)]_+ .
$$
Zero masses contribute zero. For a mixture $p=\mathbb E p_X$ one has
$$
          Z(p,g)\le\mathbb E Z(p_X,g)+H(p)-\mathbb E H(p_X).       \tag{1}
$$
Indeed $H(p)-Z(p,g)$ is the sum of $\min\{-p_s\ln p_s,p_s g(s)\}$, concave in $p$ since the pointwise minimum of concave functions is concave. The cap must be the same for the laws being mixed.

Let $B$ range over coordinate sets with weights $w_B\ge0$ such that $\sum_{B\ni i}w_B\ge1$ for each $i$. Use the law $p$ of $S$ and projected laws $p_B$ of $S_B=S\cap B$. Write
$$
 I_B=\sum_{i\in B} I_i,\qquad J_B=H(S_B)-\mathbb E_x H(f_{x,B}),
 \qquad g(S)=\sum_B w_B G_0(|S_B|).
$$
Here $x$ fixes the exterior inputs of $B$ uniformly. We obtain
$$
 \boxed{\displaystyle
            Z(p,g)\le I +\sum_B w_B (15 I_B+J_B).}                \tag{2}
$$
For a partition or an exact fractional cover the first two influence terms sum to $16I$. The estimate can use the [optimized disagreement bound](../extremal/BLOCKS.md) in nats,
$J_B\le2\sum_i\mathbb E d_i(X,B)$, or an independent upper bound on the same information.

For the proof, (1) applied to the projection law and the estimate of LOCALIZED give $Z(p_B,G_0)\le15 I_B+J_B$, with the cost understood as a function of size. To combine these estimates, let $E$ be the set where the surprise exceeds $g$, including also the empty label. Since $g(\emptyset)=0$ this makes no change to the excess. If $q=\Pr(E)=0$ we are done. Otherwise normalize the law on $E$ to get $r$. By the chain rule in one fixed coordinate order applied to $r$,
$$
       H(r)\le\sum_B w_B H(r_B)
             \le \sum_B w_B \mathbb E_r\ln(1/p_B(S_B)).
$$
The first inequality conditions on fewer preceding bits on the right and uses nonnegativity of the conditional entropies. The second follows from nonnegativity of relative entropy. As $q\ge p_\emptyset$, one has $-q\ln q\le1-q\le I$. Subtract $q\mathbb E_r g$ and use $q r_B\le p_B$ coordinatewise to complete (2). This step uses a single event in the **joint** spectrum. It does not suppose independence of the projected labels.

There is a useful exact subtraction from the right side of (2). With the same $E,r,q$, let
$$
      M_w(r)=\sum_B w_B H(r_B)-H(r).
$$
Then one may subtract $q M_w(r)+q\sum_B w_B D_{\rm KL}(r_B\|p_B)$ by retaining the slack in the two displayed inequalities. One may also replace $I$ by $-q\ln q$. In the special case of a partition into singleton blocks, $g=0$ and one may take $E$ to have full mass. The actual singleton restriction entropies vanish. If using this exact fact in place of $15 I_B$, the right side equals $\sum_i H(S_i)-M_w(p)=H(S)$. This choice is circular as a means of settling FEI.

For disjoint products, the natural partition into factors has $J_B=0$ since fixing other inputs changes a factor only by a sign. Thus the cap on each label is the sum of the local harmonic charges even for products with arbitrarily many factors. As a concrete example, for a product of $m$ independent two-bit signs with one exceptional vertex each, this local cap is at most $2|S|$. The global cost $G_0(|S|)$ divided by $|S|$ tends to infinity in probability as $m$ grows, since the label bits are independent and fair. The actual ratio is two in bits. This example explains the value of controlling the cap on selected labels separately. It has an elementary direct proof of FEI.

## 2. A sufficient test with an exceptional set

For a specified cover put $L(S)=\ln(1/p_S)$ on the support. Fix $a\ge0$ and $\delta>0$ and consider the set
$$
    E_*=\{S:\ a |S|< L(S)<(1+\delta)g(S)\}.
$$
If $L\le a|S|$ the surprise costs at most $a|S|$. If $L\ge(1+\delta)g(S)$ then $L\le(1+1/\delta)[L-g(S)]_+$. The remaining contribution is supported on $E_*$. Hence
$$
 H(f)\le a I+
    (1+1/\delta)\left[I+\sum_Bw_B(15 I_B+J_B)\right]
       +(1+\delta)\mathbb E[g(S)\mathbf1_{E_*}].                  \tag{3}
$$
For a single block the term in brackets may be replaced by $15I$. Under an exact cover, bounds $\sum w_B J_B\le b I$ and $\mathbb E[g\mathbf1_{E_*}]\le k I$ give the constant
$[a+(1+1/\delta)(16+b)+(1+\delta)k]/\ln2$ in bits. The parameters would need to be absolute, although the cover may depend on the sign.

It is enough to verify these hypotheses for exact maximizers in their dimensions. Conversely, if a maximizer has ratio $C$ in nats, the contribution of the intermediate labels satisfies
$$
      \mathbb E[L(S)\mathbf1_{E_*}]
        \ge (C-a)I-(1+1/\delta)\left[I+\sum_Bw_B(15 I_B+J_B)\right].
$$
This holds for any sign with that ratio. In particular an unbounded sequence of ratios could not be explained solely by extremely small coefficients above the single-block threshold. The relevant unresolved regime has surprise above a linear cost and below a degree times a logarithm.

The **sufficient hypothesis** on $g$ over $E_*$ can be stronger than needed. With a single block and any fixed $a$ below a particular sign's ratio in nats, take products of many copies of that sign. The probability of $E_*$ tends to one, and $\mathbb E[g\mathbf1_{E_*}]/I$ grows without bound although the actual ratio stays fixed. Indeed the surprise and degree per copy converge in probability to their means, while $g$ per unit degree diverges. The partition by factors avoids the growth due to unrelated factors. A general choice of cover or a direct bound on the actual intermediate surprise remains open.
