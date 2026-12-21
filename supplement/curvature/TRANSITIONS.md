# The stronger threshold-entropy inequality fails at fourteen bits

Use bits in the counterexample and nats in the transfer argument below. For a symmetric sign $g(|x|)$ write $f_r=1-2\mathbf1_{\{|x|\le r\}}$, $0\le r<n$, and let $\mathcal R$ consist of the actual transitions between weights $r$ and $r+1$.

## 1. A concrete obstruction with disjoint changing edges

Take $n=14$ and $f=f_0 f_{10}$, negative at weights $1,\ldots,10$ and positive elsewhere. The single cuts have $14$ and $(14-10)\binom{14}{10}=4004$ changing undirected edges. Their edge sets are disjoint. In particular
$$
         I(f)=\frac{8036}{16384}=I(f_0)+I(f_{10}).
$$
Nevertheless
$$
       .002472314<H_{\rm bits}(f)-H_{\rm bits}(f_0)
                              -H_{\rm bits}(f_{10})<.002472315.     \tag{1}
$$
For an exact expression let $N=16384$ and let $B_d=N\widehat b(S)$ for any $|S|=d$. Use these integer rows in order $d=0,\ldots,14$.
~~~
 -f_0      -16382,   2,    2,    2,   2,   2,   2,   2,   2,   2,   2,   2,    2,    2,    2
 -f_10      15444, 572, -308,  132, -28, -20,  28, -12, -12,  28, -20, -28,  132, -308,  572
 f_0 f_10  -15442,-570,  310, -130,  30,  22, -26,  14,  14, -26,  22,  30, -130,  310, -570
~~~
The last sign equals $f_{10}+2\mathbf1_{\{0\}}$. The two global sign reversals leave the entropies invariant. For each row the entropy in bits is
$$
       \frac{2}{N^2\ln2}\sum_{d:B_d\ne0}\binom{14}d B_d^2
                                      \ln(N/|B_d|).
$$
In the order above these are respectively between $.006699424$ and $.006699425$, between $1.665362593$ and $1.665362594$, and between $1.674534332$ and $1.674534333$. The bounds in (1) use the unrounded intervals. The [code](transition_checks.py) and [results](transitions.txt) compute the rows both by integer layer sums and by full cube transforms and enclose the logs as in [the second certificate](AUDIT.md). The smaller cut increases the magnitude at degree four from 28 to 30 but decreases it at degree one from 572 to 570. This is a failure of actual entropy subadditivity, beyond the failure of coefficientwise comparisons.

The same computation covers **every** symmetric sign through $n=17$ up to output reversal, without pruning. It fixes $g(0)=+1$ and enumerates all $2^n$ remaining words. The integer transform on a degree $d$ is the sum over $j$ of $g(j)\sum_s(-1)^s\binom ds\binom{n-d}{j-s}$ by counting the intersection with a fixed $d$-set. The checker verifies total mass and the ordered flip count. It encloses the entropy difference for every profile with at least two transitions. There are 262,142 representatives in positive dimensions through 17. The comparisons have no undecided intervals. The first failures are this profile and its reflection in dimension 14, then six in dimension 17. A [preliminary floating calculation](transition_probe.py) with [output](probe.txt) considered only one-sided pairs $(0,r)$ with $r<n/2$ and first found $(17,6)$. It missed $(14,10)$ because the second threshold was on the far side. Reflecting the entire profile also moves the first threshold.

## 2. The exact replacement inequality, with cancellation

The following is the [common-price argument](../mixtures/COMMON.md), restated to isolate precisely what can be summed. Work in nats. For $n\ge1$ use $z_d=1-2d/n$, $W_d=n h(d/n)+.8d z_d^2$, where $h$ is binary entropy in nats. Let $p_S=\widehat f(S)^2$, $v=1-p_\emptyset$, $M(f)=\sum_S p_S W_{|S|}$, $Z=\sum_{S\ne\emptyset}e^{-W_{|S|}}$, $Z_*=\max(1,Z)$, and $R(v)=v(1+\ln Z_*-\ln v)$ with $R(0)=0$. Use subscripts $r$ for single cuts. For the law $q_S=e^{-W_{|S|}}/Z$ on nonempty labels let
$$
 E(f)=v\,{\rm KL}(p^+\Vert q)+v\ln(Z_*/Z)+v+(1-v)\ln(1-v),
$$
where $p^+$ is $p$ conditioned off the empty set. Terms with zero mass vanish. Let $N_j$ count actual cuts between the two endpoint weights of a stationary walk of $j$ independent uniform single-bit flips, and $N_*$ count the same for independent uniform vertices. Put $a_2=.1$, $a_3=.4$, $a_{2k}=1/[2k(2k-1)]$ for $k\ge2$, all other $a_j=0$. Then
$$
 \begin{split}
 I(f)&=\sum_{r\in\mathcal R} I_r,\qquad
 v=\sum_{r\in\mathcal R} v_r -4\mathbb E\lfloor N_*/2\rfloor,\\
 H(f)&=\sum_{r\in\mathcal R}[M(f_r)+R(v_r)]
       -4n\sum_{j\ge1}a_j\mathbb E\lfloor N_j/2\rfloor
       -\left(\sum_{r\in\mathcal R}R(v_r)-R(v)\right)-E(f)\\
 &\le\sum_{r\in\mathcal R}[M(f_r)+R(v_r)] .                       \tag{2}
 \end{split}
$$
To prove this, each endpoint disagreement is $N-2\lfloor N/2\rfloor$ by parity, with $N\le1$ on a single edge. Independent endpoints disagree with probability $v/2$. This proves the first line, including the factor four. By integrating the power series of $\operatorname{atanh}$ and adding $.4(z^2-z^3)$,
$W_d=n\sum_j a_j(1-z_d^j)$, absolutely convergent up to the endpoints. Since a Walsh character of degree $d$ has eigenvalue $z_d$ under one flip, $M(f)$ equals $2n\sum_j a_j\Pr(f(X_0)\ne f(X_j))$. This proves the walk subtraction. There is no independence assumption between crossings of different cuts.

The chain rule on the empty flag, then substitution of $q$ into the conditional relative entropy, gives $H(f)=M(f)+R(v)-E(f)$. Relative entropy is nonnegative and $v+(1-v)\ln(1-v)\ge0$ by differentiation. Also $R$ increases on $[0,1]$ and $R(t)/t$ decreases on $(0,1]$. Shrink the $v_r$ proportionally to sum to $v$ and compare each ratio to $R(v)/v$ if $v>0$. This proves the middle subtraction is nonnegative even if $\sum v_r>1$. For constants the result follows directly. At dimension zero there are no cuts and the entropy and influence are zero.

For clarity, for $S\ne\emptyset$ one has $\widehat f(S)=\sum_r (g(r+1)-g(r))\widehat f_r(S)/2$ by telescoping. Squaring **this sum** produces signed cross terms. Substituting the individual entropies in (2) would add $\sum_r E(f_r)$ back to the right-hand side of the exact identity written in terms of those entropies. The example (1) shows that dropping this positive term without a compensating estimate leads to a false bound.

The analytic and finite comparisons give $M(f_r)+R(v_r)\le(4-1/(10000n))(\ln2) I_r$ in nats. See [the large proof](../mixtures/LARGE.md) and [audit](AUDIT.md). Thus the symmetric-class proof still applies, including the profile in (1). The separate sharper [fixed-dimension result](../mixtures/MAXIMUM.md) uses the merging saving for singleton factors. Neither result supplies a universal bound for arbitrary signs.
