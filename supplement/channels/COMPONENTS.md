# A shorter bound by adding connected components

This improves [the first graph argument](GRAPH.md) and relaxes its independence assumption. All entropies are in nats. Use any simple graph $G$ on the spectral coordinates. For a set $s$, let $F(s)=s\cup\partial s$ be its closed neighborhood. Write $\mathcal C(s)$ for the connected components of the induced graph on $s$ and $c(s)$ for their number. The empty set has no components. Use $p_s=\widehat f(s)^2$.

## 1. The condition and the estimate

For each $s$ with $p_s>0$ and each $u$ disjoint from $F(s)$, suppose
$$
        \frac{p_{s\cup u}}{p_s}\ \le\
                 \prod_{C\in\mathcal C(u)} \frac{p_{s\cup C}}{p_s}. \tag{1}
$$
The empty product is one. This requires an upper bound only for simultaneous additions. It includes some non-Markov laws. For example a law supported on a fixed degree satisfies it on the edgeless graph, since every nonempty addition to a positive atom has mass zero.

**Theorem.** Let $L=\ln2$ and $v=\Pr(S\ne\emptyset)$. Under (1),
$$
 \boxed{\quad H(S)\le 2\mathbb E c(S)+2L(\mathbb E |F(S)|-v)
       \le 2 I + 2L\left(\sum_i (1+d_i)\mu_i-v\right).\quad}      \tag{2}
$$
Here $d_i$ is graph degree, $\mu_i=\Pr(i\in S)$ and $I=\mathbb E|S|$. In fact $\mathbb E c(S)$ in the first inequality may be replaced by the expected number of components whose deletion leaves a positive atom.

**Proof.** For fixed $s$ of positive probability put $w_s=\Pr(S\cap F(s)=s)$. The possible extensions are $s\cup u$ as in (1). For each connected nonempty $C$ outside $F(s)$ put $z_s(C)=p_{s\cup C}/p_s$. Then
$$
       \frac{w_s}{p_s}\le\sum_{u\subseteq F(s)^c}
                   \prod_{C\in\mathcal C(u)}z_s(C)
             \le\prod_{C\subseteq F(s)^c\ \mathrm{connected,\ nonempty}}
                   (1+z_s(C)).
$$
The second product also permits incompatible choices of components, with every term nonnegative. Thus
$$
 \begin{split}
    \mathbb E\ln(w_S/p_S)
       &\le\sum_{s:p_s>0}\sum_{C\subseteq F(s)^c\ \mathrm{connected,\ nonempty}}
                                       p_{s\cup C}\\
       &=\sum_t p_t\,\#\{C\in\mathcal C(t):p_{t\setminus C}>0\}
          \le\mathbb E c(S).
 \end{split}                                                     \tag{3}
$$
The middle equality follows by adding or deleting exactly one whole component. No factor for the order of several additions is involved.

By [the projection estimate](WITNESS.md) on the fixed coordinates $F(s)$,
$$
        \ln(1/p_s)\le2\ln(w_s/p_s)+2L(|F(s)|-1)_+ .
$$
Average and use (3). The second bound uses $c(s)\le |s|$ and $|F(s)|\le\sum_{i\in s}(1+d_i)$. This includes constants. For support with no comparable distinct sets the edgeless graph has no possible deletion to a positive atom, giving $H\le2L(I-v)$ directly. This is also immediate from the projection estimate with $F(s)=s$.

## 2. Verification under the global Markov hypothesis

In (1) put $B$ equal to all sites outside $u$. Fix $S_B=s$, an event of positive probability since $p_s>0$. By global conditional independence each component of $u$ is independent of the union of the other components given this boundary. Inductively the joint conditional law on $u$ factors. Each component's empty state has positive probability because the all-empty pattern on $u$ is possible. Divide the probability of the all-occupied pattern by that of the all-empty one. Each factor is the ratio of the occupied and empty probabilities on one component. This is $p_{s\cup C}/p_s$ since all other components can be fixed to empty. Thus (1) holds with equality, including if a numerator vanishes. No positivity assumption on $p_\emptyset$ or on unobserved histories is used.

The edgeless case of (1) already goes beyond independence. For an example realized by a sign, take $x_1$ or $x_2$ according to a third address bit. The law is a fair choice of exactly one of the two data bits and an independent fair address bit. No positive label allows an additional data bit, and at most one address site can be added. Condition (1) holds while the data bits are dependent.

## 3. Quantifying a failure of the condition

For any sign and graph, and each $s$ with $p_s>0$, define
$$
 T_s=\sum_{u\subseteq F(s)^c}
       \left[\frac{p_{s\cup u}}{p_s}
                 -\prod_{C\in\mathcal C(u)} z_s(C)\right]_+ .
$$
The first inequality of (2) holds without (1) if $2\mathbb E\ln(1+T_S)$ is added to the right. Indeed the product of $1+z_s(C)$ is at least one and the upper estimate on $w_s/p_s$ increases by at most $T_s$. This is a sufficient condition for approximate factorization only in a logarithmic, relative sense. Small total variation alone cannot guarantee its usefulness. For the edgeless graph in [FLAT](FLAT.md), even the optimized affine statistic can be $o(I)$ while $H/I$ is preserved. More precisely, the first line of (3) with this extra term gives
$$
       H-\mathbb E B_p(S)
            \le \mathbb E\ln(w_S/p_S)+L(\mathbb E|F(S)|-v)
            \le I+\mathbb E\ln(1+T_S)+L(\mathbb E|F(S)|-v).
$$
Thus if the ratios are unbounded then the edit construction also forces a large additional cost or a large expected neighborhood for **every** choice of graph on that sequence. This conclusion is conditional. It is not evidence of an unbounded ratio.
