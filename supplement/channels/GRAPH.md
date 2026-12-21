# A bound under conditional independence of the spectral bits

All entropies are in nats. Put $L=\ln2$. Use the Walsh law of a Boolean sign on the uniform cube as in [IDENTITY](IDENTITY.md), with $S$ its random label and $\mu_v=\Pr(v\in S)$. Let $G$ be a finite simple graph with the input indices as vertices and $d_v$ their degrees. Its edges describe a hypothesis about the **law of the Walsh label**, distinct from the edges used to define influence on the input cube.

**Theorem.** Suppose that for every partition into $A,B,R$ with no edges between $A$ and $R$, the random sets $S_A=S\cap A$ and $S_R$ are conditionally independent given $S_B$. This is the global Markov property. Only conditioning outcomes of positive probability matter. Then
$$
              H(S)\le 10\sum_v(1+d_v)\mu_v .                       \tag{1}
$$
In particular bounded maximum degree suffices for a dimension-free bound. So does bounded influence-weighted average degree when $I>0$. Zeros of the spectrum are allowed. Pairwise tests alone do not certify the hypothesis. [Limits](LIMITS.md) gives a large class on which this graph must be complete.

[Adding components](COMPONENTS.md) gives a stronger constant under a weaker hypothesis. The independent proof here also supplies the simultaneous least-probability estimate (3).

## 1. Cost of specifying a pattern

For **any** set $F$ of sites and any label $a\subseteq F$ of positive marginal probability $w$,
$$
       \ln(1/w)\le 2L(|F|-1)_+
                   +2\mathbb E[|S_{F^c}|\mid S_F=a].              \tag{2}
$$
To prove it, form $g(x)=\mathbb E_{y_F}f(y_F,x)\chi_a(y_F)$ on the remaining input signs. Its squared norm is $w$ by partial Parseval. All values are integer multiples of $c=2^{-(|F|-1)_+}$, since the sum of an even number of signs is even. With $\operatorname{Ent}(Z)=\mathbb E[Z\ln(Z/\mathbb EZ)]$,
$$
 w\ln(c^2/w)\le\operatorname{Ent}(g^2)
            \le 2\sum_{T\subseteq F^c}|T|\widehat f(T\cup a)^2.
$$
Indeed for a pair of real values $u,v$ put $m=(u^2+v^2)/2$ and $z=(u^2-v^2)/(2m)$ if $m>0$. Its entropy is $m\psi(z)\le m(1-\sqrt{1-z^2})\le (u-v)^2/2$ by [IDENTITY §1](IDENTITY.md). The zero pair costs zero. Entropy tensorizes here by expanding $\operatorname{Ent}$ along a coordinate, then using convexity of each remaining pair entropy under averaging, by the log-sum inequality. Summing squared half-differences gives the upper bound. Divide by $w$. This works also when $F$ or its complement is empty.

## 2. An inequality for separated sets

Let $\mathcal J$ be any family of nonempty, pairwise disjoint vertex sets with no graph edges between distinct members. Let $\partial C$ be the external neighbors of $C$. Put $A=\bigcup C$, $B=\bigcup\partial C$, and $R=(A\cup B)^c$. For each member and each boundary pattern of positive probability write
$$
 \ell_C(b)=\ln\frac1{\min_{a:\Pr(S_C=a\mid S_{\partial C}=b)>0}
                                  \Pr(S_C=a\mid S_{\partial C}=b)} .
$$
Then
$$
 H(S_B)+\sum_{C\in\mathcal J}\mathbb E\ell_C(S_{\partial C})
 \le 2L(|A|+|B|-1)_+ + 2\sum_{v\in R}\mu_v .                     \tag{3}
$$
In fact given $S_B=b$ the sets $S_C$ are independent of each other and of $S_R$, jointly, with their respective boundary laws. Apply the hypothesis to $C,\partial C$ and everything else. Further fixing $S_{B\setminus\partial C}$ preserves that factorization and leaves the first factor unchanged. Iterating gives the joint statement even when boundaries overlap. Hence we can choose for every member a least probable **positive** outcome at the same time. Their joint probability conditional on $b$ is the product and the mean remaining degree does not change. Apply (2) to that pattern together with $b$ on $F=A\cup B$, then average over $b$. Crucially the last term is paid once for the family.

## 3. Coding components

Write $J=\sum_v(1+d_v)\mu_v\ge I$. For every nonempty connected vertex set $C$ let
$$
 k(C)=\sum_{v\in C}(1+d_v),\quad
 p_C=\Pr(S_C=C,\ S_{\partial C}=\emptyset),\quad
 b_C=\Pr(S_{\partial C}=\emptyset).
$$
Skip $p_C=0$. The indicated event says that $C$ is a whole connected component of the graph on the occupied vertices. The vector of these indicators determines $S$ by union, including the empty case. Thus by subadditivity and $h(p)\le p+\eta(p)$,
$$
 H(S)\le I+\sum_C \eta(p_C),\qquad
               \sum_C k(C)p_C=J,\qquad \sum_C |C|p_C=I.           \tag{4}
$$
For each $k\ge1$ at most $2^k$ connected sets of cost $k$ contain a specified root. Start at the root and examine the neighbor list of each discovered vertex in deterministic breadth-first order. Record a bit for each entry indicating membership. Repeat entries may be recorded. Connectivity lets the decoder recover the set, and the number of entries is $\sum_{v\in C}d_v\le k$. Pad the word with zeros to length $k$, since the queue determines when to stop. Sets of this cost can be colored in at most $k2^k$ classes as in §2. Indeed a set that meets or touches a given set contains one of its at most $k$ vertices or external neighbors, with at most $2^k$ choices per root. The bound includes the set itself, so greedy coloring works. Also
$$
 \sum_{C:k(C)=k}(1-b_C)
       \le \sum_v\mu_v d_v 2^k\le J2^k .                          \tag{5}
$$
A boundary occupied at $v$ requires a member of the set among the neighbors of $v$.

For $p_C\ge e^{-8k(C)}$, the total contribution to the entropy sum in (4) is at most $8J$. Treat the smaller probabilities at each cost $k$ separately.

* If $b_C<1/2$, there are at most $2^{k+1}J$ such sets by (5). Each costs at most $8k e^{-8k}$ since $\eta$ increases up to $1/e$.
* For $b_C\ge1/2$, within a single color take the subfamily $\mathcal J$ of these small probabilities. Let $x_C=\ln(1/p_C)>8k$. At the empty boundary the all-occupied pattern in $C$ has probability $p_C/b_C$, so $\mathbb E\ell_C\ge (x_C-L)/2$. Apply (3) and $|A|+|B|\le k|\mathcal J|$. This gives
$$
   \tfrac12\sum_{C\in\mathcal J}x_C
           \le (2Lk+L/2)|\mathcal J|+2I .
$$
Since $2Lk+L/2\le2k$ for $k\ge1$, absorb the first term to obtain $\sum_{C\in\mathcal J}x_C\le8I$. The entropy cost per color is at most $8 e^{-8k} I$.

Together the two small-probability contributions are at most
$24 J\sum_{k\ge1}k(2 e^{-8})^k<J$, using $2e^{-8}<1/128$ and $\sum k z^k=z/(1-z)^2$. This proves (1). If $I=0$ the set is empty almost surely and all costs vanish. No limit, conjectured pruning rule or finite enumeration is used.
