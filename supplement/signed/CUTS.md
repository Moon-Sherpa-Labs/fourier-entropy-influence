# Decomposing changing edges into cuts

**Scope.** The signed trace paper in this folder gives pointwise information on individual Fourier labels. Here is a separate argument that controls arbitrary groups of labels at the same time. It gives an entropy bound under an additional hypothesis and an explicit obstruction to using that hypothesis universally. This is a mathematical draft for review. The finite tests are separate from the proofs.

Use the uniform cube, $\chi_S(x)=(-1)^{\sum_{i\in S}x_i}$, $a_S=\widehat f(S)$, $p_S=a_S^2$ for a sign $f$, and write $I=\sum_S |S|p_S$ and $H=\sum_{p_S>0}p_S\log_2(1/p_S)$. Denote the flip probability in direction $i$ by $I_i$. For any real function $u$ write $\|\widehat u\|_1=\sum_S|\widehat u(S)|$.

## 1. Why a component allocation can fail

Let $M_T(x)$ be the event in [the trace argument](CLIFFORD.md). A tempting inference from the bounds for single sets $T$ would be that the law $p$ can be coupled with a uniform input $X$ so $M_T(X)$ holds for the sampled label $T$ whenever it is nonempty. This fails for majority on $2b+1$ bits. Every Fourier sample is nonempty by balance, but the probability of **any** changing edge incident to $X$ is just $2\binom{2b+1}{b}/2^{2b+1}=O(b^{-1/2})$. Outside those two central layers $M_T$ is impossible for every nonempty $T$.

Even conditioning on a specified changing direction fails. Multiply the majority by an independent sign coordinate $z$. Now $z$ always changes the product, and every spectral label contains $z$ and a nonempty set of majority coordinates. Outside the central layers the full component at $X$ uses only $z$. No coupling with the uniform input conditioned on $z$ changing the function can satisfy the direction requirement. The example also fails if one allows a bounded multiplicative overhead in the available input mass.

## 2. A decomposition with signs and disjoint boundaries

Call two changing edges related when they lie in a common coordinate square. Take the transitive closure, allowing both adjacent and opposite edges in that square. We obtain classes $C$ of undirected edges. Every pair of distinct changing edges incident to the same vertex belongs to one class. An entire class can include many disconnected components of the changing graph.

**Sign decomposition.** For every class $C$ there is a sign $h_C$ whose changing edges are exactly $C$ and which agrees with $f$ at every endpoint of an edge in $C$. Moreover $f-\sum_C h_C$ is constant and $I_i(f)=\sum_C I_i(h_C)$ for every $i$.

**Proof.** On each directed edge $(x,y)$ put the increment $f(y)-f(x)$ if its undirected edge belongs to $C$ and zero otherwise. All the changing edges in a square lie in the same class. The increments therefore sum to zero around each square. They also cancel on immediate reversals. These relations imply path independence, since a closed word of bit flips can be reduced to the empty word by swapping adjacent distinct letters and removing consecutive equal letters. Integrate from a fixed vertex to get a real potential. On any square containing a $C$ edge the potential differs from $f$ by a constant on all four vertices. By connectedness in the defining relation this is the same constant for all $C$ edges. Subtract it. At an arbitrary vertex follow a path to a $C$ edge and stop at the first such endpoint. The potential has not changed along that path, so it is also a sign at the original vertex. Summing all increments proves the constant-difference assertion. The influence identity holds by disjointness.

**Laminar structure.** Choose $A_C$ to be a smaller side of the cut $h_C$, breaking a tie arbitrarily, and put $\mu_C=\Pr(A_C)$. Any two of these sets are nested or disjoint.

**Proof.** For $C\ne D$, $h_D$ is constant, say $\alpha$, at all endpoints of $C$ edges since it is constant on every square touching $C$ in an edge. Likewise $h_C=\beta$ at all endpoints of $D$. In the image $(h_C,h_D)$ no edge can leave the corner $(-\beta,-\alpha)$, since the only possible changes are on $C$ or $D$. As the cube is connected and both cuts are nonconstant, that corner is absent. Thus one of the four intersections of sides is empty. If $A_C\cup A_D$ is the whole cube, the two measures at most $1/2$ force disjointness. The other three possibilities already give disjointness or inclusion. Equal sets would have identical edge cuts, so any inclusion is strict.

**The inclusion forest.** There is a root region outside all cuts. Otherwise the maximal disjoint sets would partition the cube, and some edge would have to cross two cuts to connect different parts. For each $A_C$ there is also a point in it outside every proper descendant. An inside endpoint of a boundary edge of $A_C$ works, since that edge cannot cross another cut. The outside endpoint is in exactly the strict ancestors of $A_C$. The strict ancestors all contain the inside endpoint and no other cut can change on this edge. If $s$ denotes the sign at the root and $d(C)$ counts $A_C$ and its strict ancestors, we obtain
$$
 f=s+2s\sum_C(-1)^{d(C)}\mathbf 1_{A_C}.
$$
Indeed $f$ is constant on each region with a given membership pattern by the sign decomposition, and each successive boundary reverses the sign. In particular deleting any complete subtrees preserves sign-valuedness.

## 3. Simultaneous Fourier mass control

Put $\mathcal B_C=\{S\ne\varnothing:\widehat h_C(S)\ne0\}$. For every family $\mathcal U$ of nonempty labels and every coordinate $i$,
$$
\boxed{\displaystyle
 \sum_{S\in\mathcal U:\ i\in S}p_S
 \le\sum_{C:\ \exists S\in\mathcal U\cap\mathcal B_C,\ i\in S} I_i(h_C).}
$$
To prove this, sum $h_C$ just over the classes on the right. The sum has the Fourier coefficients of $f$ on the indicated labels by Section 2. Its squared half-difference in direction $i$ has mean exactly the right side because on each edge at most one of the summands changes. Apply Parseval. Summation over $i$ gives a simultaneous bound for $\sum_{S\in\mathcal U}|S|p_S$ with capacities $I(h_C)$.

This also has an allocation interpretation. For every $i$ the masses $p_S$ for $S\ni i$ can be split across incident classes with $S\in\mathcal B_C$ so that each class gets total $I_i(h_C)$. The displayed inequalities are precisely the fractional Hall inequalities, and the two sides have equal total mass for the whole family. For a direct proof, scale the dyadic masses to integers and replace a vertex with as many copies as its scaled mass. Hall's condition for a partial set of copies follows from the condition for the corresponding whole vertices. A perfect matching then gives the splitting.

## 4. Bounding entropy by pruning the forest

Define
$$
 r_C=\log_2\frac{\|\widehat{\mathbf1_{A_C}}\|_1}{\mu_C},
 \qquad R=\sum_C\mu_C r_C .
$$
All the $r_C$ are finite and at least 1, since the spectral norm dominates the supremum norm. Also $r_C\le\deg h_C$ by the integer coefficient argument in [the earlier note](../UNIVERSAL.md). In detail, degree $d$ makes the coefficients of an integer-valued multilinear polynomial multiples of $2^{-d}$ in the character basis, giving $\sum|\widehat{\mathbf1_A}|\le 2^d\sum\widehat{\mathbf1_A}^2=2^d\mu$.

**Entropy estimate.**
$$
\boxed{\displaystyle H(f)\le \frac5{\ln2}\,I(f)+8 R.}
$$
In particular if $\sum_C\mu_C \deg h_C\le B I(f)$ on a class of signs, one can take $5/\ln2+8B$ there. For example this condition holds with $B=1/2$ if every smaller side is a coordinate subcube. A subcube with $d$ fixed coordinates has sign-cut influence $2d\mu$ and degree $d$.

**Proof.** For real $t\ge0$, prune each cut having $r_C>t$ and all its descendants. The remaining formula gives a sign $g_t$ with
$$
\|f-g_t\|_2^2\le4\sum_{r_C>t}\mu_C,\qquad
\sum_{S\ne\varnothing}|\widehat g_t(S)|\le 2\sum_{r_C\le t}\mu_C2^{r_C}.
$$
For the first bound, any error is inside a cut that triggered a pruning. For the second bound, each retained term is charged once.

Let $F(t)=\sum_{\varnothing\ne S:\,0<|a_S|\le2^{-t}}p_S$. On this family split $a_S$ in the second factor of $a_S^2$ using $f=g_t+(f-g_t)$. Cauchy-Schwarz gives
$$
F(t)\le 2^{1-t}\sum_{r_C\le t}\mu_C2^{r_C}
       +\sqrt{F(t)}\|f-g_t\|_2.
$$
Using $2uv\le u^2+v^2$ and rearranging yields
$$
F(t)\le 4\sum_{r_C\le t}\mu_C 2^{r_C-t}+4\sum_{r_C>t}\mu_C.
$$
The nonempty part of the entropy is $2\int_0^\infty F(t)\,dt$, at most $8\sum_C\mu_C/\ln2+8R$. Parseval gives $I(h_C)\ge\operatorname{Var}(h_C)=4\mu_C(1-\mu_C)\ge2\mu_C$, so $\sum_C\mu_C\le I/2$. The empty coefficient contributes at most $(1-p_\varnothing)/\ln2\le I/\ln2$. This proves the estimate.

The proof works for any alternating laminar representation as above with the term $8\sum_C\mu_C/\ln2$ kept explicitly if the disjoint-edge hypothesis is unavailable. The use of approximations with controlled spectral norm is related to [Paraashar and Saurabh](https://arxiv.org/abs/2611.06451). The cuts here may be non-affine, nested and have alternating signs. The argument does not assume a bound on their norms.

## 5. Why the added hypothesis fails for arbitrary signs

For $m\ge2$ let $y$ be $2m$ bits, $z$ an additional bit, and $u$ a vector of $r=\lceil\log_2 m\rceil$ controls. Write $J=\mathbf1_{\{u=0\}}$, $\delta=2^{-r}$ and
$$
 b(y)=(-1)^{\sum_{j=1}^m y_{2j-1}y_{2j}},\qquad
 f=(-1)^z[1+J(b-1)].
$$
Each pair factor has four Walsh coefficients of absolute value $1/2$, so $\|\widehat b\|_1=2^m$, $\widehat b(\varnothing)=2^{-m}$ and $I(b)=m$. Consequently
$$
 I(f)=1+\delta m+r\delta(1-2^{-m})\le3 .
$$
The control term follows because all other controls must vanish and the data sign must equal $-1$.

All $z$ edges change the output. Parallel $z$ edges are linked by squares, and every other changing edge shares a square with a $z$ edge. Thus there is a single class. The sign is balanced and $\mu=1/2$. The coefficients nonempty on the data bits alone, allowing arbitrary control labels and also including $z$, contribute $2^m-2^{-m}$ to the spectral norm since $\|\widehat J\|_1=1$. Therefore
$$
 R=\tfrac12\log_2(1+\|\widehat f\|_1)\ge m/2.
$$
The ratio $R/I$ diverges. This is a failure of the added condition for the canonical decomposition, not a counterexample to the entropy conjecture. In fact the Fourier entropy is bounded here. The labels with nonempty data have mass at most $\delta$ and magnitudes $2^{-m-r}$, contributing at most $2(m+r)\delta$. The nonempty control labels with empty data have magnitude $\delta(1-2^{-m})$, contributing at most $2(r+1)\delta$. The remaining single label contributes at most $1/\ln2$.

There is a further limitation on any reduction to a single square class. Multiplying any sign by one fresh input character makes it balanced with a single class, preserves entropy and adds one unit of influence. Taking a product of $q$ independent copies before multiplying by this character gives $qH$ and $qI+1$. Hence an upper bound $H\le C I$ even just for single-class balanced signs would imply the full conjecture, by division by $q$ and passage to the limit.

## 6. Tests

[cuts.py](cuts.py) integrates the edge increments on a fixed spanning tree and verifies the result on **every** edge of each tested cube. It verifies the laminar and linear identities, pruning at every distinct threshold and the influence sum. For the allocation it tests the equivalent inequalities obtained by considering labels whose neighbors avoid a given subset of classes. For a fixed set of allowed classes this family is the largest family supported there. All class subsets are tested through dimension four and on selected larger examples. The entropy comparison is a floating-point diagnostic. See [cut-checks.txt](cut-checks.txt) for counts. No finite test is used to justify an unbounded-dimensional claim.
