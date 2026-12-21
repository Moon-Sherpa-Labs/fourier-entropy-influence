# What an exact spectral graph cannot do

**Proposition.** Let $n\ge3$. For any Boolean sign with an odd number of negative inputs, the only graph satisfying [the conditional independence assumption](GRAPH.md) is the complete graph. Even the pairwise Markov condition given all remaining sites requires every edge.

Write the truth table in binary coordinates and put $D=\{x:f(x)=-1\}$, $k=|D|$, $N=2^n$. For each binary Walsh label $s$ define
$$
 c_s=(N/2)\widehat f(s)=(N/2)\mathbf1_{s=0}
                       -\sum_{x\in D}(-1)^{s\cdot x}.
$$
If $k$ is odd, every $c_s$ is odd. Since $4$ divides $N/2$,
$$
              c_s\equiv-k+2(s\cdot z)\pmod4,\qquad
                     z=\bigoplus_{x\in D}x .
$$
Here the dot product inside the parentheses is binary. Fix any two coordinates $i,j$ and remaining label $t$, writing the four entries at that label as $c_{uv,t}$. Then
$c_{00,t}c_{11,t}\equiv c_{01,t}c_{10,t}\pmod4$ by expanding the congruence. Conditional independence of the two **spectral** bits at every $t$ requires equality of the squares of these products. An odd integer and its negative differ modulo four, so the products themselves must agree.

This would force the sum of the determinants of the two-by-two Fourier tables over $t$ to vanish. In fact, writing $F_y$ for the two-by-two sign table on the two **input** bits at remaining input $y$, partial Parseval gives
$$
 \sum_t\det\!\left(\widehat f(u,v,t)\right)_{u,v=0,1}
     =\mathbb E_y\det\!\left(\tfrac14 W F_y W\right)
     =\tfrac14\mathbb E_y\det F_y,\qquad
           W=\begin{pmatrix}1&1\\1&-1\end{pmatrix}.
$$
An even number of negative entries gives determinant zero. An odd number gives $2$ or $-2$. The faces partition the inputs, so an odd number of faces have nonzero determinant. Their sum cannot vanish. This contradiction holds for every pair.

The restriction on dimension is needed. At $n=2$, the one-exception sign has four equal spectral probabilities. For $n\ge3$, a single change from the constant sign already forces the complete graph. The [one-change entropy bound](../curvature/CHANGES.md) can still be small. The graph hypothesis is sensitive to exact zeros and arithmetic facts even far below the entropy scale.

## Zeros and insufficient tests

Consider the sign $(-1)^{x_1x_2}$ on two binary inputs. Its label is uniform on two independent bits. Replace each input by the parity of a disjoint group of three inputs. In each group the three spectral bits must be identical, and the two group values remain independent and fair. Every pair is conditionally independent given the other four bits since each value is then determined, even for a pair in the same group. The edgeless graph therefore passes all pairwise tests. Yet the bits of each group are dependent. A path within each group gives a valid global Markov graph. The same statements hold for groups of any size at least three by the same proof. This shows why conditioning only on full complementary patterns would be insufficient in [GRAPH §2](GRAPH.md).

A broader class of examples takes independent products of arbitrary signs on disjoint blocks, then replaces each input by a parity of fresh bits. Within each original block connect one representative per input into a clique, then attach the other copies as a path from each representative. This gives the global property. The law factors as the arbitrary block law at the representatives times equality indicators along paths. For any separating partition each factor uses sites from at most one side in addition to the fixed separator, which proves conditional independence directly. This class also admits a simpler bound by reducing to the original factors. The graph proof needs no such representation.
