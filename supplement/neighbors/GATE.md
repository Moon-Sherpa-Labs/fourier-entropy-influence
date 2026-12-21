# An exact tail and divergent first moment on a monotone tree

The four-bit sign below gives explicit positive moments and both sides of a weak tail estimate. See also the [angular comparison](../reconciliation/TRACE.md).

## Gate

On zero-one inputs form the integer mask $x$ with bit positions $0,1,2,3$. Output $+1$ at Hamming weight at least three or at $3,12,5$, and $-1$ otherwise. Call this gate $g$. It is increasing and balanced. The Walsh numerators $16\widehat g$ using $(-1)^{x_j}$ are
$$
 (0,-8,-4,4,-8,0,-4,4,-4,-4,0,0,4,4,0,0).
$$
The oriented flip counts are $(8,4,8,4)$ out of 16. Thus $H=3$ bits and $I=3/2$. Form $g_l$ by $l$ layers of $g$ on independent subtrees with $+1$ fed to the next layer as the bit 1. All outputs are balanced. Nonempty spectral labels in each child identify precisely the active set in the parent because the child has no constant term. Squared coefficients therefore multiply, with independent child labels on the active set. Thus
$$
        I_l=(3/2)^l,\qquad H_l=3\sum_{r=0}^{l-1}(3/2)^r=6(I_l-1).
$$
The bit convention at an internal node affects only coefficient signs.

## Sampling a marked direction

Choose a label and one of its members according to [TAIL](TAIL.md). At the root sample the occupied child set $U$ and the child $j\in U$ containing the marked leaf, each pair with probability $p_U/I(g)$. Indeed the child has expected degree $I_{l-1}$, and $I_l=I(g) I_{l-1}$. Conditional on this pair, the selected child is sampled by its own pair law independently of the other occupied children's ordinary labels. Repeating gives independent identically distributed pairs on the path. They can now be examined from the leaf toward the root.

While $U=\{j\}$, deleting the leaf empties that node, passing a multiplier $1/|\widehat g(\{j\})|$ to the next step. When another child is active, deletion leaves that node occupied. The multiplier at this last step is $|\widehat g(U-j)/\widehat g(U)|$. Everything above cancels. If the path ends with no such stop, the constant term is zero. The table gives the following probabilities from the Walsh numerators.

| Event | Multiplier | Probability |
|---|---:|---:|
| Pass | 2 | $1/3$ |
| Pass | 4 | $1/12$ |
| Stop | 1 | $1/3$ |
| Stop | 2 | $1/6$ |
| Stop | 0 | $1/12$ |

For $\beta>0$ the exact moment is therefore
$$
 \mathbb E Z^\beta=\left(\frac13+\frac{2^\beta}6\right)
       \sum_{r=0}^{l-1}\left(\frac{2^\beta}3+\frac{4^\beta}{12}\right)^r.
$$
In particular $\mathbb E Z=2l/3$. This diverges even though $H_l/I_l<6$.

## Sharp order of decay

For any **fixed leaf**, each pass has probability $|\widehat g(\{j\})|^2/I_j(g)=I_j(g)$ and reciprocal multiplier, because $|\widehat g(\{j\})|=I_j(g)$. Conditioning on a fixed leaf factors the chosen sets independently along its fixed path with probabilities $p_U/I_j(g)$ on $U\ni j$. The final multiplier is at most two. To exceed $t\ge2$ the accumulated product of pass multipliers must first exceed $t/2$. The probability of reaching that prefix is at most $2/t$, including an empty set of possible successes. For $1\le t<2$ the bound is automatic.

There is a matching lower bound for the aggregate pair law when $l\ge\lfloor\log_2 t\rfloor+2$. Give each possible pass step its probability multiplied by its multiplier. This is a probability law, with probabilities $2/3,1/3$ on steps $2,4$. In this tilted law the first product exceeding $t\ge1$ occurs by step $\lfloor\log_2 t\rfloor+1$ and is at most $4t$. Every first-crossing path under the original law has probability equal to its tilted probability divided by this product. The paths are disjoint. The next independent step stops with nonzero multiplier with probability $1/2$. Hence
$$
              \frac1{8t}\le\Pr(Z>t)\le\frac2t .
$$
This confirms that even for this bounded-arity family the weak tail exponent cannot be increased. The [address construction](ADDRESS.md) prevents any positive power decay on unrestricted inputs.
