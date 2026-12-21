# Scope and failures

## 1. One weight condition cannot cover all signs at bounded cost

Take $m=2^k$ disjoint groups of $k$ bits and the OR of their ANDs. Write $a=2^{-k}=1/m$, $p=(1-a)^m$ for the probability of the all-false output of the OR. Its sign version has
$$
      V([km])=4p(1-p),\quad
      \mu_i=2a(1-a)^{m-1},\quad
      \|\mu\|_2\le2\sqrt{k/m}.
$$
Indeed a flip matters precisely if all other bits of its group are true and every other group fails. As $p\to e^{-1}$ the required $K$ in [HITS](HITS.md) for $b_i=\mu_i$ diverges already at the full set. The same family forces $\sum_i\mu_i\ln(1/\mu_i)/I=\ln(1/\mu_1)\to\infty$, obstructing the edge-magnitude method of [ADDITIVE](ADDITIVE.md). On a single exception in dimension $n$ the corresponding quotient is $(n-1)\ln2$.

Even allowing arbitrary larger $b_i$ with $B\le c I$ at fixed $c$ cannot rescue (1) of HITS with fixed $K$. On the half of the coordinates with smallest budgets, each is at most $2B/(km)$. These coordinates meet at least $m/2$ groups. Enlarge the allowed conditioning information by resampling just one selected coordinate from each of $m/2$ different groups and keeping everything else fixed. In the two copies a selected group fails on both words with probability $1-3a/2$, by inclusion-exclusion. Other groups fail with probability $1-a$. The hit probability of this smaller set is therefore
$$
   4[p-(1-3a/2)^{m/2}(1-a)^{m/2}]
                    \longrightarrow4(e^{-1}-e^{-5/4})>0 .
$$
The norm of its budgets is at most $2B/\sqrt{km}\le4c\sqrt{k/m}\to0$. These signs obey [FORMULAS](FORMULAS.md) by their disjoint structure. They refute the sufficient condition as a uniform method. They give no disproof of FEI. The earlier [translation-price obstruction](../walkprices/EXAMPLE.md) concerns a separate class of optimized bounds.

## 2. Two transitions can already cancel on most changing edges

Order the $n$-bit vertices by the integer score $x=0,\ldots,2^n-1$ in binary, an affine function of sign inputs. Put $m=2^{n-1}$, $n\ge2$, and change the sign just at $x=m$. The threshold at $x\ge m$ has influence one. At $x\ge m+1$ the boundary loses the incident edge in the highest bit and gains $n-1$ lower-bit edges, so its influence is $1+(n-2)/m$. Their product has $I=n/m$. The two boundaries share exactly $m-1$ undirected edges, and (4) of [THRESHOLDS](THRESHOLDS.md) deducts $2(m-1)/m$ from the sum. Thus the ratio of the sum to actual influence diverges. For $n=3$ this gives $1+5/4-3/2=3/4$. It is a distinct calculation from the [historical three-bit correction](../reconciliation/TRACE.md).

## 3. Formula and mixture pitfalls

* Feeding the same fair bit twice to AND yields that bit with zero excess. Treating the inputs as independent predicts $1/4$, since independent AND has total influence one and variance $3/4$. The older [formula failure](../sampling/FAILURES.md) uses a product gate.
* In [NESTED](NESTED.md) the mixture on nonempty labels weights each row by its variance as well as its original probability. A constant and a dictator in equal proportions give all conditional mass to the dictator. Equal weights on the positive sets of $n$ distinct dictators give entropy $\ln n$ on nonempty labels with zero individual entropies. These positive sets fail nesting.
* The obsolete active-pair comparison in [the previous proof](../sampling/EXCESS.md) runs in the wrong direction. The [corrected proof with explicit counterexample](EXCESS-REPAIR.md) retains the leading signed term. All uses in this folder take the corrected route.

## 4. A signed array and an infinite measure

In [SCALES](SCALES.md), the real parts of cross inner products need not give probabilities. In the two-dimensional real analogue with input $(1,2)$ and the normalized two-point Walsh transform, the two output components are $(3,-1)/\sqrt2$. The first input contributes cross term $-1/2$ in the second output. Both margins are positive. The proof bounds crossings in absolute value before constructing a separate increasing-quantile coupling.

In [PHASES](PHASES.md) the ordinary measure has infinite mass near zero. Including the empty-label **mass** under that measure would give infinity even at a constant. The conditional experiment uses only nonempty labels. The empty-label entropy is integrated separately. For ordinary phases, translating the height leaves every squared spectrum unchanged. For logarithmic phases the condition $\mathbb E h=1$ is needed to interpret them as probabilities.
