# Failed strengthenings, limits and corrections

These examples concern intermediate arguments. None disproves FEI. The negative controls and [output](failures.txt) contain the arithmetic, with additional checks in the individual programs.

## 1. Sampling does not commute with entropy

A fair dictator sampled at two independent inputs gives a constant or signed dictator on the choice bit. Every resulting entropy is zero. The mean law has both label probabilities $1/2$ and entropy $\ln2$. Thus using just the mean entropy of the sampled signs as an upper bound for the entropy of their mixture fails. [BLOCKS](BLOCKS.md) charges the information cost.

## 2. Losing the inactive coefficient

A proposed scalar bound in [HALVES](HALVES.md) omitted the term $s\ln(1+a^2/s)$. Take four symbols, $b=(1,1,-1,-1)$, $s=1$ and $a=33$. On four of the six halves the mean is zero. On the other two halves it is $1$ or $-1$, and every new active term has $\phi=0$ as before. With $\alpha=1/3$, the loss divided by $\alpha$ is
$$
          \phi(33)-\tfrac12(\phi(32)+\phi(34))\ge3+2\ln32>4+\ln8.
$$
This follows by integrating the second derivative bound on $[32,34]$ and $32^2>8e$. Scaling all amplitudes by the same factor scales the expected loss by its square, since the mean total second moments match. The example rejects the scalar claim. It need not occur as that exact pair in a sign table.

## 3. Why a preliminary constant below 4.9 was withdrawn

In (5) of [HALVES](HALVES.md) the subtracted entropy is $H(A)=G+P$. Replacing it by $G$ directly reverses the useful direction. A proposed repair kept the nonpositive term $2\alpha\mathbb E\phi(b)$ in the active loss at unit second moment. In the unscaled bound this gains twice $\alpha$ times the current coordinate correction
$$
    P_j=\sum_{A\ni j}\mathbb E f_A^2\ln(f_A^2/E_j f_A^2).
$$
For the initial law, $\sum_j P_j\ge P$ by tensorization. The gains actually concern different intermediate signs. Even the average $P_j$ can decrease when an earlier coordinate is halved.

Take the following rows on two independent uniform four-symbol inputs, in order $x,y$,
$$
                 (----),\quad(----),\quad(---+),\quad(--++) .
$$
Center each row in $y$, obtaining $z_x$. Take their mean vector $u$. Then $P_y=\operatorname{Ent}_y(u^2)+\mathbb E_x\operatorname{Ent}_y((z_x-u)^2)$. For each row half take $u$ and the outer mean on that half instead. The original value is about $0.146434208$ and the mean over halves about $0.123627382$. The [record](failures.txt) gives the difference as an exact sum of rational log weights and a positive comparison after multiplying by 3,072 and exponentiating. This refutes individual monotonicity. It leaves the aggregate improvement undecided. We use the proved constant below 6.4, paying $V\ln M$ at each stage before its scale factor.

## 4. Three issues with excess

* On a biased dictator with positive probability $1/4$, the label masses are $1/4$ and $3/4$. Its ordinary Fourier entropy in the biased orthonormal basis is positive while the excess is zero. [FORMULAS](FORMULAS.md) uses raw derivatives and omits the empty label in the gate estimate.
* Input disjointness is essential. Put the same fair two-bit sign negative just at zero into both inputs of a product gate. The result is identically one with $D=E=0$. Independent substitution with these marginals would give root variance $15/16$ and influence two, hence $D=17/16$. See the [gate checks](formulas.txt).
* A linear error factor smaller than three in [TWISTS (3)](TWISTS.md) fails on majority of three. Every influence is $1/2$, so the character gain is zero. Linear mass is $3/4$ and the remaining cubic mass is $1/4$.

## 5. Test failures retained

* The initial [large-index check](underflow.txt) evaluated a log after conversion of $2^{-2047}$ to a floating-point zero. The check now reproduces the failure and compares log differences of positive integers. The monotonicity of the variance ratios is checked in rational arithmetic throughout.
* The first scalar test stopped at the false auxiliary assertion $2^{10}>8\cdot4^4$. The intended sufficient inequality for §2 is $2^{10}>8e$, verified by $2^{10}>8\cdot3$ with $e<3$. The repaired test passed.
* A preliminary explanation of the dimension bound in TWISTS quoted a constant $2\ln2$ for the initial integration interval from the estimate $4\ln2\,r I$ on its derivative. That estimate gives $4\ln2$, as used in the saved proof. No conclusion here needs the smaller number.

The earlier [multi-transition audit](../curvature/AUDIT.md), [edge-count correction](../reconciliation/TRACE.md) and [finite search discrepancies](../extremal/DISCREPANCIES.md) remain separate. None of the new estimates uses a minority-set pruning rule.
