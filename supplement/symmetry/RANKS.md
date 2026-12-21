# A finite comparison for independent ranks

This is an independent calculation for the ideal experiment in [GEOMETRIC](GEOMETRIC.md). Here a rank is either retained **in full** or resampled. The bit-noise model used to prove the result for actual cube inputs is different. Its same-winner limit agrees after the substitution in §2.

Give $m\ge1$ indices independent continuous uniform ranks. Keep each rank with probability $b\in[0,1]$ and redraw the other ranks independently. Let $P_m(b)$ be the probability that the same index has the smallest rank before and after. Then
$$
           P_m(b)=\sum_{j=0}^m q_j b^j,\qquad
 q_0=1/m,\quad
 q_j=\frac{m-1}{m}\prod_{i=0}^{j-1}\frac{m-i}{2m-1-i}\quad(j\ge1). \tag{1}
$$
## 1. Proof

Condition on a set of $r$ unchanged indices. The probability a common index wins at both times is $r/(2m-r)$, by comparing all $2m-r$ independent ranks. The chance that a private rank wins at both times is $1-2r/m+r/(2m-r)$ by inclusion-exclusion. Conditional on this latter event, each private winning index is uniform and the pair is independent by the separate permutation symmetries of their two lists. Thus the same-index probability is
$$
  F(r)=\frac{r}{2m-r}+\frac{2(m-r)}{m(2m-r)}
                   =\frac{2m-2}{2m-r}-1+2/m .
$$
At $r=m$ there are no private winners, and the formula agrees. Average over the binomial number of retained indices. Expanding $(1-b)^{m-r}$, the coefficient of $b^j$ is $\binom mj\sum_{r=0}^j(-1)^{j-r}\binom jr F(r)$. At $j>0$ only the rational term survives and
$$
  \sum_{r=0}^j\frac{(-1)^{j-r}\binom jr}{2m-r}
     =\int_0^1 x^{2m-j-1}(1-x)^j\,dx
     = \frac{(2m-j-1)!\,j!}{(2m)!}
$$
by expanding or by integration by parts. This gives (1). The numbers are nonnegative and sum to one by $P_m(1)=1$.

## 2. Comparison of limits

For every fixed $j\ge1$, $q_j\to2^{-j}$ as $m\to\infty$. This is a probability law, so the limit of $P_m(b)$ is $b/(2-b)$. In GEOMETRIC, a winning word has to agree in its first approximately $\log_2 M$ binary positions to remain a top candidate at both times. The proof there gives the same limiting probability with $b=e^{-as/2}$. It controls the dependencies and the noise on the remaining bits, which the present calculation omits.

For a finite set of **binary** words with ties broken by index, the coefficient of $b^j$ under whole-word retention instead equals the sum, over all winning-index indicators, of the squared Walsh coefficients whose label meets exactly $j$ word blocks. Expand the indicators orthogonally and use that a nonconstant character averages to zero when any occupied block is independently resampled. This identity is checked by direct enumeration in [the rank tests](rank_checks.py). At finite word length those probabilities can differ from (1) because discrete ties can change the index probabilities.
