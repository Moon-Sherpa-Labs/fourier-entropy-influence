# Research log on the dimension-free bound

Work in progress. All probability laws come from real sign functions on finite uniform cubes unless a section explicitly drops that assumption. No candidate below has closed the universal argument.

## Proved reductions retained

1. [Correlated integer approximation](../UNIVERSAL.md). For every sign $f$, finding an integer-valued nonzero $g$ with normalized inner product at least $1/2$ and $\deg g+\log_2\|g\|_2\le K I(f)$ would give $C=2K$. In the other direction $K=3+3C/2$ suffices. The rounding argument was checked on every four-bit sign. This criterion allows scaling.
2. [Binary precision and affine cells](PAIRING.md). A unimodular incidence calculation gives a partial sum bound and a matching at each precision. It pairs counts. An entropy bound follows using conditional uniform mean degrees. The quotient in this bound can diverge on odd majority.
3. [Extremizers and erasures](RELAXATION.md). If a sign maximizes $H/I$ in its dimension, its dual total correlation $D$ is at most $(2/\ln 2) I$. An inequality $D\ge\epsilon H-BI$ on just these extremizers with fixed $\epsilon>0$ and $B<\infty$ would prove the conjecture with $(B+2/\ln 2)/\epsilon$.
4. The one-sided small-coefficient tail in Section 5 of the precision note suffices by applying it to products of independent copies. This uses concentration in probability, without uniform concentration rates across different functions.

## Failed approaches and limits

### A direct exponential moment

Integer derivatives give $\sum_S|\widehat f(S)|\le \mathbb E_p 3^{|S|}$. Exponentially weighting the degrees can be far too expensive. A parity on $2^r$ bits activated by $r$ positive controls has influence tending to one, entropy tending to zero and exponential moment at least $2^{-r}3^{2^r}$. Details are in [Section 4](../UNIVERSAL.md).

### Exact interpolation with a bounded number of copies

Section 3 of the earlier note proves a sufficient analytic estimate using an integer-valued polynomial in a new variable. Sections 5-7 prove that for each prescribed finite limit $M$ on the number of copies there are functions for which even the best such estimate at every $m\le M$ is arbitrarily expensive relative to influence. The limiting estimate is good on those same functions. The functions depend on $M$. This obstruction does not apply to the correlated approximation criterion.

### Multiplicity in estimates for mixed derivatives

Let $w_T=\sum_{S\supseteq T}p_S$. For nonempty $T$, the face derivative is a multiple of $2^{1-|T|}$, so $|\widehat f(T)|\le 2^{|T|-1}w_T$. Summing $w_T$ over $|T|=k$ charges each $S$ exactly $\binom{|S|}{k}$ times. Even a tiny spectral tail can therefore dominate the estimate. The activated parity above has bounded influence and its $k=2$ sum tends to infinity. Taking products does not justify replacing the tilted degree by its ordinary mean.

### A low-degree mass comparison without degree weights

For $r\ge1$ let $b_S$ be $2^r\widehat f(S)$ reduced to the nearest representative in $[-1/2,1/2]$. A bound forcing a constant fraction of $\sum b_S^2$ to have degree at least $cr$ is false. On odd majority, take $n$ of order $2^{4r}$, so every coefficient has magnitude below $2^{-r-1}$ for large $r$ by the formula in the precision note. There is no wraparound. The Fourier mass at degree $2k+1$ equals
$$
\frac{2b+1}{2k+1}\bigg(\frac{\binom{2b}b}{4^b}\bigg)^2
\frac{\binom b k^2}{\binom{2b}{2k}},\qquad n=2b+1.
$$
Use $\binom b k^2/\binom{2b}{2k}=\binom{2k}k\binom{2(b-k)}{b-k}/\binom{2b}b$ and the two-sided central binomial estimate $\binom{2j}j\asymp 4^j/\sqrt{j+1}$. For $k\le b/2$ the mass is $O((k+1)^{-3/2})$. For larger $k$ it is $O(1/(b\sqrt{b-k+1}))$. The tail beyond $cr$ is therefore $O_c(1/\sqrt r+1/\sqrt b)$, which tends to zero. This does not refute a comparison with the first moment of degree.

### The normalization of a derivative matters

A suggested lower bound $2^{r-1}$ on the squared norm of every nonzero centered Fourier residue with integral mixed derivatives up to order $r$ fails. On $n$ signs put $g=2^r\mathbf1_{\{x=\mathbf1\}}$. All those derivatives are integers and each coefficient is $2^{r-n}$, but the squared norm is $2^{2r-n}$. Taking $n$ large breaks any positive dimension-free lower bound on that norm alone.

### Power bounds for adjacent Fourier coefficients

For a fixed $\beta>0$, a proposed power bound replacing a logarithm by $(p_A/p_{A\cup\{i\}})^\beta$ can be much too large even for signs. Let an address $y$ have $r$ bits, $r$ even, $m=2^r$, and let $x_y$ be one of $m$ data signs. On an additional fair selector $z$, output $x_y$ when $z$ is positive and output $h(y)$ otherwise. Take $h(y)$ to be the product over disjoint pairs of a sign taking one value on exactly one of the four pair inputs and the opposite value on the other three. Its Fourier magnitudes are all $m^{-1/2}$. For every address-only set $A$ and each data index $i$, $p_A=1/(4m)$ and $p_{A\cup\{i\}}=1/(4m^2)$. These pairs alone contribute $m^\beta/4$ to the sum of $p_{A\cup\{i\}}(p_A/p_{A\cup\{i\}})^\beta$, whereas influence is at most $r+2$.

### Necessary law tests are insufficient

The artificial probability laws in [Section 3](RELAXATION.md) pass a collection of entropy, denominator and projection tests, but violate parity of crossing edge counts. They have no realization by signs. In particular their divergent entropy ratios disprove the sufficiency of the relaxation only.

## Open steps

* Can one combine the low dual total correlation of an extremizer with simultaneous constraints on the signs of its Fourier coefficients? For every nonempty $T$ the signs must satisfy $\sum_S \widehat f(S)\widehat f(S\triangle T)=0$. Together with Parseval these equations are equivalent to $f^2=1$.
* The first-moment variant of the modular estimate would suffice. For integers $r\ge1$, a uniform inequality $r\sum_S\operatorname{dist}(2^r\widehat f(S),\mathbb Z)^2\le B\,4^r I(f)$ implies $H(f)\le2B I(f)$ by the tensor argument, using $r$ just below $mH(f)/2$. No proof is known in this work.
* The experiment in pairs.py also tests a stronger simultaneous matching involving the individual exponents $d_S$. Finite checks do not establish this upgrade. Neither manuscript relies on it.


### New failure after the initial log

A sharp degree projection followed by rounding its face derivatives cannot satisfy the proposed estimate for every sign. See [the conditional bound](DERIVATIVES.md) and [the obstruction](SHARP-CUTOFF.md). Two failures are distinct. First, comparing the derivative error to the original derivative can blow up exponentially because the same high label has many subsets. Second, the actual error to the nearest lattice point can itself grow exponentially, even on typical labels. This second failure holds for each fixed finite cutoff factor $L>1$, with the counterexample chosen after $L$. For the separate factors in that construction, Section 3 of the earlier note still supplies approximations at bounded cost. No contradiction with the conjecture results.
