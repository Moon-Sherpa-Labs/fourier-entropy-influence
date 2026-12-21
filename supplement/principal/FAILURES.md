# What failed, and where the estimates stop

## Conditional spectra and grid examples

* The earlier [conditional calculation](../lattice/FACES.md) omitted the log of the reciprocal event probability because it normalized the conditional spectrum. Using that answer for the [original masses](FIBERS.md) misses **two nats** in the asymptotic optimum. Neither result is a global counterexample. In the new example the part of the energy inside the selected family is negligible.
* The uncut tilted product in [BAND](BAND.md) exceeds height one after the intended scaling. At the all-positive input $\ln U=n\ln(\sqrt{1-p}+\sqrt p)\sim\sqrt{nd_0}$, larger than $d_0+w_0$. Also a worst-case rounding estimate without a support probability leaves a term of order $n\delta^2$ measured against $q_0$ of order $e^{-2d_0-2w_0}w_0/\sqrt{d_0}$. That estimate cannot justify the approximation. The proof clips first and keeps the support factor.
* The finite grid data are far from the limit. At $n=1024$, the constructed mean degree is $63.174613$ against a target of $34.657359$, and the partial ratio is $3.2824483$ against the asymptotic expression $5.3859617$. The relative second moment is still $1.8349598$. The [full table](band.txt) includes every size tested. Decimal agreement on the rounded tables is a diagnostic. The proof takes $n\to\infty$ analytically.
* Bounding each affine cell separately using its mass can lose the identity of the Fourier label even after arbitrary linear changes of variables. See [CELLS §3](CELLS.md) and the earlier [construction](../channels/FLAT.md).

## Real and Boolean comparisons

* An additive constant at control price $2a$ fails for arbitrary real control functions, even nonnegative ones with spatial clipped loss zero. [LOWER](LOWER.md) proves a growing discrepancy. The lower example uses a layer of varying amplitudes. A constant-sized error is possible for signed indicators. Merely bounding the support of the varying-amplitude table by the same event and normalizing as if it were flat loses a factor.
* Combining the two ends of a symmetric degree profile **after** applying the increasing scalar cutoff would double the main spatial term. [TRANSFER §2](TRANSFER.md) adds the operators first. The order-of-magnitude lower proof uses two successive limits. The finite Gaussian quadrature at $s=5$ is nonmonotone across the reported $d$ and the limiting integral, and at $s=10$ it is still far from the limit. See [the transfer record](transfer.txt) and [the indicator record](sharp.txt).
* For the indicator example the first Laplace moment tends to zero. The inequality $\mathbb E Z\le e+\sqrt{\mathbb E Z^2\Pr(Z>e)}$ then gives no lower bound. On $Z\le e$ use $Z\le\sqrt e\,Z^{1/2}$ instead. The lower moment has the same $1/\lambda$ order. Likewise a total variation error known only to be $o(1)$ would not preserve the event. [SHARP](SHARP.md) uses $O(d^{-3})$. The finite tests include all centers equal, forcing failure of an approximately disjoint description, with total variation $2/3$ for three copies. These are deliberate stress cases. The limit uses translations chosen by averaging.
* For the counting charge it is tempting to average section losses to control the data marginal by convexity. The function $x\ln_+(1/(c x))$ is strictly concave on $0<x<1/c$. For $c=1$ mixing values zero and one equally gives positive loss at their mean and zero average loss. Even the entropy of the nonempty data flag divided by $I_x$ can diverge. Make the output a dictator only on a control event of mass $p$, and constant elsewhere. Then $V=I_x=p$ and $h(p)/p\to\infty$. [BOOLEAN §5](BOOLEAN.md) charges this flag using a signed indicator on two data copies and retains the control degree.

## The scalar induction

* Removing the entire corrective factor from the **unpowered** convolution in [NOISE](NOISE.md) fails. Set $\lambda=0$, $s=1$, $z=h=0$, with $0<\delta<1$. By (10) the coefficient of $w^2$ is $(1-\alpha)\alpha^2 U_{zzzz}(\alpha,0)/(2U(\alpha,0))>0$. To check the sign, write
$$
 U(S,z)=\int_0^\infty
  \frac{e^{-r}}{\sqrt{1+4Sr/L^2}}\,
        \exp\left(-\frac{r z^2}{L^2+4Sr}\right)dr .
$$
This follows by integrating the elementary exponential representation of $K_L$ against the Gaussian. The fourth derivative at zero of $e^{-a z^2}$ is $12a^2$. Integration is justified by the exponential tail. Equal small splits are admissible at this parent and make the ratio exceed one. At $L=4$, $\delta=1/16$, $w=.02$ the computed excess is about $5.50\cdot10^{-8}$ in [the record](noise.txt). This sign failure is proved by the expansion, independently of that numerical value.
* The first correction gives an exponential factor that can grow at fixed positive noise. In [POWER](POWER.md) the new exponent $1-\delta$ on the convolution cancels the leading square from optimization over the unequal splits. The smaller integrated correction is still used. Nothing here certifies that the parameters in [the finite tests](power.txt) are admissible choices uniformly. The proof uses existence by inequalities with uniform constants and an ordered choice of parameters.

## The attempted reduction to bin masses

[WIDTH](WIDTH.md) shows why discarding the structure between amplitude bins is costly. A uniform bound on that remainder would imply the original FEI inequality. The equality test (2) there is an equivalent question. It cannot count as a solution.

A version of the construction using only copies of a two-bit flat sign, permutations and character padding fails to fill the prescribed **unit** bins in natural logs. With that two-bit base the total surprise is always an integer multiple of $\ln4>1$. An interval of $N$ consecutive integer bins can then meet at most $N/\ln4+2$ of the possible values. The old attempt would lose a fixed proportion even as the interval grows. A three-bit one-exception sign supplies irrational residues. See [both finite variants](width.txt). With $M=256$ the respective normalized interval objectives are about $0.632$ and $0.870$, against the padded limit one. The total variation calculation in the proof is for discretized bins.

## Earlier discrepancies and review

The [incorrect internal-edge rule](../extremal/DISCREPANCIES.md), [three-bit correction and distinct angular factor](../reconciliation/TRACE.md), [fourteen-bit failure of adding threshold entropies](../curvature/TRANSITIONS.md) remain unchanged. No small-cube pruning is used here. The written proofs and finite tests make no claim of formal verification, priority or a universal FEI bound.
