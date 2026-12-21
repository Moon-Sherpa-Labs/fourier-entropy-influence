# Rejected shortcuts and limits of the evidence

## Transition audit

* [TRANSITIONS](TRANSITIONS.md) gives a two-bit counterexample to pointwise domination of Fourier probabilities by the sum over transitions. Parity has degree two with probability one, while the two threshold contributions there sum to $1/2$. The singletons cancel. Also $H_{\rm bits}\le M/\ln2$ fails for one threshold on two bits, with values $2$ and $1$. The entropy of the output is a different quantity again.
* The corrected proof compares all profiles with two different whole sums. The diagnostic comparing $H(f)$ with $\sum H(f_r)$ found no violation among the multi-transition cases in [the saved run](transitions.txt). That comparison is unproved here. No acceptance of it is needed. A threshold-by-threshold minimum of two prices was also deliberately avoided.
* The direct checker rejects each standalone price as a route to the factor four. On $n=8,r=3$ the uniform estimate $U(v)$ exceeds $4(\ln2)I_r$. On $n=6,r=0$ the estimate $M(f_r)+R(v_r)$ using the exact $Z_n$ does too. To check each strict excess with integers, write $V=4^n v$, $J=4^n I_r$ and $w_d=4^n\Pr(|S|=d)$. For the first estimate compare $(e\,4^n2^n/V)^V$ with $2^{4J}$. For the second compare
$$
           (e\,4^n Z_n/V)^V
           \prod_{d\ge1}\left(\frac{n^n}{d^d(n-d)^{n-d}}\right)^{w_d}
                 \quad\text{with }2^{4J}.
$$
Both left sides exceed their targets even with $e$ replaced by $\sum_{i=0}^6 1/i!=1957/720$. These are failures of proposed bounds on the prices. Both signs satisfy the desired entropy inequality. [The ledger](switches.csv) preserves every range where either implemented estimate did not certify a nonnegative margin on its own.
* Errors in the initial comparisons included wrong normalizations, a proposed invalid convex combination, reversed inequalities and overly broad intervals. See the [reconstruction](../curvature/AUDIT.md).
* The [historical three-bit count](../reconciliation/TRACE.md) is unrelated to this reduction. An adjacent pair on three bits has influence one and the extra internal edge in the failed expression gives $9/8$. The verified multiplier $9/8$ belongs to a common output angle of $2\pi/3$ in [the extended angular comparison](../variance/ANGLES.md).

## Attempts beyond symmetry

* [The block law](BLOCKS.md) admits a uniform price of $(\ln3)/3$ per occupied coordinate for the actual mean log degree. Applying the same constant **after** Jensen to the log of the mean is incorrect. A three-bit majority times a fresh sign has mean degree $5/2$ and supplies the strict counterexample. The [tests](blocks.txt) check it by integer powers.
* On the two-address-word signs of BLOCKS, replacing the joint entropy of which blocks are occupied by the sum of the individual entropies and retaining the walk charges has unbounded cost per flip for every partition. The Boolean ratio is exactly two bits. This concerns the proposed upper estimate, without any Boolean disproof.
* [BONUS](../variance/BONUS.md) needs two successive compositions for the stated uniform increment. On a dictator its strengthened ratio first decreases from $6.267395\ldots$ to $6.200546\ldots$, then returns to its starting value. Any larger coefficient gives a negative two-step increment on the same seed. The identities permit equality at this seed. They give no numerical upper bound on the sign supremum.
* [Conditioning on Fourier control bits](../variance/FIBERS.md) can charge the scalar total variation to the full data influence for one event. Summing the same charge can lose a factor $2^k$. The [oscillating derivatives](../variance/WAVES.md) refute using just the conditional first moment even on events of probability tending to one. The discrepancy is between quadratic and absolute change on edges. The full sign ratio stays bounded. The [short tests](../variance/fibers.txt) only check algebra and a few finite cases. They are not numerical evidence for convergence at the asymptotic scalings.
