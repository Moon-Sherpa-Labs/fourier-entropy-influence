# Fourier entropy and influence on the Boolean cube

*Uniform biases, cutoff limits, and counterexamples*

**Published by [Austin Archuleta](https://orcid.org/0009-0000-5698-7113) · Moon Sherpa Labs**<br>
B.S. in Civil Engineering, The University of Texas at Austin

[**Read the paper**](paper/Archuleta-Fourier-Entropy-Influence.pdf)  ·  [Zenodo](https://doi.org/10.5281/zenodo.25505739)  ·  [Research supplement](supplement/README.md)  ·  [Reproduce the checks](verification/README.md)  ·  [Cite](CITATION.cff)

---

How much information is in the squared Fourier coefficients of a Boolean function, compared with the expected number of single-bit flips that change its value?

[![Cube with four crossing edges next to four equal squared Fourier coefficients](paper/cube.png)](paper/Archuleta-Fourier-Entropy-Influence.pdf)

*One example, two ways to count.* The sign is negative at 000 and 001. Its four crossing edges give $I=2(4)/8=1$. The four occupied frequencies carry mass $1/4$ each. Their entropy is two bits. The edge between the negative vertices contributes zero to influence.

## The main result

For nonconstant Boolean signs on at most $n$ inputs, write $C_n$ for the largest ratio of Fourier entropy in nats to total influence. Let $M_n$ be the largest normalized average of the logarithmic weight defined on page 3, using independent uniform biases. The paper proves

$$
M_n \le C_n \le M_n+2+\frac13+\frac15+2\ln(3/2)< M_n+3.345 .
$$

**The universal upper bound remains unresolved.** A dimension-free bound on either sequence would bound the other. The reduction fixes a single distribution of input biases and identifies the average that still needs controlling.

## A reader’s guide

| Pages | Question | Supporting work |
| --- | --- | --- |
| 2 | Why does the factor $9/8$ fail for one edge count and hold for an angular comparison? | [Exact correction](supplement/reconciliation/TRACE.md) |
| 3–8 | How does the three-dimensional ball enter a Boolean problem? | [Ball integral](supplement/interior/BALL.md) · [Uniform biases](supplement/interior/RATE.md) |
| 9–10 | When can the dimension supremum and cutoff limit be exchanged? | [Retention](supplement/interior/CUTOFF.md) · [Amplitude](supplement/leveled/LIMITS.md) · [Zero error](supplement/leveled/ZERO.md) |
| 11 | Why can a product of thresholds have more spectral entropy than the sum for its factors? | [Fourteen-bit example and cancellation](supplement/curvature/TRANSITIONS.md) |
| 12–13 | What is supported by an analytic proof, a finite certificate or a stored search? | [Symmetric signs](supplement/curvature/AUDIT.md) · [Small cubes](supplement/extremal/SEARCH.md) · [Lower bound](supplement/PROOF.md) |

The [Friedgut–Kalai problem statement](https://teorth.github.io/optimizationproblems/constants/71a.html) gives the broader context. The supplement includes discarded arguments and counterexamples. Claims in bits and nats differ by a factor of $\ln 2$. Each note specifies its convention.

## Reproduction

From the repository root with Python 3.11 and its standard library, run the following commands one at a time.

~~~sh
python3.11 -B -W error supplement/interior/replay.py --certificates
python3.11 -B -W error supplement/replay.py
python3.11 -B -W error supplement/extremal/replay.py
~~~

The first command compares 104 outputs, including the threshold certificates. The second checks a separate monotone lower-bound construction at two precisions and a rounding diagnostic. The third rechecks preserved small-cube records. The large sweeps are not repeated by these commands. See the [verification guide](verification/README.md) for scope, outputs, integrity checks and paper build instructions.

## Citation and rights

Austin Archuleta. *Fourier entropy and influence on the Boolean cube.* Moon Sherpa Labs. Version 1.0, 21 December 2026. Zenodo. [doi:10.5281/zenodo.25505739](https://doi.org/10.5281/zenodo.25505739) · [BibTeX](citation.bib)

© 2026 Austin Archuleta. The text, original figures and data are licensed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Standalone programs are licensed under the [MIT License](LICENSE-MIT.txt). Cited works retain their own terms. See the [source acknowledgments](supplement/PROOF.md#9-sources-and-verification-record) for the composition construction.
