# Audit and discrepancy ledger

## Input edge convention

**Incorrect statement in a progress update.** “It counts each internal edge once and each boundary edge twice in total influence.” That sentence incorrectly conflated the auxiliary count with influence.

**Correct statement.** The integer $e(A)$ counts each unordered edge inside $A$ once. The sum $nk$ of vertex degrees over $A$ counts each such edge twice and each boundary edge once. The oriented disagreement count $N I(f)$ counts every internal edge zero times and each boundary edge twice. Thus $I(f)=2(nk-2e(A))/N$. On two adjacent vertices of $Q_3$ the incorrectly combined count gives $9/8$, whereas both direct flips and the Fourier calculation give $1$. See [the full calculation](NORMALIZATION.md) and [its saved checks](records/normalization.txt).

**Later trace.** The same fraction in the Gap audit is the valid angular multiplier $(3/4)/(2/3)$ for any nonconstant sign. See [the two calculations](../reconciliation/TRACE.md) and [the unpruned regression](../reconciliation/trace.txt). On three bits the incorrect count fails on 188 signs. All 256 signs, including all discarded cases, were checked against the saved bins.

**Impact.** Section 1 of [PRUNING](PRUNING.md) already contained the correct identity before the correction. The screen scaled influence by $N^2$ and used $2N(nk-2e)$. The original direct sweep used $2N$ times the measured number of undirected changing edges. I preserved that implementation in [the baseline](baseline/direct-before.cpp) and the original compressed output in records. The strengthened [direct code](direct.cpp) additionally compares the weighted sum of squared Walsh numerators with the measured edge count on every table. It checks the sum of squared numerators against $N^2$ too. The decompressed output streams agreed byte for byte at each dimension from zero through five. The strengthened output is saved separately in strengthened. This is a reporting error, with no detected change to a search decision.

Hashes before adding the normalization checks are given here to distinguish the files.

| File | SHA-256 |
|---|---|
| PRUNING.md | 7abfeb8b8bc35a2bb4109b87b5c5a666077bde204bccbc2e941b2c1d73b117e4 |
| screen.py | b12036aa11b3e98ece92002ef58498f53db55a03d7bb238de4329834ce472f5b |
| baseline/direct-before.cpp | d927c8f67448f073265ce672989dd28339ce55402402e9fd9ffa363dbf883a8f |
| six.cpp | e1f00c9d0c207dff22d615eeceac542a0e43397ee23e8787ce75a881d74dbace |

## Candidate coverage and arithmetic

Preliminary counts were exploratory. After writing the derivation, I regenerated the screen, preserved its decision ranges and scored the tables by a separate algorithm. The interval verifier checked 1,395 possible size and edge bins, including two exact comparison ties. Both were retained. Through five bits, no difference was detected in the retained masks, number of discarded tables in any size class or maximizers between the direct and screened runs. At six bits the screened lists generated in two ways agreed byte for byte. The direct checks at six bits covered every minority set of sizes one through six. No direct claim about all $2^{64}$ six-bit tables is made. Full coverage of the six-bit result depends on the proved inequalities and the finite implementations. See [SEARCH](SEARCH.md) for exact scope and [the counts](records/verification.txt).

## Two separate failures while testing interference

These arose in the example of [INTERFERENCE](INTERFERENCE.md), outside the pruning calculation.

1. At $m=2$ the origin and one non-origin Walsh value are both $2$ in the integer numerator table. A preliminary dictionary construction overwrote the multiplicity of one of those entries. The correct table has ten occurrences of $2$ and six of $-6$. The repaired program accumulates coincident counts. The isolated formula before that repair would have reported nine occurrences of $2$.
2. A preliminary check also assumed the entropy change was positive at both $m=2$ and $m=4$. At $m=2$ it is negative. The two signs of the changes were then checked by integer powers and the small negative example was retained in [the record](skew-checks.txt). The family proof concerns the limit through even $m$.

These corrections and the negative test are intentionally included in the snapshot.


## Incorrect arguments about the edge bound

The following pitfalls affect the interpretation of the extremum.

* One preliminary argument reversed the internal-edge extremum in its explanation. Binary initial segments **maximize** internal edges. At $k=2$ in the square the initial pair has one edge and a diagonal pair has zero. The upper bound controls $e$ from above and the boundary from below.
* A second argument inferred a uniqueness claim from the recursion. For example the pair of vertices $0,2$ in binary order on $Q_3$ attains the same maximum as $0,1$ and is neither that initial segment nor its complement. The equality criterion in §2 of PRUNING does not require a fixed initial segment.
* It said lower influence increases the denominator. The denominator is exactly $I$ and decreases when $I$ decreases. The sign of the derivative of the **whole ratio** in §3 determines the decision. At a fixed size, more internal edges mean smaller influence and a larger upper bound on the ratio.

## Degenerate one-bit move

An initial test of the relocation identity expected at least one nonoptimal example at each dimension. At one bit the benchmark $C$ is zero, and for any fixed ternary support every signing has the same entropy. All nine one-bit ternary tables maximize the score on their own support. The test now expects zero negative moves there and requires examples of negative moves at two and three bits. See [the saved counts](records/moves.txt).
