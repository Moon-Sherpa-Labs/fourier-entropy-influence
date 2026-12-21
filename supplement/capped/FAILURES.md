# Failures, corrections and evidence

## 1. Losing the averaging weight changes the sign

In the small-energy part of [COMPARISON](COMPARISON.md) the discarded step was
$$
       \mathbb E_{w,r}\psi[-\ln(2\alpha_{a'})]\le0 .
$$
The unconditional version with constant $\psi=1$ is correct. For the indicator on three bits missing only $111$, take the bit split with four and three points. Then $\alpha=(4/7,3/7)$, $e_i=1/7$, $p_0=7/8$ and each of the seven other spectral masses is $1/56$. The pair containing the empty label has mass $25/28>7/8$. Consequently $x=\ln((7/8)/w)<0$ there, and even for the linear penalty the proof weight is zero on this pair. The three other pairs each have mass $1/28$, $x>0$ and $r_- =1$ because the full four-point section has no nonempty coefficients. Thus the weighted term is
$$
                 (3/28)\ln(7/6)>0 .
$$
The proof now centers the expression and estimates the weighted remainder. [The recorded run](comparison.txt) finds 1,954 positive occurrences across the specified tables and coordinate choices. This is a different calculation from the [earlier three-bit audit](../reconciliation/TRACE.md), where the adjacent pair has standard influence one and the angular factor is $9/8$.

## 2. Weighted conditional costs cannot simply be added

Dropping the last term of [COMPARISON (5)](COMPARISON.md) fails even for a law on three labels with masses $1/2,1/4,1/4$ at the empty label and two singletons. Use weight one at the empty label and zero elsewhere. The comparison would require $(3/2)^2\le2$.

There is also an **actual indicator** and an admissible smoothness class example. In four bits take the set of weights zero and one. Then $\mu=5/16$, $p_s=(5-2|s|)^2/80$ and $L_0=0$. Put $\epsilon=1/100$, $\phi(x)=\int_0^x(\epsilon-t)_+\,dt$ and use the chord weights from COMPARISON. The weight at zero is $\epsilon$. Its contribution to the left side minus the uncorrected right side is
$$
       p_0\epsilon\ln\big((5/16)(34/25)^4\big)>p_0\epsilon/20 .
$$
Indeed the rational factor is $83521/78125>20/19$ and $\ln t\ge1-1/t$ for $t\ge1$. Each other $L_s>\ln2$, so its weight times $\ln(1/p_s)$ is at most $(\epsilon^2/2)(1+\ln(16/5)/\ln2)<3\epsilon^2/2$. Discard their nonnegative contributions on the left. The violation is greater than $p_0\epsilon/20-3\epsilon^2/2=1/160000$. The separate check verifies these rational comparisons and gives [the numerical gap](erase.txt). The positive correction used in the proof is an upper bound, with no claim it is optimal.

## 3. Pattern and partition failures

* [CUT §2](CUT.md) gives a parity partition violating the cut inequality without the first-match rule. Its §4 and [the recorded checks](cuts.txt) show the average deficit can **increase** under first-match partitions. In five bits the two pieces use probabilities $1/8$ and $7/8$ and the increase is $3/4-h_2(1/8)$. This does not show that every choice of code fails.
* [DISJOINT §3](DISJOINT.md) and [the capacity record](disjoint.txt) disprove keeping the exact exterior laws with arbitrary overlapping patterns. In the positive-deficit four-bit example the total supply available for an event of probability one is only $13/16$. This does not contradict the more flexible [coupling with a divergence budget](RESIDUAL.md).
* In [OBSTRUCTION §2](OBSTRUCTION.md), a bound conditional on a compatible outer output word cannot be averaged over all words. The initial draft stops at this problem. An explicit strict counterexample is given there in the corrected proof. The repair uses the volume sum of disjoint subcubes. The weaker proof used $64/(64+r)$ before the sharp single-restriction analysis. The coefficient in the partition conclusion itself is not asserted sharp.
* A direct nonnegative coefficient proof of the three-variable scalar inequality in [OBSTRUCTION §1](OBSTRUCTION.md) failed in unsorted coordinates. At endpoint signs $(+,-,-)$ the independent degree-two Bernstein coefficient at $(2,1,1)$ is $-1/2$ for the expression $4(3\sum_i z_i p_jp_k-MZ)$. Negative coefficients are inconclusive about the sign of the function. The checker also orders $z_1\ge z_2\ge z_3$, substitutes the three successive gaps and $1-z_1$, and homogenizes to degree four using their sum one. It expands the same expression in all eight sign choices, obtaining 280 nonnegative integer coefficients including 42 zeros. The written proof uses direct scalar inequalities.

These are failures of specific proof steps. No counterexample to universal FEI was found.
