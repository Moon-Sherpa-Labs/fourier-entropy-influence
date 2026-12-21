# Discrepancies and limitations for this checkpoint

The [original normalization correction](../extremal/NORMALIZATION.md) and [pruning discrepancy ledger](../extremal/DISCREPANCIES.md) stand unchanged. No proof in this checkpoint uses the pruning bound. This note records further failures, including ones found while deriving the estimates.

## Restriction and moment calculations

* The fractions of selected labels need not depend only on the final free set and the restricted sign. See [TRANSPORT §4](TRANSPORT.md) for the exact three-bit example with final masses $1/10$ and zero. The averaged projection identity remains valid for each fixed order. TRANSPORT uses equal fractions in both children. The later [BOUNDARY](BOUNDARY.md) changes that choice when a pair projects to a singleton.
* The unnormalized nonempty entropy $H_+$ cannot be discarded at the one-bit induction base for fractional selections. For a nonconstant one-bit sign with fraction $m=1/2$, the logarithmic part of $P$ in BOUNDARY is $\beta m\ln m$. After subtracting $\beta m\ln(1/m)$ from $H_+-\beta m\ln m$, the residual is $m\ln(1/m)=(\ln2)/2$. A derivation dropping this residual gave the wrong logarithmic coefficient. The induction uses $1+\beta$, including this term, and a separate nonnegative quadratic penalty in $P$.
* Leaving the child fractions the same for every pair cannot prove the needed estimate (6) of BOUNDARY at $\beta=3/2$. On three bits use $f=\chi_1(1-2\mathbf1_{\{0\}})$ and the pair $\{1\},\{1,2\}$. Then $a=3/4,b=-1/4,u=1/10,c=-3/5$. Give these two labels fractions $2^{-16},0$. Thus $\tau=0$ and $z=(9/10)2^{-16}$. With $h=c$, the left-hand quantity $R_1$ equals
$$
    \phi(3/5)+(3/2)\ln(9/10)-K z/9 .
$$
It is positive. For an analytic check, $s=1-2^{-2/3}<2/5$ since $(3/5)^3<1/4$. Hence $u_*<9/20$, $z_*>1/20$ and $K<80$. The lower bound $\phi(3/5)\ge9/50$ and $\ln(10/9)\le1/9$ now suffice. A nonpositive upper bound at $\tau=0$ is impossible for this choice. The new choice $h=b/a=-1/3$ falls within the allowed range and makes $R_1$ negative. Both values are in [the finite record](boundary.txt). At small $z$ the proof pays separately for the quadratic and relative entropy contributions in (9), hence a sum of constants in (8).
* Using the eighth moment in the clipping proof would give a tail power too weak for the level-two integral. [ENDPOINT](ENDPOINT.md) uses the sixteenth moment. Its bound on each fixed degree grows exponentially and does not combine into an estimate over all levels.
* [Majority and gated majority](MOMENTS.md) give failures above parameter one half and for a full degree weight at one half. A single-derivative bound ignoring the other directions also fails as shown in ENDPOINT. These families have bounded ordinary FEI ratios.
* The moment calculations on nonempty labels omit $p_\emptyset\ln(1/p_\emptyset)$. Its omission from an expression for total entropy would be an error. The term is now explicit in [MOMENTS §4](MOMENTS.md), [BOUNDARY §6](BOUNDARY.md) and the [split calculation](SPLIT.md).

## Group choices and splitting

* Omitting the entropy of group choices after observing the label fails even on a uniform squared spectrum. A one-point sign defeats the first group cost for every assignment. [PIECES](PIECES.md) includes both failures and the second description by the size of a level.
* [LINES](LINES.md) defeats this second description, even if the count is restricted to the projected support. That argument permits arbitrary label-dependent group choices, subject to the stated disjointness on active positions and the prior cost. It does not rule out other methods of representing the same labels.
* Using undamped projected probabilities in (2) of [SPLIT](SPLIT.md) fails for a two-bit sign. The split factor $4^\theta$ suggested by the limit of a bilinear example is also too small at finite sizes, as proved there. The sign with four matched quadratic pairs gives a numerical ratio about $2.09668$ at $\theta=0.49$ against $4^{0.49}<2$. The test checks the strict improvement where the analytical lower bound is positive.
* [The matrix calculation](../matrix/SQUARES.md) contains a permutation obstruction for a point flip. [TRANSLATES](../matrix/TRANSLATES.md) explains why the stated fractional cover optimization alone returns the marginal entropy bound. The earlier version of the matching estimate is preserved.

## Computation

The first large-parameter diagnostic in the original line checker converted a huge integer to a double before dividing and overflowed. The exception record has the local directory prefix removed. The revised program takes bounded ratios first and prints natural logarithms of the small probabilities. The four large parameter rows in [the record](lines.txt) use the symbolic bounds with rounded arithmetic. They are not constructed truth tables. The exact small-label checks and the asymptotic proofs do not depend on those decimal rows.
