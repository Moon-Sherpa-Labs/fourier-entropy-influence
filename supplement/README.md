# Research supplement

[Return to the paper](../paper/Archuleta-Fourier-Entropy-Influence.pdf) · [Verification](../verification/README.md) · [Zenodo](https://doi.org/10.5281/zenodo.25505739)

Austin Archuleta · Moon Sherpa Labs · Version 1.0

## Where to begin

The paper gives a continuous proof of the comparison with uniform biases. For the longer derivation, read [the averaging identity](interior/AVERAGING.md), [the ball integral](interior/BALL.md), [the single-law reduction](interior/RATE.md) and [the cutoff error](interior/CUTOFF.md) together.

Two standalone notes address different questions.

* [Integer approximation and a sufficient condition](UNIVERSAL.md) explains why a fixed number of blocks is inadequate for the general upper bound.
* [A monotone lower-bound construction](PROOF.md) presents a three-stage composition and its arithmetic verification. This note uses bits.

## How to read the archive

These 345 research notes span multiple stages of the investigation. They include working arguments, failed proposals, examples and later corrections. They are not all prerequisites for the paper. Notation, normalizations and hypotheses can change between notes. Read the [edge correction](reconciliation/TRACE.md) before any comparison involving the factor 9/8. The [threshold counterexample and transfer](curvature/TRANSITIONS.md) explain why separate threshold entropy bounds alone do not suffice.

This edition retains mathematical failure cases and the computational records needed for the selected checks. References to earlier drafts and exploratory runs describe the history of the work. Private processing logs, duplicate drafts and historical packages are omitted. The verification program checks the arithmetic of the retained counterexamples directly. Only the [listed replays](../verification/README.md) were tested as a suite for this edition.

## Contents

* [Bias and entropy comparisons](#bias-and-entropy-comparisons) · 40 notes
* [Cutoffs and restrictions](#cutoffs-and-restrictions) · 88 notes
* [Symmetric signs and threshold estimates](#symmetric-signs-and-threshold-estimates) · 52 notes
* [Corrections and finite cubes](#corrections-and-finite-cubes) · 19 notes
* [Partitions and projections](#partitions-and-projections) · 37 notes
* [Other approaches and obstructions](#other-approaches-and-obstructions) · 107 notes

## Bias and entropy comparisons

<details>
<summary><strong>Interior</strong> · 12 notes</summary>

* [Rounding and the two orders of the amplitude tolerance](interior/AMPLITUDE.md)
* [Exact averaging of the cancellation term](interior/AVERAGING.md)
* [A positive formula for the integrated signed terms](interior/BALL.md)
* [A product-bias variational problem with the zero-influence boundary resolved](interior/BOUNDARY.md)
* [A logarithmic derivative test and a matrix constraint at a record](interior/CURVATURE.md)
* [Cutting off small retention in the determinant integral](interior/CUTOFF.md)
* [Failures, retained exclusions and remaining risks](interior/FAILURES.md)
* [A differential identity for the conditional entropies](interior/GENERATOR.md)
* [Exact nonuniformity for a cap on the logarithmic price](interior/LOOKUP.md)
* [The separate positive integral has linear loss, even for vanishing influence](interior/OBSTRUCTION.md)
* [Reducing the positive term to a single uniform-bias experiment](interior/RATE.md)
* [Rounding near a sign with a dimension-uniform retention estimate](interior/ROUNDING.md)

</details>

<details>
<summary><strong>Curvature</strong> · 13 notes</summary>

* [Reconstructing the uniform symmetric comparison](curvature/AUDIT.md)
* [A change of input biases with an explicit signed derivative](curvature/BIASES.md)
* [A general comparison for changes to a sign](curvature/CHANGES.md)
* [The second derivative under a random change of basis](curvature/CURVATURE.md)
* [Isolating any table in a Boolean sign](curvature/EMBEDDING.md)
* [Failures and qualifications](curvature/FAILURES.md)
* [A single added symmetric transition can have arbitrarily large incremental ratio](curvature/INCREMENTS.md)
* [No bounded single-coordinate potential for the local curvature test](curvature/OBSTRUCTION.md)
* [Repeated increases survive independent random biases](curvature/OSCILLATION.md)
* [Entropy after paying for single parities](curvature/PARITY.md)
* [How parity repetitions move curvature between rates](curvature/REPETITIONS.md)
* [Sharp comparison at equal second moments](curvature/SHARP.md)
* [The stronger threshold-entropy inequality fails at fourteen bits](curvature/TRANSITIONS.md)

</details>

<details>
<summary><strong>Splitting</strong> · 6 notes</summary>

* [Keeping or removing the logarithmic cost on different parts of a spectrum](splitting/COVERS.md)
* [Following one changing edge](splitting/EDGES.md)
* [A random first coordinate and the cost of a rare switch](splitting/FIRST.md)
* [Signed entropy changes under random restrictions](splitting/FLOW.md)
* [An entropy bound on selected Fourier labels](splitting/LOCALIZED.md)
* [Unbounded variation of restriction entropy at bounded final ratios](splitting/OSCILLATIONS.md)

</details>

<details>
<summary><strong>Smoothing</strong> · 8 notes</summary>

* [Product approximation in mean absolute error and the minimum entropy constant](smoothing/BRIDGE.md)
* [How much information can a random superset retain?](smoothing/CONTAINMENT.md)
* [Spectral filters, exact cases and an obstruction](smoothing/FILTERS.md)
* [A matrix route and a counterexample to its relaxation](smoothing/MATRIX.md)
* [A sharp degree threshold in mean absolute error for biased parity](smoothing/PARITY.md)
* [A strict gap between the two product approximation rates](smoothing/RARE.md)
* [Comparing noise levels and conditioning on supersets](smoothing/SCALES.md)
* [Smoothed derivatives at a fixed retention probability](smoothing/THINNING.md)

</details>

<details>
<summary><strong>Drift</strong> · 1 note</summary>

* [How one outside deletion changes the cost of another](drift/README.md)

</details>


## Cutoffs and restrictions

<details>
<summary><strong>Leveled</strong> · 14 notes</summary>

* [A separate bound at each time loses a logarithm](leveled/ADDRESS.md)
* [Eigenvalue entropy, translation averaging and the missing term](leveled/ENTROPY.md)
* [What failed and what remains open](leveled/FAILURES.md)
* [Random walks with at most d edges missing at every vertex](leveled/HEAT.md)
* [Cutoff quantifiers and uniform error estimates](leveled/LIMITS.md)
* [Pointwise consequences of a small graph eigenvalue cutoff](leveled/LOCAL.md)
* [A uniform obstruction to the single translation charge](leveled/POINT.md)
* [Why a fixed power of the spectral probabilities is too expensive](leveled/POWER.md)
* [A regular graph test that retains every Boolean ratio](leveled/REGULAR.md)
* [A bounded-function test with an exact graph spectral cutoff](leveled/SPECTRAL.md)
* [A test with uniform control on both kinds of edges](leveled/TAPER.md)
* [A sharp entropy estimate with average degree](leveled/WALK.md)
* [How small can the allowed edge errors be?](leveled/WINDOW.md)
* [Three distinct tests at zero error](leveled/ZERO.md)

</details>

<details>
<summary><strong>Replacements</strong> · 12 notes</summary>

* [A large degree moment forced by independent rare events](replacements/BLOCKS.md)
* [An exact rate for one method of rounding integer tables](replacements/COVER.md)
* [Failures, exclusions and the remaining gap](replacements/FAILURES.md)
* [A lower degree bound when large values of a replacement are controlled](replacements/GROWTH.md)
* [Substituting an integer table with a degree moment](replacements/INTEGER.md)
* [Matching the dependence on the allowed power norm](replacements/JACKSON.md)
* [The all-dimension supremum at zero graph cutoff](replacements/KERNEL.md)
* [Rounding by sampling integer polynomials on pairs](replacements/PAIRS.md)
* [Exact evaluations of the covering cost and where it overcharges](replacements/SAVINGS.md)
* [Sharp losses when a scaled integer table is rounded to a sign](replacements/THRESHOLDS.md)
* [Varying the two amplitude tolerances separately](replacements/TWO.md)
* [The replacement obstruction inside the previous windows](replacements/WINDOW.md)

</details>

<details>
<summary><strong>Collars</strong> · 10 notes</summary>

* [Two one-site tests and the limits of the induction](collars/DELETION.md)
* [The obstruction already occurs on unmodified products](collars/DIRECT.md)
* [Allowing wrong values even at amplitude one](collars/ERRORS.md)
* [What failed and what was actually tested](collars/FAILURES.md)
* [Charging for the event that the Walsh label is nonempty](collars/GROUND.md)
* [An entropy cost for real inputs that vanishes on signs](collars/LOCAL.md)
* [Scalar, vector and edge-weight versions of the strengthened question](collars/MATRIX.md)
* [A dimension-free result for periodic edge weights with separated Walsh labels](collars/PERIODS.md)
* [Maximum sensitivity forced by fixed values at amplitude one](collars/ROUNDING.md)
* [A separate optimum at each time fails even with exact signed edge relations](collars/SURVIVAL.md)

</details>

<details>
<summary><strong>Forcing</strong> · 16 notes</summary>

* [The exact additive price of an ambient dimension budget](forcing/ADDITION.md)
* [Uniform control of the amplitudes in an isolated eigenvector](forcing/CLIPPING.md)
* [Transferring the sign comparison to an isolated eigenvector](forcing/COAREA.md)
* [How close can a positive graph eigenvector be to a sign?](forcing/DISTANCE.md)
* [Limits, failed routes and retained diagnostics](forcing/FAILURES.md)
* [A fixed positive spectral gap at asymptotically minimal distance from signs](forcing/FIXED.md)
* [Localization by comparing two translated eigenvalue equations](forcing/LOCALIZATION.md)
* [A sharp ambient logarithm for real graph eigenvectors](forcing/LOGARITHM.md)
* [The normalized rounding error can have extensive entropy](forcing/MARKERS.md)
* [An equivalent FEI test on a single, isolated graph eigenvector](forcing/PROFILE.md)
* [Recovery of a maximum-sensitivity sign at very small eigenvalues](forcing/REPAIR.md)
* [Correlation forces many disjoint changes](forcing/RESET.md)
* [What equality of the distance bound forces](forcing/RIGIDITY.md)
* [Correlation can vanish against every low-sensitivity sign and every exact kernel](forcing/SEPARATION.md)
* [A graph with a prescribed slow sign and a gap above its first two eigenvalues](forcing/SWITCH.md)
* [An entropy transfer with coefficient one on the logarithmic correction](forcing/TRANSFER.md)

</details>

<details>
<summary><strong>Grouping</strong> · 12 notes</summary>

* [Grouping coordinates and keeping the parity in each group](grouping/COLLISIONS.md)
* [Smaller moments required even after changing the sign](grouping/CORRELATION.md)
* [How much does the detection time depend on the added noise?](grouping/DETECTION.md)
* [Failed proposals and corrections](grouping/FAILURES.md)
* [A sufficient condition involving one degree moment](grouping/MOMENT.md)
* [An observation compared with the best subset report](grouping/OBSERVE.md)
* [One deterministic cost per occupied coordinate, valid at every cutoff](grouping/PRICES.md)
* [Equalizing the coordinates with a selector on the input itself](grouping/REGULAR.md)
* [Forcing two different high moments in every completion of an amplitude cutoff](grouping/ROUNDING.md)
* [Passing from grouped labels to actual Boolean signs](grouping/SIGN.md)
* [Reporting a subset at a fixed price for omissions](grouping/SUBSETS.md)
* [Which tails pass the single-moment condition?](grouping/TAILS.md)

</details>

<details>
<summary><strong>Spacings</strong> · 11 notes</summary>

* [A conditional completion with just one average constraint](spacings/BUDGET.md)
* [Sharp dimension scales for the mean hidden count](spacings/DIMENSION.md)
* [What would have to survive changes of the sign?](spacings/EDITS.md)
* [Negative results, mistakes and finite scope](spacings/FAILURES.md)
* [Ignoring absences between selected reports](spacings/GAPS.md)
* [Applying the spacing bound to signed coefficients](spacings/LOCAL.md)
* [Retaining only the number of earlier reports](spacings/MASK.md)
* [A test using the coefficient at full parity](spacings/PARITY.md)
* [What can a few input vertices tell us about a Walsh label?](spacings/PIVOTS.md)
* [Hidden degrees with exponential weights](spacings/TILT.md)
* [A uniform bound at one information scale](spacings/UPPER.md)

</details>

<details>
<summary><strong>Arrivals</strong> · 13 notes</summary>

* [Histories with partially revealed sites and adaptive orders](arrivals/ADAPTIVE.md)
* [A probability bound in place of counting every value](arrivals/COLLISIONS.md)
* [A concentration estimate for random signs in a linear map](arrivals/CONCENTRATION.md)
* [Costs of a single run and of higher moments](arrivals/EXCURSIONS.md)
* [Attempts and discrepancies retained at checkpoint 26](arrivals/FAILURES.md)
* [Revealing occupied sites one at a time](arrivals/FLOW.md)
* [An interval test on a public parameter and a marked-coordinate comparison](arrivals/INTERVAL.md)
* [Why a sum of smooth one-coordinate corrections cannot close this flow](arrivals/OBSTRUCTION.md)
* [Large local logarithms survive every fixed order](arrivals/ORDERS.md)
* [An obstruction even when the next site depends on earlier reports](arrivals/POLICIES.md)
* [A sign bound from partial Walsh coefficients](arrivals/PREFIX.md)
* [Keeping only selected times](arrivals/SKIPPING.md)
* [A variation bound when a martingale has few live values](arrivals/WIDTH.md)

</details>


## Symmetric signs and threshold estimates

<details>
<summary><strong>Radial</strong> · 5 notes</summary>

* [Separating the choice of blocks from the positions within them](radial/BLOCKS.md)
* [Rejected shortcuts and limits of the evidence](radial/FAILURES.md)
* [Four bits per unit of influence for permutation-invariant signs](radial/SYMMETRIC.md)
* [How several transitions enter the entropy bound](radial/TRANSITIONS.md)
* [A sharp bound for the cost of positions inside a symmetric block](radial/WALK.md)

</details>

<details>
<summary><strong>Mixtures</strong> · 10 notes</summary>

* [One common comparison for every transition of a symmetric sign](mixtures/COMMON.md)
* [Failure ledger](mixtures/FAILURES.md)
* [The single comparison in every dimension from 1,024 onward](mixtures/LARGE.md)
* [Exact fixed-dimension maximum on symmetric signs and a larger class](mixtures/MAXIMUM.md)
* [Why an observed label can identify its restriction](mixtures/PRODUCTS.md)
* [Averaging independent restrictions and retaining the label information](mixtures/RESTRICTIONS.md)
* [A second way to certify the binomial ratio and its slack](mixtures/SQUARE.md)
* [The same failure near any attained ratio](mixtures/STABILITY.md)
* [A conditional Fourier calculation for a rare event](mixtures/TRANSFER.md)
* [No bound by positive variation for fixed mixtures of translates](mixtures/VARIATION.md)

</details>

<details>
<summary><strong>Capped</strong> · 11 notes</summary>

* [Concave functions of the excess surprise](capped/COMPARISON.md)
* [Edge cost of a partition by first matching subcube](capped/CUT.md)
* [Exact remaining laws for disjoint containing subcubes](capped/DISJOINT.md)
* [Failures, corrections and evidence](capped/FAILURES.md)
* [A conditional information bound for interference and fractional covers](capped/FRAME.md)
* [The best leading cost for separate pivotal rates at a point flip](capped/MARGINAL.md)
* [Disjoint subcubes can spend almost all index entropy on cut edges](capped/OBSTRUCTION.md)
* [A deterministic input partition with no additive cost](capped/PATTERNS.md)
* [Continued check of the symmetric proof](capped/RADIAL.md)
* [One coupling for the piece probabilities, missed positions and excess surprise](capped/RESIDUAL.md)
* [Dimension-free control below the first moment](capped/SURPRISE.md)

</details>

<details>
<summary><strong>Mellin</strong> · 11 notes</summary>

* [The optimal ratio for ordinary phases and a bound by edge magnitudes](mellin/ADDITIVE.md)
* [Correcting the order-two term in the halving proof](mellin/EXCESS-REPAIR.md)
* [Scope and failures](mellin/FAILURES.md)
* [Disjoint formulas with arbitrary threshold arities and depth](mellin/FORMULAS.md)
* [A sufficient condition using the probability of hitting a set](mellin/HITS.md)
* [An exact comparison using imaginary powers and Boolean level sets](mellin/LAYERS.md)
* [Mixing nested cuts and adding disjoint real scores](mellin/NESTED.md)
* [A comparison at small energy and an additive phase formulation](mellin/PHASES.md)
* [Ordinary phases with an error independent of edge energy](mellin/SCALES.md)
* [Weighted thresholds and several transitions](mellin/THRESHOLDS.md)
* [A one-nat loss independent of the number of layers](mellin/UNCERTAINTY.md)

</details>

<details>
<summary><strong>Symmetry</strong> · 13 notes</summary>

* [A quantitative polynomial approximation to the selected product](symmetry/APPROXIMATION.md)
* [Preserving the full entropy ratio while imposing symmetry on triples](symmetry/CONCENTRATION.md)
* [Entropy above the subcube value and the excess boundary](symmetry/DEFICIT.md)
* [Counterexamples, false starts and verification limits](symmetry/FAILURES.md)
* [A single degree band, sparse supports and an explicit optimal flow](symmetry/FLOW.md)
* [The limiting law of the spectral degree](symmetry/GEOMETRIC.md)
* [Incidence bounds and a necessary structure in the lowest band](symmetry/INCIDENCE.md)
* [Recovering a sparse ternary function from the global law](symmetry/INVERSE.md)
* [Degree moments from faces with a nonzero derivative](symmetry/MOMENTS.md)
* [A finite comparison for independent ranks](symmetry/RANKS.md)
* [An exactly balanced selector with symmetry on ordered triples](symmetry/SELECTOR.md)
* [The joint law of degree and surprise for the symmetric signs](symmetry/SPECTRUM.md)
* [Reduction to odd signs invariant on ordered triples](symmetry/TRIPLES.md)

</details>

<details>
<summary><strong>Walkprices</strong> · 2 notes</summary>

* [What can every nonnegative walk comparison detect?](walkprices/DUAL.md)
* [Nearly the full counting loss despite all translation tests](walkprices/EXAMPLE.md)

</details>


## Corrections and finite cubes

<details>
<summary><strong>Reconciliation</strong> · 4 notes</summary>

* [An exact comparison for fields with a common angle between distinct outputs](reconciliation/ANGLES.md)
* [What the mistaken denominator would have changed](reconciliation/COUNTERFACTUAL.md)
* [Two calculations that produce 9/8](reconciliation/TRACE.md)
* [Failure of entropy monotonicity with nonnegative inner products](reconciliation/UNEQUAL.md)

</details>

<details>
<summary><strong>Extremal</strong> · 8 notes</summary>

* [Bounds from restrictions to groups of input directions](extremal/BLOCKS.md)
* [Audit and discrepancy ledger](extremal/DISCREPANCIES.md)
* [Quantifying the entropy change from overlapping frequencies](extremal/INTERFERENCE.md)
* [Correction and independent influence check](extremal/NORMALIZATION.md)
* [Minority sets, internal edges and the finite search rule](extremal/PRUNING.md)
* [Moving one parity frequency at an exact maximizer](extremal/RELOCATION.md)
* [How large a part of a label can the move control?](extremal/SATURATION.md)
* [Small-cube search, coverage and retained records](extremal/SEARCH.md)

</details>

<details>
<summary><strong>Neighbors</strong> · 7 notes</summary>

* [A family excluding every uniform improvement of the logarithmic moment](neighbors/ADDRESS.md)
* [Failed proposals and checks to keep separate](neighbors/FAILURES.md)
* [An exact tail and divergent first moment on a monotone tree](neighbors/GATE.md)
* [Bounding the largest deletion costs of each label](neighbors/LARGEST.md)
* [A shared-input obstruction using majority](neighbors/MAJORITY.md)
* [A tail bound along a path of independent inputs](neighbors/PATH.md)
* [Ratios across adjacent Fourier labels](neighbors/TAIL.md)

</details>


## Partitions and projections

<details>
<summary><strong>Vector</strong> · 11 notes</summary>

* [Local costs after arbitrary short restrictions](vector/ADAPTIVE.md)
* [Every partition with at least three cells admits a strictly better binary coarsening](vector/COARSENING.md)
* [Quantitative entropy transfer for Gaussian projection](vector/FINITE.md)
* [A single-cell form and the remaining entropy estimate](vector/INDICATORS.md)
* [Equivalence of the cheapest coordinate and the aggregate cost](vector/LOG.md)
* [Failure of a low-degree Boolean approximation criterion](vector/LOW-DEGREE.md)
* [A counterexample to the proposed asymmetric coordinate test](vector/OVERLAP.md)
* [Improving a partition one pair at a time](vector/PAIR.md)
* [A reduction to exactly balanced signs near logarithmic total influence](vector/REGULAR.md)
* [Fourier entropy after Gaussian rounding on independent copies](vector/ROUNDING.md)
* [A quantitative subcube estimate from the input entropy deficit](vector/SUBCUBE.md)

</details>

<details>
<summary><strong>Lifting</strong> · 6 notes</summary>

* [The exact price for a nonuniform bit](lifting/BIASED.md)
* [Simultaneous selections under a change of basis](lifting/COLORS.md)
* [An unweighted endpoint estimate and its boundary error](lifting/ENDPOINT.md)
* [Failed steps and scope limits](lifting/FAILURES.md)
* [A quantitative tail from the change-of-basis comparison](lifting/TAIL.md)
* [Transferring a selected part of a squared coefficient law](lifting/TRANSFER.md)

</details>

<details>
<summary><strong>Matrix</strong> · 3 notes</summary>

* [Entropy of a sign matrix from its mixed square faces](matrix/SQUARES.md)
* [Equality and stability for the mixed-square bound](matrix/STABILITY.md)
* [Translations, common directions, and the Boolean equality cases](matrix/TRANSLATES.md)

</details>

<details>
<summary><strong>Variance</strong> · 4 notes</summary>

* [Common output angles, including acute angles](variance/ANGLES.md)
* [A uniform variance term at the optimal sign constant](variance/BONUS.md)
* [The cost of one conditioned Fourier law](variance/FIBERS.md)
* [A conditioning failure on an event of probability tending to one](variance/WAVES.md)

</details>

<details>
<summary><strong>Channels</strong> · 13 notes</summary>

* [A shorter bound by adding connected components](channels/COMPONENTS.md)
* [Combining local hypotheses and tolerating edits](channels/COVERS.md)
* [An obstruction in the original dimension, preserving balance](channels/EDIT.md)
* [Detection times that are late or reverse direction](channels/EXAMPLES.md)
* [Failures and verification limits at checkpoint 19](channels/FAILURES.md)
* [All real translation filters with a sign-independent gap](channels/FILTERS.md)
* [Why adding arbitrary parity queries still has a limitation](channels/FLAT.md)
* [A bound under conditional independence of the spectral bits](channels/GRAPH.md)
* [A restriction identity with arbitrary noisy observations](channels/IDENTITY.md)
* [What an exact spectral graph cannot do](channels/LIMITS.md)
* [Revealing a set by deleting extra coordinates](channels/NOISE.md)
* [A first detection time for the Fourier label](channels/STOPPING.md)
* [Capturing the surprise of the occupied sites](channels/WITNESS.md)

</details>


## Other approaches and obstructions

<details>
<summary><strong>Upper</strong> · 5 notes</summary>

* [Research log on the dimension-free bound](upper/APPROACHES.md)
* [A derivative criterion for the universal upper bound](upper/DERIVATIVES.md)
* [Fourier coefficients at a fixed binary precision](upper/PAIRING.md)
* [Extremal Fourier laws and a non-Boolean obstruction](upper/RELAXATION.md)
* [An obstruction to rounding derivatives after a sharp degree cutoff](upper/SHARP-CUTOFF.md)

</details>

<details>
<summary><strong>Signed</strong> · 4 notes</summary>

* [A trace formula on changing edges](signed/CLIFFORD.md)
* [Decomposing changing edges into cuts](signed/CUTS.md)
* [A test of the interpolation method on disjunctions](signed/OR.md)
* [An analytic estimate for products of flips](signed/PRODUCTS.md)

</details>

<details>
<summary><strong>Activation</strong> · 4 notes</summary>

* [An obstruction in the space of gate outputs](activation/HIDDEN.md)
* [Conditioning on shared inputs](activation/PARTITIONS.md)
* [Instability arbitrarily close to any fixed nonconstant sign](activation/PERTURB.md)
* [Rigidity of averaged one-bit restriction potentials](activation/RIGIDITY.md)

</details>

<details>
<summary><strong>Composition</strong> · 3 notes</summary>

* [The sharp threshold for a weighted estimate on binary formulas](composition/BINARY.md)
* [Random fair faces, the linear error and rare inputs](composition/FACES.md)
* [Uniform control through a tree of independent inputs](composition/GATES.md)

</details>

<details>
<summary><strong>Excess</strong> · 7 notes</summary>

* [Revealing one spatial coordinate at a time](excess/CHAIN.md)
* [When the lower residual bound is exact](excess/ENDPOINT.md)
* [A uniform additive comparison of the two extremal ratios](excess/MAXIMA.md)
* [Why optimizing the order of the scalar bound cannot suffice](excess/ORDER.md)
* [The exact supremum in the sparse one-band problem](excess/PROFILE.md)
* [What the two exponents determine about flows](excess/RESIDUAL.md)
* [Signed supports and a restriction on finite maximizers](excess/TERNARY.md)

</details>

<details>
<summary><strong>Sampling</strong> · 8 notes</summary>

* [Independent pairs and activation of blocks](sampling/BLOCKS.md)
* [A dimension-dependent bound with restrictions on near equality](sampling/ENVELOPE.md)
* [The estimate after deleting the constant and linear components](sampling/EXCESS.md)
* [Failed strengthenings, limits and corrections](sampling/FAILURES.md)
* [Uniformity in the depth and dependence on the maximum gate arity](sampling/FORMULAS.md)
* [Joint entropy on products of arbitrary finite spaces](sampling/HALVES.md)
* [How fast the optimum can grow with the number of symmetric blocks](sampling/RADIAL.md)
* [Removing the variance at the cost of an additive constant](sampling/TWISTS.md)

</details>

<details>
<summary><strong>Selection</strong> · 8 notes</summary>

* [A bound at the boundary of the weighted moment range](selection/BOUNDARY.md)
* [Tests and estimates at parameter one half](selection/ENDPOINT.md)
* [Discrepancies and limitations for this checkpoint](selection/FAILURES.md)
* [An obstruction to choosing coordinate groups, even separately for each label](selection/LINES.md)
* [Fractional powers with a degree-dependent exponent](selection/MOMENTS.md)
* [Choosing coordinate groups after seeing the Fourier label](selection/PIECES.md)
* [Passing a full degree moment through a split](selection/SPLIT.md)
* [Transport of a selected part of the spectrum](selection/TRANSPORT.md)

</details>

<details>
<summary><strong>Transport</strong> · 3 notes</summary>

* [An edge-flow test for the universal bound](transport/DUAL.md)
* [Why splitting a coefficient among its directions and clipping can fail](transport/OBSTRUCTION.md)
* [The exact limiting error for bounded edge flows](transport/PROFILE.md)

</details>

<details>
<summary><strong>Shattering</strong> · 14 notes</summary>

* [Why using the actual signs still requires cancellation](shattering/CANCELLATION.md)
* [How many labels can have small projection costs?](shattering/CAPACITY.md)
* [Exact cancellation for a selected law](shattering/CONDITIONAL.md)
* [Oscillations after removing all equal-magnitude pairs](shattering/CUBIC.md)
* [Charging only the errors beyond the description scale](shattering/EXPERTS.md)
* [Failed estimates, limits and test changes](shattering/FAILURES.md)
* [Prices that see the actual restricted table](shattering/HISTORIES.md)
* [Integer interpolation with explicit charges for the missing labels](shattering/INTERPOLATION.md)
* [Even optimally rounded integer filters can lose the entropy](shattering/MODULAR.md)
* [A rate-distortion estimate for the restriction argument](shattering/PREDICTION.md)
* [Fractional charges on projections](shattering/PRICES.md)
* [Precision forces full coordinate projections](shattering/PROJECTIONS.md)
* [Selected spectral entropy and the patterns a family realizes](shattering/RESTRICTIONS.md)
* [Revealing only coordinates outside a Fourier label](shattering/SURVIVAL.md)

</details>

<details>
<summary><strong>Principal</strong> · 12 notes</summary>

* [Matching lower estimate using a symmetric grid table](principal/BAND.md)
* [What the two estimates yield for genuine signs](principal/BOOLEAN.md)
* [Applying the noise estimate to arbitrary affine frequency cells](principal/CELLS.md)
* [What failed, and where the estimates stop](principal/FAILURES.md)
* [A sharp obstruction for the entropy of all extensions of one label](principal/FIBERS.md)
* [A necessary cube-root error for real control functions](principal/LOWER.md)
* [A noise bound for rare sets near correlation one](principal/NOISE.md)
* [Removing the exponential correction in the rare-event bound](principal/POWER.md)
* [Locating the influence omitted by the partial ratio](principal/REALIZATION.md)
* [The size of the possible saving on the linear control charge](principal/SHARP.md)
* [A quantitative bound at the limiting control price](principal/TRANSFER.md)
* [How difficult is the remaining sum of square roots?](principal/WIDTH.md)

</details>

<details>
<summary><strong>Conductance</strong> · 12 notes</summary>

* [A sufficient class of conductances, with adaptive orders](conductance/CHAIN.md)
* [Overlapping sets of directions and cycles of dependence](conductance/COVERS.md)
* [A weighted Laplacian test for the unrestricted conjecture](conductance/DUAL.md)
* [Removing exceptional vertices by averaging](conductance/EXCEPTIONS.md)
* [Failed steps, limits and checker corrections](conductance/FAILURES.md)
* [A limit on prescribed price families, even for adaptive choice of coefficients](conductance/OBSTRUCTION.md)
* [How much information a weighted certificate can discard](conductance/PRICES.md)
* [Transferring the first Gaussian component on the original cube](conductance/PROJECTION.md)
* [Optimizing a shifted Gaussian threshold](conductance/SHIFT.md)
* [What approaching the projection factor would require](conductance/STABILITY.md)
* [Retaining three components of one Gaussian projection](conductance/THREE.md)
* [A nonconstant two-bit optimum with a nonzero diagonal](conductance/TWOBITS.md)

</details>

<details>
<summary><strong>Lattice</strong> · 12 notes</summary>

* [Keeping the piece probabilities under Fourier interference](lattice/COUPLING.md)
* [Degree concentration and a common list with few missed positions](lattice/DEGREE.md)
* [A sharp asymptotic and an obstruction to derivative induction](lattice/EXTREMES.md)
* [The worst entropy ratio after requiring specified frequencies](lattice/FACES.md)
* [Rejected steps and discrepancies](lattice/FAILURES.md)
* [Simultaneous bounds on conditional entropies](lattice/JOINT.md)
* [A list of coordinate sets with a bound on missed frequencies](lattice/MASKS.md)
* [A fixed-order comparison and stability of near-maximal faces](lattice/OPTIMUM.md)
* [How much control degree has to cost](lattice/PRICE.md)
* [A restriction estimate with a separate cost for height](lattice/RANGE.md)
* [Near equality in the unbounded integer problem](lattice/STABILITY.md)
* [A low-entropy description in the input cube and transport in the Fourier cube](lattice/TRANSPORT.md)

</details>

<details>
<summary><strong>Sparse</strong> · 13 notes</summary>

* [No per-site bound or summable time envelope for the exact binary cost](sparse/ADDRESS.md)
* [A binary observation and an integer walk calculation](sparse/BINARY.md)
* [Entropy of positions within occupied blocks](sparse/BLOCKS.md)
* [What the angular formula loses under spectral averaging](sparse/DEFICIT.md)
* [A rate comparison with a bounded total error](sparse/ENVELOPE.md)
* [Failed estimates and checks on scope](sparse/FAILURES.md)
* [An exact angular energy formula without random time offsets](sparse/GAUSSIAN.md)
* [An exact nonnegative integral using the signed transform](sparse/INTEGRAL.md)
* [Large adjacent-label entropy despite exact single-coordinate commutations](sparse/MATRIX.md)
* [Replacing the logarithm by squared differences of an absolute value](sparse/MODULUS.md)
* [The unshifted real modulus along a Gaussian path](sparse/REAL_GAUSSIAN.md)
* [Grouping the signed terms of the ordinary polynomial square](sparse/SQUARE.md)
* [Information shared with a walk on the input cube](sparse/WALK.md)

</details>

<details>
<summary><strong>Dispersion</strong> · 1 note</summary>

* [Sharp order of the mean absolute degree deviation](dispersion/DEVIATION.md)

</details>

<details>
<summary><strong>Pointcover</strong> · 1 note</summary>

* [Exact fractional-cover optimum for a one-point flip](pointcover/OPTIMUM.md)

</details>
