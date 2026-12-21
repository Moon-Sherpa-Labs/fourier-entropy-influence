# Negative results, mistakes and finite scope

## 1. A fixed order can lose more than a constant per report

This concerns general label laws. It has no asserted realization by a Boolean sign. Along with [GAPS §3](GAPS.md) it prevents removing the order average by the same reasoning.

Start with a reported site at location zero, then take $h$ independent integer jumps $G_i$ uniform on $1,\ldots,L_i$ with $L_i=2^{h-i}$ for $0\le i<h$. The universe is the integer interval from zero through $\sum_i L_i$, in increasing order. Put in the label precisely the initial site and the $h$ partial sums. All labels have size $d=h+1$. After an exact history just before jump $i$, for a candidate next report at distance $x\in[1,L_i]$, the true conditional mass is $1/L_i$. The conditional probability that the fresh continuation **ever** hits $x$ is
$$
             \frac1{L_i}\sum_{j=i}^{h-1}
                      \Pr(G_{i+1}+\cdots+G_j<x).
$$
Indeed the first jump then has to equal $x$ minus that sum. It lies in $[1,L_i]$ exactly on the displayed event. Hits at different jumps are disjoint. The ratio $v/q$ in GAPS is therefore the sum in this expression.

For $x>3L_i/4$, each probability is at least $1/2$. The remaining finite sums have symmetric distributions with mean at most $(L_i-2+h-i-1)/2\le3L_i/4$, and the empty sum is zero. Thus $v/q\ge(h-i+1)/2$ for at least a quarter of the candidate jumps. With $i<h/2$ this gives total expected cost at least
$$
                 (h/8)\ln((h/2+1)/2)
$$
for $h\ge2$. Dividing by $I=h+1$ is unbounded. [The test](gaps_checks.py) convolves the exact integer jump laws through $h=11$. It would be incorrect to conclude divergence from that finite range alone. The one-step mixture with rare full label at weight $1/N$ in GAPS §3 was a failed attempt to obtain the fixed-order divergence. Equal weights refute the single-step estimate but their large mean degree prevents that example alone from giving the total estimate above.

Ignoring absences right from a pair of initial reports can also fail by a logarithmic factor on **random** orders. See the separate pair mixture in GAPS §3.

## 2. Failures for genuine signs

* [TILT](TILT.md) and [DIMENSION](DIMENSION.md) show that the unmodified completion mean divided by influence has no uniform bound. They separate the pointwise limit in the budget from the limit of the all-dimension supremum. The matching upper rate $O(n/\ln n)$ for that mean is still open here.
* [PIVOTS](PIVOTS.md) shows that even a best union of a bounded number of sensitivity sets can miss almost all reports and their entropy price. Matching the first and second inclusion statistics was insufficient. The example has no need for vertices sampled uniformly or independently.
* [PARITY](PARITY.md) requires a vanishing **positive** tolerance. At zero, a fixed nonzero top coefficient alone is incompatible eventually with the stated simultaneous size window. The rare word of the switch gives high vertex sensitivity too. The earlier [pointwise completion obstruction](../collars/ROUNDING.md) concerns a different class of inputs.

## 3. Retained test failures

1. First mask calculation · [trace](mask-first.txt) · [diagnosis](mask-diagnostic.txt) · [corrected](mask_checks.py). Both $V$ and $p_P(T)$ in the ratio of MASK (2) were stored as integer weights with the same common denominator. Multiplying by that denominator once more gave $4$ on the one-bit constant with weights $[4,0]$ at $\alpha=1/4$. The correct value is $1$. The fix cancels the common scale. Normalization is over the whole mask law, and individual masks need not have total reference mass one.
2. First tilt calculation · [trace](tilt-first.txt) · [diagnosis](tilt-diagnostic.txt) · [corrected](tilt_checks.py). An empty sum returned integer zero, and division changed it to floating-point zero. This converted the accumulated total to floating point. On $[0,0,16,0]$ at $\alpha=2/3$, $e^{-s}=5/6$, $c=1/3$ it gave $0.9999999999999999$. Initializing the sums with rational zero restored exact equality. The diagnostic itself also emitted an unclosed-file warning from a one-off reader. The saved checks do not use that reader.
3. First window test · [trace](parity-first.txt) · [current](parity_checks.py). For $n=2^{16}$, $r=16$, a flat two-bit seed and the stated choice $m=21$, the influence is $(1-2^{-16})22+1=753653/32768>32\ln2=L$. This **rejects** that early construction in PARITY §2. It does not make a claim about every sign in that dimension. The current test requires the rejection and separately checks four larger parameter choices. It also keeps $n-I$ rational at very large powers of two and brackets the tiny correction $-2\ln(1-\delta)$ between zero and $2\delta/(1-\delta)$.
4. A first attempt to write the dimension note stopped on a template-string syntax error before any file was written. The text was reissued without a template interpolation. No calculation used a partially written version.

## 4. What the large parameter checks compute

The [tilt calculation](tilt_checks.py) uses a flat two-bit seed and $\alpha=1/2$. Conditional on the ordinary component of TILT §2, $t=|T|$ is binomial with parameters $2m,1/4$. The fresh parity probability at zero is $\delta/(\delta+(1-\delta)2^{-t})$. The reported lower estimate for the derivative keeps just the $m^2$ unused inputs on that branch. At $s=8(\ln2)/m$, when at least $m^2/4$ of them are hidden, one has $W_s^*\le 2^{-t}+2^{-2m}\le2^{1-t}$. The event fails with probability at most $4/m^2$ by Chebyshev and is independent of $t$. Subtract $2r\ln2$ for the zero value and $s\sqrt m I(g_m)$ for the budget. The upper estimate uses the mixture in TILT (5), with unchanged reference sufficient on the seed. These are estimates of bounds, not evaluations of the exact optimum on the huge tables.

The [dimension calculation](dimension_checks.py) uses the same seed at $s=\ln2$, $b=3/2$ in DIMENSION §2. Per seed site the unweighted inclusion price is $\ln2$ for a report and zero otherwise. The tilted price also charges $\ln(4/3)$ for a hidden site. The exact-mask price is $\ln2$ on either observed value. Their distributions yield the mean and variance of $-\ln U$. Use Chebyshev at $(1+b)\ln n/2$ and the deterministic mass comparison of §2 on the resulting event. Unused padding bits are independent of this event.

The [window calculation](parity_checks.py) uses $L=2r\ln2$ for the flat seed. Conditional ordinary labels have self-information $m\ln4-2\ln(1-\delta)$ and degree distributed as $1+\mathrm{Bin}(2m,1/2)$. Outside the selector word and its neighbors, sensitivity has this same distribution, since the two-bit seed has sensitivity zero, one or two with probabilities $1/4,1/2,1/4$. The log of the two-sided binomial tail bound is $\ln2-(w-|I-1-m|)^2/m$ when the radius is positive. Add $(r+3)\delta$ in probability for both exceptional components. These checks use floating-point logs and analytical probability bounds. No large cubes were materialized. None of the tests are formal verification.
