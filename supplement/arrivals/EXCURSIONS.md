# Costs of a single run and of higher moments

The count enters linearly in [PREFIX](PREFIX.md). The following example shows why an estimate using only the mass and width of **one run** cannot generally reduce this linear dependence to logarithmic. It does not prove that dependence is necessary for an entropy versus influence bound.

## 1. A finite binary tree with fine jumps and few simultaneous values

For a fixed integer $k\ge2$ choose $K$ with $2^K\ge2k$. All programs below use a fresh fair bit at each time and have deterministic lengths, ignoring the bit whenever waiting. Define a procedure $T_j(x,d)$ starting at $x$ and ending at $x\pm d$ with equal probabilities, confined to $[x-d,x+d]$. Here $d>0$.

* At $j=0$, split to the two endpoints in one step.
* At positive $j$, make $K$ attempts. In one attempt from $x$ run $T_{j-1}(x,d/2)$. In separate consecutive time slots process the upper and lower outcomes by $T_{j-1}(x+d/2,d/2)$ and $T_{j-1}(x-d/2,d/2)$ respectively. A path whose outcome is in the other slot waits. Endpoints $x\pm d$ stay fixed for the rest of this call. A return to $x$ tries again.
* At the end a path still at $x$ splits directly to the endpoints on one last bit. This fallback ensures the statement about terminal values without taking a limit.

The length satisfies $N_0=1$, $N_j=3K N_{j-1}+1$. The process is a martingale by induction and every call terminates at one of its two endpoints, hence fairly. The probability of return in each attempted round is $1/2$. Counting waiting paths too, the number of distinct values at any one time is at most $2+3j$. Within a recursive slot the other paths can occupy the two final endpoints and at most one further waiting value. The terminal and fallback steps satisfy this estimate as well.

The total expected sum of squared jumps is $d^2$. The part coming from calls at depth zero, each jump of size $d/2^j$, is exactly $d^2(1-2^{-K})^j$. To see this, sum the squared radii of all immediate recursive calls weighted by the probabilities of reaching them. The total is $d^2(1-2^{-K})$, since the fallback at this level uses precisely $2^{-K}d^2$. Iterate inside each call.

Take $T_k(0,1)$. Its terminal value is a sign $f$ on $N_k$ inputs. The martingale consists of its conditional expectations on successively read bits. Thus in **reverse** Walsh test order the run with no previous reported members in PREFIX has cost
$$
   \mathbb E\sum_s |\Delta_s|^2\ln(1+X_s^2/|\Delta_s|^2).
$$
In the first attempt take the second half-step, from either midpoint $\pm1/2$. Inside that call take its first subcall of radius $1/4$. It is always reached in the applicable slot and throughout it $|X_s|\ge1/4$. Its depth-zero steps together have expected squared mass at least
$\frac1{16}(1-2^{-K})^{k-2}\ge1/32$, with sizes $2^{-k}$. Hence the run cost is at least
$$
                       \frac1{32}\ln(1+4^{k-2}).
$$
The run mass and variance are both one. If a **nonempty** previous report is desired, multiply the sign by an independent input sign and put this new bit first in the Walsh test order. It reports with certainty and leaves exactly this run. This example also forces an exponential loss in a general bounded $3/2$-variation estimate like WIDTH (1), since the depth-zero jumps contribute at least $2^{k/2}/2$ to that variation.

The full sign influence is large. In particular PREFIX §5 already bounds the original first run by $I(f)$. The program clock can grow very rapidly with $k$. We make no large truth-table computation for this family.

## 2. A stronger moment which fails in a fixed order

A different attempted shortcut is to replace the logarithmic term in PREFIX (2) by a positive power of $|a/b|$ and sum over **all** runs, paying only $O(I)$ in total. For any fixed exponent $\gamma>0$, an order-independent estimate
$$
             \sum_{i,A}\mathbb E b^2 |a/b|^\gamma\le C_\gamma I
$$
fails, with zero terms at $b=0$. This includes the $3/2$-variation expression of [SKIPPING](SKIPPING.md) without the width discount.

Let $N=2^r$ and let $f(x,y)=y_x$ with $r$ address bits and $N$ independent data signs. Query the address bits first in the Walsh order, then the data. For data position $j$ and any address subset $A$, with no earlier data report, one has
$$
              b=\chi_A(j)/N,\qquad
              a=N^{-1}\sum_{\ell>j}\chi_A(\ell)y_\ell .
$$
For $j\le N/2$ the ratio in absolute value has law $|Z|$ for a sum of $m=N-j$ independent fair signs. Since $\mathbb E Z^2=m$ and $\mathbb E Z^4=3m^2-2m$, Cauchy–Schwarz on $Z^2\ge m/2$ gives probability at least $1/12$ of this event. Summing only these terms gives a lower bound $(N/4)^{\gamma/2}/24$. In contrast $I=1+r/2$ by direct flips. The data always contribute exactly one to the sensitivity, while any address flip selects an independent data value. The spectrum has $N^2$ equal positive masses, one per address subset and data index. Thus $H=2\ln N$. The growth here is a failure of the power estimate in a specified order, consistent with a bounded entropy ratio. It leaves open whether choosing a good order helps with that estimate.
