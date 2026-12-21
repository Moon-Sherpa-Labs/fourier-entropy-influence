# No per-site bound or summable time envelope for the exact binary cost

Use the experiment and weights $\langle\cdot\rangle$ of [BINARY](BINARY.md). Each cycle visits every site once in any deterministic order, which can vary from cycle to cycle. At the step for site $i$ in cycle $r$ (starting with $r=0$) let
$$
 E_{ir}=\langle d^2\rangle,\qquad
 C_r=\sum_i E_{ir}.
$$
These quantities use the actual posterior tables and the squared imbalance, including their input-dependent denominators. They are independent of how the polynomial square is grouped.

**Claim.** Neither of the following stronger estimates holds for signs.

* $\sum_{r\ge0}E_{ir}\le K\mu_i$ for every site and one fixed finite $K$.
* $C_r\le b_r I$ for every sign and one fixed sequence with $\sum_r b_r<\infty$.

In fact even the second assertion with an order chosen separately for every example is false. This leaves open the aggregate estimate $\sum_r C_r\le K I$ with a common finite $K$.

## 1. Family and posterior

Use [the earlier address example](../neighbors/ADDRESS.md). For even $k\ge2$ take $M=2^k$, fair address bits $y\in\{0,1\}^k$, a fair sign $s$ and $M$ fair independent data signs $x_j$. The sign is
$$
 f=\tfrac12(1+s)(-1)^{\sum_{a=1}^{k/2} y_{2a-1}y_{2a}}
                +\tfrac12(1-s)x_y .
$$
Call the $k+1$ frequency bits for $y,s$ the controls. Each control pattern occurs with each possible data pattern. All $2M$ coefficients with no data have magnitude $1/(2\sqrt M)$ by the product of two-bit transforms. All $2M^2$ coefficients with one data site have magnitude $1/(2M)$ by the indicator of the selected address. All others vanish. Thus controls are uniform and independent of the data label. The data label is empty with probability $1/2$ and equals the singleton $j$ with probability $\mu_j=1/(2M)$. Consequently
$$
                   I=k/2+1,\qquad H=(2+3k/2)\ln2 .
$$
Fix the step testing a data site $j$ in cycle $r$. Each site has been tested at least $r$ times and site $j$ exactly $r$ times. The control report histories have their true marginal law, independent of the data reports. Given the control reports let $p_c$ be the posterior probability of control pattern $c$. For each data pattern $h$ including the empty pattern $0_*$ define
$$
               g_h(X)=\sum_c \sigma_{ch}\sqrt{p_c}\,\chi_c(X),
$$
where $\sigma_{ch}$ are the original coefficient signs and $X$ is a fair assignment on the control inputs. These are all real unit polynomials for the same $p_c$.

For the past data reports use the reference distribution in which every data frequency is absent, and let $L_a$ be the likelihood ratio for data site $a$ under presence against absence. Thus $\mathbb E L_j=1$ and $L_j\le4^r$ pointwise. With the data sign at the tested site separated out, the unnormalized posterior is $A+x_j B$ with
$$
     A=\frac{g_{0_*}(X)}{\sqrt2}
                +\frac1{\sqrt{2M}}\sum_{a\ne j}\sqrt{L_a}\,x_a g_a(X),
         \qquad B=\frac{\sqrt{L_j}}{\sqrt{2M}}g_j(X).
$$
Its squared spatial norm $1/2+\sum_a L_a/(2M)$ is the actual density of the data histories with respect to this reference. It cancels in the homogeneous expression for the cost, yielding exactly
$$
                E_{jr}=\mathbb E\frac{4A^2 B^2}{A^2+B^2},           \tag{1}
$$
with zero contribution at a zero denominator. The expectation now uses the true control reports, reference data reports and independent fair input signs. Omitting the change of measure here would give an incorrect average.

## 2. A simultaneous lower bound

Let $c_*$ maximize $p_c$, with deterministic tie breaking. A single control bit with equal priors and $m$ reports has average optimal error at most $(4/5)^m/2$. Indeed sum the minimum of the two sequence probabilities times $1/2$ and use the geometric mean instead of the minimum, factoring by independent reports. By the union bound using these bit decoders for the whole pattern,
$$
                 \mathbb E(1-p_{c_*})\le(k+1)(4/5)^r/2 .
$$
For either $h=0_*$ or $h=j$, orthogonality gives
$$
  \mathbb E_X\big(g_h(X)-\sigma_{c_*h}\chi_{c_*}(X)\big)^2
                 =2(1-\sqrt{p_{c_*}})\le2(1-p_{c_*}).
$$
By Markov's inequality and a union bound, the probability that both absolute values lie in $[1/2,3/2]$ is at least $1-8(k+1)(4/5)^r$. There is no independence assumption on the two polynomials.

Suppose
$$
             16(k+1)(4/5)^r\le1,\qquad 0\le r\le k/2-2.            \tag{2}
$$
The event just described has probability at least $1/2$ and depends only on the controls. On that event, conditional also on the reference data reports, the nonconstant part of $A$ is symmetric under simultaneous reversal of the other data signs. Hence with probability at least $1/2$ it has the same weak sign as the constant part, implying $A^2\ge1/8$. Moreover
$$
             \frac{L_j}{8M}\le B^2\le \frac{9\,4^r}{8M}
                           \le\frac9{128}<\frac18.
$$
Thus on the intersection the integrand of (1) is at least $2B^2\ge L_j/(4M)$. The conditional probability over controls and input signs for every fixed reference data history is at least $1/4$. Using $\mathbb E L_j=1$ proves
$$
              \boxed{\quad E_{jr}\ge 1/(16M)=\mu_j/8,\qquad
                          C_r\ge1/16 .\quad}                       \tag{3}
$$
## 3. Quantifiers and the remaining gap

For one fixed data site in a growing family, (2) holds for all integers from $\lceil\ln(16(k+1))/\ln(5/4)\rceil$ to $k/2-2$. Their number is $k/2-O(\ln k)$. This rules out the first estimate. For each sufficiently large cycle $r$ choose the even integer $k=2r+4$. Both inequalities in (2) then hold because $(2r+5)(4/5)^r\to0$. More precisely one may take every $r\ge32$. The [integer checks](address_checks.py) give $16\cdot69\cdot4^{32}\le5^{32}$ and $4(2r+7)<5(2r+5)$ for $r\ge32$ by linearity. Since $I=r+3$, the envelope would need $b_r\ge1/[16(r+3)]$ for **every** sufficiently large integer $r$. The harmonic series rules it out. Even a uniform bound on a positive moment $\sum_r r^\epsilon C_r/I$ with $\epsilon>0$ fails by using the final positive fraction of the interval in (2) at fixed $k$.

The cost in this example is spread over many cycles and charged mainly against the control influence in the aggregate. The actual entropy is less than $3(\ln2)I$. The argument eliminates bounds that allocate influence separately to each data bit or allocate a summable budget to each cycle uniformly across all signs. It does not eliminate a bound that exploits dependence between sites and cycles for each individual sign.
