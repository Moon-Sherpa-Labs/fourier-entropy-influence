# Reconstructing the uniform symmetric comparison

[The transfer proof](TRANSITIONS.md) includes a new counterexample to using the actual individual entropies. The following checks concern only the **common comparison**, which applies to each threshold in that proof. They retain its units, including the stronger explicit shortfall. They are separate from the [fixed-dimension maximum](../mixtures/MAXIMUM.md), which also uses a quantitative saving on merging terms.

## 1. What the new integer certificate checks

Write $N=2^n$, $L=\ln2$, $u=\sum_{j\le r}\binom nj$, $v=4u(N-u)$ and $i=2(n-r)\binom nr N$. Thus $V=v/N^2$ is the variance and $i/N^2$ is the influence. In nats let $P=N^2 M(f_r)$ and use $Z_*$ of [TRANSITIONS](TRANSITIONS.md). We need a lower bound on
$$
                 m=4Li-P-v(1+\ln Z_*-\ln V).
$$
The [new checker](independent_cert.py) uses only the standard library. It is a second implementation of the calculation. It reads neither previous decisions nor the other checker. It uses a new log series, computes the normalizer by summing exponentials of log binomial probabilities, and changes **degree** at each polynomial update. The [older integer proof](../mixtures/tilt_cert.py) uses scaled binary logs by squaring, exact binomial powers and an update in the cut **radius**.

With $Q=2^{64}$, suppose $a\le QL\le b$, $A\ge QP$, $B\ge Q\ln Z_*$ and $C\le Q\ln V$. Since $v,i>0$,
$$
        Qm\ge J=4ai-A-v(Q+B-C).
$$
The test in every case is $10000nJ>bi$, which implies $m/i>L/(10000n)$. Merely $J>0$ would be insufficient. For example, the only general guarantee from integer positivity would be $m/i\ge1/(Qi)$.

### Arithmetic

For any logarithm of a positive ratio, extract $2^k$ with the remaining ratio $s$ in $[1,2)$. Shifting the denominator when $k\ge0$ or the numerator otherwise preserves the ratio after extracting this power. A single adjustment suffices after using the bit-length difference. Sum the first 22 terms of $2\sum_{j\ge0}x^{2j+1}/(2j+1)$, $x=(s-1)/(s+1)$. Here $0\le x<1/3$ and $x=1/3$ also works for $\ln2$. The positive remainder is at most $9/(4\cdot45\cdot3^{45})<1/Q$. The two paths round every nonnegative operation down and up respectively, using the interval endpoints of $kL$ in their correct order. This includes $s=1$ and negative $k$.

For $d=1,\ldots,n$ take
$$
 W_d=n\ln n-d\ln d-(n-d)\ln(n-d)+\frac{4d(n-2d)^2}{5n^2},
$$
with $0\ln0=0$. Summing interval logs gives factorial logs. A lower bound $x/Q$ on $W_d-\ln\binom nd$ can safely be raised to zero if negative, since $\binom nd(d/n)^d(1-d/n)^{n-d}\le1$. Calculate a lower bound at scale $Q$ on $\exp(x/(2^{14}Q))$ by summing through the sixth power and rounding its nonnegative terms down by recurrence. The reciprocal rounded **up** and squared fourteen times with upward rounding bounds $Q e^{-x/Q}$ from above in scaled units. Summing these integers, taking at least $Q$, then an upper log gives $B$. No precision claim beyond the directions of the enclosures is needed.

For $n\le160$ write $P_d(t)=(1-t)^{d-1}(1+t)^{n-d}$. Its coefficient $K_r(d)$ at $t^r$ is the character sum through layer $r$ by dividing the layer polynomial by $1-t$. Start with $K_r(1)=\binom{n-1}r$ and use
$$
      K_r(d+1)=K_r(d)-K_{r-1}(d)-K_{r-1}(d+1)
$$
with negative indices zero, from $(1+t)P_{d+1}=(1-t)P_d$. This gives the exact unscaled shell weights $4\binom nd K_r(d)^2$ in units of $1/N^2$. The program checks that their sum, first moment and moment with multiplier $d(n-2d)^2$ equal $v,i,i[n+2r(n-r-1)]$. Multiplying by the upper prices yields $A$. For larger $n$ use the bounds in §2. The $r=0$ deduction keeps the saving $1/(5n)$ in **nats**, rounding the saving down.

The [results](independent.txt) show strict comparisons on all 6,480 representatives through 160 and 255,664 from 161 through 1,023. Reflection sends $r$ to $n-1-r$, giving $\lceil n/2\rceil$ representatives per dimension. The lower margins in bits per influence floored to nine decimals are $.001167005$ at $(30,0)$ and $.000467664$ at $(1023,0)$. The older second margin $.000381116$ uses the weaker saving $1/(5n)$ in **bits**. At $n=27$ a separate **lower** bound on the normalizer exceeds $1.621948$, so extending the large normalizer bound down to all dimensions would fail. In each summand use $e^{-x}\ge(1-x/1024)^{1024}$ for $x=.8d(1-2d/n)^2$, by $1-t\le e^{-t}$ and $0\le x/1024<1$. The resulting sum is rational. The [exact diagnostics](diagnostic_checks.py) include 5,120 overlaps with binary log enclosures from the earlier code, a cross-check rather than a premise of this proof.

[The direct profile checker](transition_checks.py) uses the same log routine on integer amplitudes. The periodic tests [here](increment_checks.py) instead take $Q=2^{n+40}$ and $J=\lfloor(n+46)/3\rfloor$ terms, verifying $9Q<4(2J+1)3^{2J+1}$ before using one unit for the tail. They compute $\ln(N/t)=(n-k)L-\ln(t/2^k)$ for $2^k\le t<2^{k+1}$.

## 2. Analytic reconstruction for all $n\ge1024$

Details and intermediate constants are in [LARGE](../mixtures/LARGE.md), [the rational endpoint tests](../mixtures/large_checks.py) and the [alternative endpoints](../mellin/endpoint_checks.py). The following reconstructs the dependence on the whole interval. With $x=1-2r/n>0$ write $D(x)=L-h((1-x)/2)$ and $F=m/i$.

* For $B_d=\binom nd(d/n)^d(1-d/n)^{n-d}$ the factorial comparison in LARGE follows by telescoping $0<\ln(s_j/s_{j+1})\le1/[12j(j+1)]$ for $s_j=j!e^j/j^{j+1/2}$. The expansion of $\operatorname{atanh}(1/(2j+1))$ gives this by bounding all higher odd denominators by three from below. Thus $s_n\le s_{n-d}$ and $s_d\ge e^{11/12}>5/2$. This gives $B_d\le .4/\sqrt{d(1-d/n)}$ for $1\le d<n$. Use $B_d\le1$ at $n$.
* For $Z$ the first two ranges $d\le n/64$ and $n/64<d<n/8$ use exponents at least $.75d$ and $.45d$. The bounds $.404[e^{-.75}+e^{-1.5}/(\sqrt2(1-e^{-.75}))]$ and $.43 e^{-7.2}/(1-e^{-.45})$ cost less than $.313$ and $.001$. Starting the second range at 16 is conservative, even for a non-integral boundary.
* In the middle range $n/8\le d\le3n/4$ with $|z|=|1-2d/n|\le.15$, use $.81/\sqrt n$ and exponent at least $.34nz^2$. In any interval of length $D$ the shifted grid has at most $1+nD/2$ points, including empty intervals. Integrate over superlevel heights in $(0,1)$ to obtain $1+(n/2)\sqrt{\pi/(.34n)}$ as an upper bound on the Gaussian sum. After multiplication the result is below $.81/32+.405\sqrt{1100/119}<1.257$ using $\pi<22/7$. The [squared comparison](diagnostic.txt) has positive slack $2899559/555206400$ after isolating the radical. On the rest of the middle range the exponent is at least $.00765n$, by the endpoint minima of $.4(1-z)z^2$ and its interior maximum at $2/3$. The bound $1.21\sqrt n e^{-.00765n}$ decreases here, as does $n e^{-.15n}$ on the last range. They cost less than $.016$ and $.001$. Hence $Z_*\le1.588<1.60$ and $\ln Z_*<.48$.
* The [walk calculation](../radial/WALK.md) bounds the first part of $P/i$ by $2L+8(1-L)(r+1)(n-r-1)/n^2\le2$. The derivative in an occupied direction is a single level indicator. Its first adjacency moment on the remaining $(n-1)$-cube is zero. Counting two-step returns gives $(n-1)+2r(n-r-1)$, so the square of adjacency minus identity as an operator, $(T-\mathrm{Id})^2$, gives the additional price $.8[n+2r(n-r-1)]/n^2$. For $r=0$ the uniform nonempty amplitudes allow the sharper $P/i\le2L-1/(5n)$ by retaining the first entropy-series term. These estimates are the ones used for $n>160$ in §1.
* [The binomial square identity](../mixtures/SQUARE.md) gives $v/i\le\min(2/(nx),1.64/\sqrt n)$. In addition $V\ge 2^{1-n}\binom nr$ by $u\le N/2$. The binomial law with parameter $r/n$ has mode $r$ and variance at most $n/4$. At least $3/4$ of the mass lies within distance $\sqrt n$ of the mean, hence the mode has mass at least $1/(4\sqrt n)$. Thus $-\ln V\le nD(x)+\ln(2\sqrt n)$.
* At $r=0$, $nF/2\ge .1-1-.48+2L+\ln(1-2^{-n})>.005$. For $1\le r\le n/32$, insert the upper price and the elementary binomial lower bound on $V$ to give $(n-2r)F/2\ge\ln\binom nr-3.414r-2.415$. In the product for the binomial coefficient each factor $(n-r+j)/j$ is at least $n/r$, and the first $\lfloor r/2\rfloor$ gain at least $31/16$ each. The resulting $r[\ln(n/r)-3.414]+.33(r-1)-2.415$ is concave in $r$ with both endpoints above one since $n\ge1024$. Near the middle, $x\le1.7/\sqrt n$, the bound $D(x)\le x^2/(2(1-x^2))$ gives $nD(x)<1.46$. Thus $F\ge4L-2-.4-.8/n-1.64(1+.48+1.46+\ln(2\sqrt n))/\sqrt n>.007$ by monotonicity from 1,024.
* For $1.7/\sqrt n\le x\le15/16$ use the price estimate with $(r+1)(n-r-1)\le r(n-r)+n$. Then $nxF/2\ge nxG(x)-(1+.48+1.628+\ln(2\sqrt n))$, where $G=L-D(x)/x-(1.2-L)(1-x^2)$. In $D(x)/x$ keep $x/2+x^3/12$ and bound higher terms by $(L-7/12)x^5$. Factoring gives $G\ge(1-x)(.186-.314x+.193x^2+.109x^3(1+x))$. The quadratic alone exceeds $.058$ by negative discriminant after subtracting $.058$. On the four intervals split at $1/8,1/4,3/4$ the bracket exceeds $.146,.107,.058,.138$ respectively. Use the smaller endpoint value of $x(1-x)$ on each. At $n=1024$ the minimum of the four resulting lower bounds for $nxG$ is $7.446$, while the subtrahend is less than $7.272$. Each lower bound grows at least as $\sqrt n$, and the subtrahend divided by $\sqrt n$ decreases by differentiation. Thus $nxF/2>.174$ uniformly. All ranges imply the required $F>L/(10000n)$.

These are analytic deductions with rational endpoint calculations. The integer enumeration ends at dimension 1,023.
