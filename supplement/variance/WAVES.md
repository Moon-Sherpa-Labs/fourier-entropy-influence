# A conditioning failure on an event of probability tending to one

This is a counterexample to a proposed intermediate step. It is an explicit family of Boolean signs whose **full** entropy-influence ratios tend to $2/\ln2$ bits, while the ratio inside one Fourier event tends to infinity. The event specifies a vanishing fraction of the typical conditional degree in number of controlled coordinates and retains almost all the probability. It retains a vanishing fraction of the influence.

## 1. Statement and construction

Use [FIBERS](FIBERS.md). For each integer $k\ge2$ put
$$
       m=2^k,\qquad n=m^4,\qquad L=km,\qquad P=2L.
$$
Take $k$ control bits, $n$ data bits and $A=[k]$. For $r$ modulo $P$ define an integer $a_r$ by
$$
      a_r=\min(r,m)\ \ (0\le r<L),\qquad
      a_{r+L}=m-a_r\ \ (0\le r<L).
$$
For a data input of Hamming weight $r$ take $u(x)=2a_r/m-1$. Use the minimum-cost extension
$$
             F(y,x)=\chi_A(y)(2\mathbf1_{\{y<a_{|x|}\}}-1),
             \qquad y\in\{0,\ldots,m-1\}.
$$
Thus the mean against $\chi_A$ on the control face is $u$. With $\mu=\mathbb E u^2$, $w$ the conditional mean data degree and $p^u$ the conditional Fourier law, we prove as $k\to\infty$
$$
 \begin{gathered}
   \Pr(S_y=A)=\mu\to1,\quad w\sim m^2/k,\quad
   \frac{H_{\rm bits}(p^u)}{w+k}=2k+O(\log k),\\
   I_x(F)=J(u)=mW(u)=m\mu w,\qquad
   \frac{H_{\rm bits}(F)}{I(F)}\longrightarrow 2/\ln 2 .            \tag{1}
 \end{gathered}
$$
In particular no fixed finite $C$ bounds $H(p^u)$ by $C(w+k)$ for all such derivatives. Even an additive allowance depending only on $k$ cannot repair a uniform coefficient of $w$ if $n$ is allowed to grow as in §5.

## 2. Mass and energy

For $R\sim{\rm Bin}(b,1/2)$, $b=n$ or $n-1$, the residue probabilities satisfy
$$
       \left|P\Pr(R\equiv j\bmod P)-1\right|
             \le (P-1)\exp(-2b/P^2)=o(k^{-a})
$$
for every fixed $a>0$. Expand the residue indicator by roots of unity. The nonconstant terms have modulus at most $\cos(\pi/P)^b$, using the binomial generating function, and $\cos(\pi/P)\le1-2/P^2$ by the chord bound for sine. Only a fraction $1/k$ of residues can have $|u|<1$. Thus $\mu\to1$. Each increment of $a$ is zero or $\pm1$, nonzero precisely on $[0,m-1]$ or $[L,L+m-1]$ modulo $P$. For each data direction the mean squared half-difference is therefore $(1+o(1))/(km^2)$ and its mean absolute half-difference is exactly $m$ times as large. This proves the energy and mass formulas, including $I_x(F)=J(u)$ by nesting. The total influence is $I_x(F)+O(k)$.

## 3. Entropy inside the event

In the conditional law sample a data label with probability proportional to its size times its squared coefficient. The resulting random degree $d\ge1$ has the distribution of $1+|T|$ in the normalized squared spectrum of the half-difference in one fixed direction. This follows by the same coefficient identity as in [WALK (3)](../radial/WALK.md), valid for any symmetric real function. After multiplying this difference by $m$, the function on $n-1$ bits is a step function $b$, equal to $1$ and $-1$ on the two ramp intervals of residues and zero elsewhere. Its mean square is $(1+o(1))/k$.

Flip each of those bits independently with probability $\delta=m^2/(n k^4)$ to obtain $X'$ from $X$. The difference of the input Hamming weights has mean zero and variance $(n-1)\delta$ because coordinates start fair. By Chebyshev it exceeds $m/k$ in absolute value with probability at most $1/k^2$. The initial weight lies within $m/k+1$ of a transition of $b$ with probability $O(1/k^2)$ by the residue estimate. Otherwise $b$ cannot change when the difference is at most $m/k$. Hence
$$
   \mathbb E^*\big[1-(1-2\delta)^{d-1}\big]
      =\frac{\mathbb E(b(X)-b(X'))^2}{2\mathbb E b^2}
      =O(1/k),
$$
where the star denotes the degree-weighted sampling. The equality follows by expanding in characters. Thus $\Pr^*(d>1+1/\delta)=O(1/k)$ because the integrand there is at least $1-e^{-2}$.

Symmetry makes the conditional data labels uniform given their degree. Using $\binom nd\ge(n/d)^d$ and the size bias,
$$
   \frac{H_{\rm bits}(p^u)}w\ge\mathbb E^*\log_2(n/d)
        \ge(1-O(1/k))\log_2\frac{n}{1+1/\delta}
        \ge 2k-O(\log k).
$$
Conversely the entropy of the membership bits is at most $n h_2(w/n)$ by subadditivity and concavity. Dividing by $w$ gives at most $\log_2(en/w)=2k+O(\log k)$. Since $k/w=O(k^2/m^2)$, these statements also give the first line of (1).

## 4. Full entropy

Fix $y$. The data sign $g_y(x)=2\mathbf1_{\{y<a_{|x|}\}}-1$ changes at the levels $y$ and $L+m-1-y$ modulo $P$. Distinct transitions are separated by at least $L-m+1$. The residue estimate gives $I(g_y)=(1+o(1))n/L$ uniformly in $y$. Thus the [symmetric sign bound](../radial/SYMMETRIC.md) together with [FIBERS (4)](FIBERS.md) already gives a bounded full ratio. The following sharper limit uses only [WALK](../radial/WALK.md) and FIBERS.

In WALK use nats. For any symmetric sign $g$ the gap between $M(g)$ and $H_{\rm nat}(g)$ in absolute value is at most $\ln(n+1)$. Indeed entropy is the entropy of degree plus the mean log multiplicity. For every $d$,
$$
   n h(d/n)-\ln(n+1)\le\ln\binom nd\le n h(d/n)
$$
by the binomial mode at parameter $d/n$, including the endpoints. Therefore it suffices to show $M(g_y)/I(g_y)\to2$ uniformly. The upper bound is WALK (1). In the positive series in WALK §1 truncate at a fixed $j_0$. Eventually no pair of weights at distance at most $2j_0$ can be separated by two transitions. The truncated expression for $g_y$ then equals the sum of the corresponding truncated threshold expressions.

Only thresholds with $|r-(n-1)/2|\le n^{2/3}$ are needed for the lower bound. The other thresholds have combined influence $o(n/L)$ even summed over all indices in this outer range. For a binomial count on $n-1$ bits, the probability outside that interval is at most $2\exp(-2 n^{4/3}/(n-1))$, by the exponential Markov bound using $\cosh t\le e^{t^2/2}$ on centered fair signs. Multiply by $n$ via WALK (2). In the central interval the fixed polynomial moments of the shifted path matrix of WALK §3 converge uniformly to the line-walk moments, since the finitely many local entries converge uniformly. Thus for each fixed truncation the lower limit of $M(g_y)/I(g_y)$ is at least the corresponding partial sum of the comparison series. Let $j_0\to\infty$ to get 2. The $\ln(n+1)$ error is negligible compared with $n/L$, so the same limit holds for the data sections. FIBERS (4) and $I(F)=\mathbb E_y I(g_y)+O(k)$ prove the last assertion of (1) after conversion to bits.

## 5. Consequences for proof attempts

The contribution of the event to full first moment is $\mu(w+k)$, a fraction asymptotic to $1/m$ of the whole. The sharp inequality (2) in FIBERS uses $J(u)$, larger than $W(u)$ by exactly $m$ here. A proposed uniform comparison based on the conditional quadratic energy would misuse this available budget.

The choice $n=m^4$ is only a convenient scale. For any proposed finite nonnegative additive function $A(k)$ choose an integer $n\ge m^4$ large enough that $n/(km^2)\ge k(1+A(k))$. The mass, energy and conditional entropy arguments remain valid with $w\sim n/(km^2)$, since the residue error only decreases and the same choice $\delta=m^2/(n k^4)$ still has $(n-1)\delta\le m^2/k^4$. Then $A(k)/w\to0$ and $H(p^u)/w\to\infty$. This disproves any universal estimate $H(p^u)\le Cw+A(k)$ in this formulation. In contrast no family here violates the Boolean inequality.
