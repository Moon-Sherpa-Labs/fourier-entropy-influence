# Signed entropy changes under random restrictions

## Definitions and scope

Let $f\colon\mathbb F_2^n\to\{-1,1\}$, with the uniform input law, and use base two for entropy. The characters are $\chi_S(x)=(-1)^{S\cdot x}$ and the coefficients are expectations against these characters. Write $p_S=\widehat f(S)^2$, $S\sim p$, $d=|S|$, $H=H(S)$ and $I=\mathbb E d$. In direction $i$ the influence is the probability of disagreement after flipping $i$. Thus $I=2|\partial A|/2^n$ for either sign class $A$. Internal edges have zero weight, as in [the normalization check](../extremal/NORMALIZATION.md). Nothing below uses pruning or finite maximization.

For $0\le t\le1$ let $R_t$ include each coordinate independently with probability $t$. Fix all coordinates outside $R_t$ to independent uniform bits. Denote the resulting sign by $g_t$ and put
$$
 F(t)=\mathbb E H(g_t),\qquad B(t)=F(t)/t\quad(t>0),\qquad B(0)=0 .
$$
The entropy is taken **before** averaging the restricted signs. The polynomial $F$ has no constant or linear term because a sign on zero or one bit is a character up to sign. Thus $B$ extends polynomially to zero. In particular $B(1)=H$. Averaging squared coefficients over the fixed bits projects $p$ onto the free coordinates, by Parseval. Hence $\mathbb E I(g_t)=t I$ and the size of a Fourier label from a random restriction has the mixture law $\operatorname{Binomial}(d,t)$.

## 1. The two contributions to the derivative

For a sign $g$ on a set $R$, write $L$ for its own Fourier sample, $\mu_i=\Pr(i\in L)$ and
$$
 D(g)=H(L)-\sum_{i\in R}H(L_i\mid L_{-i}),\qquad
 U(g)=\sum_{i\in R}\sum_{T\subseteq R\setminus\{i\}}w_{iT}\psi(u_{iT}) .
$$
Here $a=\widehat g(T)$, $b=\widehat g(T+i)$, $T+i=T\cup\{i\}$, $w_{iT}=a^2+b^2$, $u_{iT}=b^2/w_{iT}$ and
$\psi(u)=1-h_2(1/2+\sqrt{u(1-u)})$. Zero weights are omitted. Both quantities are nonnegative by the entropy chain rule and the one-bit entropy bound. Use zero for empty sums.

With $\mathbb E_i$ denoting a uniform fixing of bit $i$, the pair formula of [the earlier restriction analysis](../upper/RELAXATION.md) gives
$$
 H(g)-\mathbb E_iH(g|i)=H(L_i\mid L_{-i})+\sum_T w_{iT}\psi(u_{iT}).
$$
Indeed the coefficients after fixing $i$ are $a+b$ or $a-b$, each choice equally likely. In particular $U(g)-D(g)$ is exactly $(|R|-1)H(g)-\sum_{i\in R}\mathbb E_i H(g|i)$.

For a function of a random subset, differentiating its expectation in $t$ sums, over each coordinate, the expectation of the change from forcing it absent to forcing it present. This follows by first assigning separate parameters, when the expectation is affine in each one. Multiplying by $t$ counts the change once at each included coordinate. The outside fixings agree in law in the two calculations. Consequently
$$
 \boxed{\quad tF'(t)-F(t)=\mathbb E[U(g_t)-D(g_t)],\qquad
 H=\int_0^1\frac{\mathbb E U(g_t)-\mathbb E D(g_t)}{t^2}\,dt .\quad} \tag{1}
$$
Each integral separately is finite for fixed $n$ since both quantities vanish at zero and one free bit. The expectations contain all restrictions, including constants. No random ratio with zero denominator is used.

For a partition into two independently colored groups at equal probabilities one obtains the expected split difference $F(1)-2F(1/2)=B(1)-B(1/2)$. Applying this inside a restriction at $t$ gives $t[B(t)-B(t/2)]$. In particular summing these differences over the nodes of a random binary splitting procedure is a signed telescoping sum.

## 2. A bound with a logarithmic degree cost

For $0\le u\le1$,
$$
 \psi(u)\le4u(1-u),\qquad \psi(u)\le c u,\qquad c=2/\ln2 .
$$
The first follows from $h_2(x)\ge4x(1-x)$. To see the latter entropy inequality, expand
$1-h_2((1+z)/2)=\sum_{k\ge1} z^{2k}/[(2k)(2k-1)\ln2]$
by integrating the series for $\operatorname{atanh}$, with endpoints by monotone convergence. The positive coefficients sum to one. The second bound on $\psi$ follows by integrating $\operatorname{atanh} z\le z/\sqrt{1-z^2}$ from zero to $2\sqrt{u(1-u)}$, giving $\psi(u)\ln2\le 2\min(u,1-u)$.

For each $i$ the weights $w_{iT}$ sum to one and their weighted mean of $u_{iT}$ is $\mu_i$. Also $|\widehat g(\{i\})|\le\mu_i$ because this coefficient is the mean of the signed half-difference on $i$, taking values $0,\pm1$. Thus
$$
 U_i(g)\le4\mu_i(1-\mu_i)
       \le4(\mu_i-\widehat g(\{i\})^2),\qquad
 U(g)\le\min\{c I(g),4\,\mathbb E_L[|L|\mathbf1_{\{|L|\ge2\}}]\}.
$$
By the binomial mixture, defining terms multiplied by $d=0$ to be zero, we get
$$
 B'(t)\le\frac1t\min\{c I,\ 4\,\mathbb E_p d[1-(1-t)^{d-1}]\}.          \tag{2}
$$
In particular, with $\mathcal H_j=\sum_{\ell=1}^j 1/\ell$ and $\mathcal H_0=0$,
$$
 \boxed{\quad H\le4\sum_{S:\,d\ge2} p_S d\,\mathcal H_{d-1} .\quad}      \tag{3}
$$
Integrate the geometric sum for $[1-(1-t)^{d-1}]/t$ to obtain (3). On the sign with one exceptional vertex of the square, $H=2$ and the sum before multiplication by four equals $1/2$. Thus the factor in this particular formula is sharp. The cost per unit of influence may still grow logarithmically with degree.

For $I>0$ put $m=\mathbb E d(d-1)/I$. Integrating (2) with the estimate $1-(1-t)^{d-1}\le(d-1)t$ yields
$$
 \frac HI\le
 \begin{cases}
 4m & 4m\le c,\\
 c[1+\ln(4m/c)] & 4m>c .
 \end{cases}                                                         \tag{4}
$$
This also gives, for any $0<s\le t\le1$,
$B(t)-B(s)\le c I\ln(t/s)$. In particular if $f$ realizes the largest ratio $C$ up to its dimension, then
$$
       0\le C I-B(t)\le c I\ln(1/t).
$$
The first inequality uses maximality on every restricted sign. The second holds for every sign with $C=H/I$. These estimates are dimension-free only with additional parameter bounds.

## 3. Signed cancellation is essential for this argument

[The oscillation construction](OSCILLATIONS.md) gives signs with $H\le 2I$ on which both of the following quantities divided by $I$ tend to infinity.
$$
 \int_0^1 (B'(t))_+\,dt,\qquad
 \sum_{j\ge0} (B(2^{-j})-B(2^{-j-1}))_+ .
$$
Here $x_+=\max(x,0)$. In particular discarding $D$ in (1), taking the positive part even **after** averaging the signs, or discarding negative expected splits separately can all introduce an unbounded factor. This occurs already among quadratic signs. Exact maximizers are not asserted in the construction.

A different tempting estimate is $U(g)-D(g)\le2I(g)$ at every sign, suggested by uniform spectra of disjoint quadratic pairs. It already fails in dimension four. Take the sign positive precisely at the vertices $9,11,15$, numbering coordinates from the least significant bit. There are two internal edges and eight boundary edges, so $I=1$. Its unnormalized Walsh coefficients are
$$
 (-10,-6,-2,2,2,-2,2,-2,-6,6,2,-2,-2,2,-2,2).
$$
Their squared magnitudes yield $H_4=6-(25\log_2 25+27\log_2 9)/64$. The eight single-bit restrictions have one-bit-average sum over the four directions equal to $2+2H_3$, where $H_3=4-9\log_2(9)/16$ is the entropy of the one-exception sign on three bits. For each outside direction 0 or 3 the two entropies are zero and $H_3$. For each of the two other directions they are $2$ and $H_3$. Thus
$$
             U-D=3H_4-2-2H_3
                 =8-(75\log_2 25+9\log_2 9)/64>2 .
$$
The last comparison is $25^{75}9^9<2^{384}$ in integers. The excess is about $0.11221$. This refutes that proposed numerical improvement. It does not invalidate (1)–(4).
