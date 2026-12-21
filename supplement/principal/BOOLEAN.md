# What the two estimates yield for genuine signs

Use $n\ge1$ data signs $x$, $k\ge0$ control signs $y$, all independent and fair. For $F(y,x)\in\{-1,1\}$ write
$$
 b_S(y)=\mathbb E_x F(y,x)\chi_S(x),\quad
 p_{S,A}=\widehat b_S(A)^2,\quad p_S=\mathbb E b_S^2,\quad
 \mu_A=\sum_S p_{S,A},\quad q_A(S)=p_{S,A}/\mu_A .
$$
Use $d=|S|,a=|A|$, $I_x=\mathbb E d$, $I_y=\mathbb E a$, $V=\Pr(d>0)$ under the joint Walsh law, and nats. Omit zero weights. The data price on positive degrees is $g(d)=\min(2d\ln d,d\ln(n/d))$ and $g(0)=0$. Write
$$
  \mathcal L(Q)=\sum_{S,A}p_{S,A}[\ln(1/q_A(S))-g(d)-Q(a)]_+.
$$
We give two different bounds. The second uses the indicator estimate proved below.

## 1. Arbitrary splits and an explicit error

For $Q(a)=2a$ or $Q(a)=P(a)=k\psi(a/k)$ as in [TRANSFER](TRANSFER.md), set $J=\sum_{S\ne\emptyset,A}p_{S,A} Q(a)\le2I_y$. Then for $R\ge2$,
$$
 \begin{split}
 \mathcal L(\beta Q)&\le20 I_x+(1+1/e+c_Q R)V,\\
 \mathcal L(Q)&\le20 I_x+(1+1/e+c_Q R)V+J/[3(R^2-1)],\\
 \mathcal L(Q)&\le31 I_x+5 V^{2/3}J^{1/3}.                        \tag{1}
 \end{split}
$$
Here $\beta=R\operatorname{atanh}(1/R)$, $c_P=4$, $c_{2a}=\ln2$. In fact apply the comparison for $r=b_S/\sqrt{p_S}$ at $t=\ln(1/p_S)-g(d)$ to every positive nonempty data label. Its spatial loss in original units is $\mathbb E_y b_S^2[\ln(1/b_S^2)-g(d)]_+$. Summing costs at most $20I_x$ by [JOINT §2](../lattice/JOINT.md), which uses only ordinary data sections. Replacing $p_S$ by $q_A(S)$ in the logarithm costs at most $V/e$ by $u\ln_+(v/u)\le v/e$ averaged in $A$. The empty data outcome costs at most $V$ by $u\ln(1/u)\le1-u$. This gives the first two estimates, and the third follows with $R=\max(2,(J/V)^{1/3})$ and $V\le I_x$. At $V=0$ all losses vanish. One can also use the smaller sum with each $Q$ in $J$ truncated at $[\ln(1/p_S)-g(d)]_+$.

In particular a control price $(1+\epsilon)Q$ suffices with a coefficient of $I_x$ of order $1+\epsilon^{-1/2}$ by taking $R=\max(2,\sqrt{1+1/(3\epsilon)})$. This quantitative bound improves the dependence supplied by [PRICE](../lattice/PRICE.md). [The real comparison](LOWER.md) needs this order. It is not known here to be necessary for signs.

## 2. A constant at the linear endpoint for signed indicators

Suppose $|B|\le1$ and $B$ is supported on a set of probability $b>0$ in the control cube. Set $t=\ln(1/b)$. Then, for an absolute constant $C$,
$$
          \sum_A\widehat B(A)^2[t-2a]_+\le C b.                   \tag{2}
$$
To prove this take $t$ sufficiently large and put $R=t^{1/3}$, $\rho=e^{-2/R}$ and $\delta=\tanh(1/R)$. Take input pairs $Y,Y'$ of correlation $\rho$ as in [NOISE](NOISE.md). Using $v_+\le(R/e)e^{v/R}$ and Parseval on correlated pairs gives
$$
 \begin{split}
 \sum_A\widehat B(A)^2[t-2a]_+
   &\le(R/e)e^{t/R}\mathbb E B(Y)B(Y')\\
   &\le C R e^{t/R} b^{1+\delta}
                    e^{C\delta\sqrt{1+\delta t}}/\sqrt{1+\delta t}.
 \end{split}
$$
The second line bounds the product by the joint support indicator. Now $\delta\asymp1/R$, $\delta\sqrt{1+\delta t}=O(1)$ and $0\le1/R-\delta\le1/(3R^3)$ by integrating $1-\tanh^2 u$. The right side is $O(b)$. Bounded $t$ follows from Parseval with a larger constant. The empty support has zero contribution. More precisely for $t$ sufficiently large the same argument at a cut $t-h$, $h\ge0$, gives $C b e^{-h/R}$. Without the factor $1/\sqrt{1+\delta t}$ this reasoning would leave an unbounded error.

For example, for an arbitrary sign $F$ and any coordinate $i$ of positive influence $v_i$, its signed derivative on the remaining cube is a signed indicator of mass $v_i$. Thus
$$
 \boxed{\quad \sum_{T\ni i} p_T
       [\ln(1/v_i)-2(|T|-1)]_+\le C v_i.\quad}                    \tag{3}
$$
Here $T$ denotes the whole frequency. This is an estimate on every selection, even when most of the derivative energy lies at higher degrees. It is stronger than bounding only the signed difference of the two expectations. Summing (3) yields a remainder $CI$ at this exact slope. The charged term in that sum can be quadratic in degree.

## 3. When the endpoint suffices with only data influence

For a nonempty label $S$ with $p_S>0$ split $b_S$ into tables $B_j$ supported where
$e^{-j-1}<b_S^2\le e^{-j}$, $j=0,1,\ldots$. Put $p_j=\mathbb E B_j^2$ and $c_j=\Pr(B_j\ne0)$. Then $e^{-j-1}c_j\le p_j\le e^{-j}c_j$. With $t=\ln(1/p_S)-G$ for any $G\ge0$, (2) gives
$$
  \sum_A\widehat B_j(A)^2(t-2a)_+\le
        [Ce+(j+1-G)_+]p_j.                                      \tag{4}
$$
Indeed apply (2) on $c_j$ to $e^{j/2}B_j$, then use $t-\ln(1/c_j)\le j+1-G$. By the triangle inequality for the weighted Euclidean norm of Fourier coefficients, the square root of the full loss is bounded by the sum of the square roots in (4). This includes interference of either sign.

For $G=0$ the resulting loss is at most $C'\mathbb E|b_S|$, by Cauchy–Schwarz with $\sum_{j\ge0}(1+j)e^{-j/2}<\infty$ and $\sum e^{j/2}p_j\le\mathbb E|b_S|$. When $d=1$, $|b_{\{i\}}(y)|\le I_i(F(y,\cdot))$ by the signed derivative formula. Consequently
$$
 \boxed{\quad
  \sum_{|S|=1,A}p_{S,A}[\ln(1/q_A(S))-2a]_+\le C'' I_x .
 \quad}                                                          \tag{5}
$$
The replacement in the logarithm costs at most $V/e$ as in §1. There is **no restriction on the number of data or control sites or on the degrees of the sections** in (5). It proves the exact linear endpoint for the entire conditional estimate if all data sections are constants or signed dictators. This includes the sharpness examples in PRICE. More generally, if each nonzero $b_S$ for $S\ne\emptyset$ has a single absolute value on its support, (4) and the section estimate in §1 give $\mathcal L(2a)\le C''' I_x$. Indeed there is a single bin and $j+1-G\le1+\ln(1/b_S^2)-G$ there. The same proof works with any fixed number of occupied bins at the cost of that factor.

## 4. The remaining term for general sections

For each nonempty $S$ let $G=2d\ln d$ and define
$$
 E_S=\left(\sum_{0\le j\le G}\sqrt{p_j}\right)^2 .
$$
Then one has
$$
 \mathcal L(2a)\le C\left(I_x+\sum_{S\ne\emptyset} E_S\right)
                                                                  \tag{6}
$$
with an absolute constant. The high-amplitude bins $j\le G$ cost at most $Ce E_S$ by (4). To bound the rest, group the indices $j>G$ into blocks $G+ld<j\le G+(l+1)d$ with $l=0,1,\ldots$. For each block with total mass $m_l$ first use the common cutoff $t_l=t-(l+1)d-1$. The contribution of each bin at that cutoff is at most $Ce p_j$, so the contribution of the block sum is at most $Ce d m_l$. Returning to $t$ adds at most $((l+1)d+1)m_l$ by disjoint spatial supports and Parseval. Sum the square roots over $l$ and use Cauchy–Schwarz with $\sum_{l\ge0}(l+2)e^{-l/4}<\infty$. After squaring, the total for those blocks is at most
$$
 C d\sum_l e^{l/4}m_l
 \le C\,\mathbb E_y d^{1/2}|b_S(y)|^{2-1/(2d)}.
$$
The inequality follows from $\ln(1/b_S^2)>G+ld$ on each such bin. The sum of this last expression is $O(I_x)$ by [the ordinary section moment bound](../selection/BOUNDARY.md) with $\theta=1/4$. Combining high and low amplitudes costs a factor of two. This proves the estimate for the first data charge $G$ after the replacement of the logarithm and treatment of the empty set from §1. We now give a separate bound for the other charge. The positive part for the minimum costs at most the sum.

## 5. The counting charge at the exact endpoint

In fact
$$
 \sum_{S,A}p_{S,A}
       [\ln(1/q_A(S))-d\ln(n/d)-2a]_+\le C I_x                    \tag{7}
$$
with absolute $C$ for **all** signs, using zero data charge at $d=0$. There is no dependence on the number of controls. For $V=0$ the result is immediate. Otherwise first describe a nonempty data label under $p_S/V$. Use masses $2^{-d}$ on positive degrees and the uniform law within each degree. This subprobability and $u\ln_+(v/u)\le v/e$ show that
$$
 \sum_{S\ne\emptyset} p_S[\ln(V/p_S)-d\ln(n/d)]_+
               \le (1+\ln2)I_x+V/e
$$
by $\binom nd\le(en/d)^d$. It remains to pay $\ln(1/V)$ at the linear control price. Dropping that price would lose $\ln(1/V)$ per unit nonempty mass when a dictator is activated on a rare control event.

Draw $x,x'$ independently, and put $B_{x,x'}(y)=(F(y,x)-F(y,x'))/2$. This is a signed indicator. Write $E$ for the disagreement event, $b_{x,x'}=\Pr_y(E)$, $c_y=\Pr_{x,x'}(E)$ and $\bar b=\Pr(E)=V/2$. The last equality follows by variance of a sign and partial Parseval. For each $A$,
$$
 \mathbb E_{x,x'}\widehat B_{x,x'}(A)^2
                       =\tfrac12\sum_{S\ne\emptyset}p_{S,A}.
$$
This follows by applying the two-copy variance formula to $\mathbb E_y F(y,x)\chi_A(y)$. By (2) and the shift of cutoff from $\ln(1/b_{x,x'})$ to $\ln(1/V)$,
$$
 \tfrac12\sum_{S\ne\emptyset,A} p_{S,A}[\ln(1/V)-2a]_+
       \le C\bar b +\mathbb E_{x,x'} b_{x,x'}\ln_+(b_{x,x'}/\bar b).
$$
The positive-part expectation is at most $\bar b/e+\mathbb E_y c_y\ln(1/c_y)$. Indeed the negative part costs at most $\bar b/e$. The signed expectation divided by $\bar b$ is the relative entropy of $(x,x')$ conditioned on $E$ against the original pair. That conditional law is a mixture over $y$ drawn given $E$, each component uniform on a set of pair probability $c_y$. Convexity of relative entropy by the log-sum inequality gives the stated estimate. At zero $c_y$ omit the component.

Now $c_y=v_y/2$ where $v_y$ is the variance of the data sign at $y$. The elementary sign flag bound of [ENVELOPE §1](../sampling/ENVELOPE.md) gives $v_y\ln(1/v_y)\le2(\ln2) I(F(y,\cdot))$ and $v_y\le I(F(y,\cdot))$. Average, and use §1 for the replacement of the logarithm and the empty data label. This proves (7), completing (6).

## 6. Scope

Equation (6) gives a sufficient condition $\sum E_S=O(I_x)$ for the exact linear price in the original question of [PRICE](../lattice/PRICE.md). Having at most $O(d)$ occupied high-amplitude bins per data label suffices by Cauchy–Schwarz. Without further restrictions the simple bound is $E_S\le(1+2d\ln d)p_S$. This still permits a growing cost per unit degree. The separate counting estimate (7) leaves no such term for that price. Even the full conditional bound would leave the control marginal entropy and a logarithmic data charge. In fact [the width construction](WIDTH.md) shows that a uniform bound on this particular sum of squares would imply FEI. [The sharp correction](SHARP.md) allows a saving of order $a^{1/3}$ in (2)–(7), with a matching obstruction even on singleton labels. None of (1)–(7) proves universal FEI.
