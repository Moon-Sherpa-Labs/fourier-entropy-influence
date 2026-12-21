# Simultaneous bounds on conditional entropies

Fix **any** split of the inputs of a fair Boolean sign $F$ into $n\ge1$ data bits $x$ and $k\ge0$ controls $y$. Use nats. Write $(S,A)$ for its Walsh label, with law $p_{S,A}$, where $S$ is the data part and $A$ the controls. Use
$$
 d=|S|,\quad a=|A|,\quad p_S=\sum_A p_{S,A},\quad
 \mu_A=\sum_S p_{S,A},\quad q_A(S)=p_{S,A}/\mu_A,\quad
 w_A=\mathbb E_{q_A}d,\quad I_x=\mathbb E d,\quad I_y=\mathbb E a .
$$
Omit zero masses throughout. Put $L=\ln n$. Define the following cost, zero on the empty set,
$$
             g(S)=d\min\{2\ln d,\ln(n/d)\}\qquad(d>0).
$$
We obtain
$$
 \boxed{\quad\sum_{S,A}p_{S,A}
       [\ln(1/q_A(S))-g(S)-3|A|]_+\ \le\ 53 I_x .\quad}           \tag{1}
$$
In particular the right side needs **only data influence**. This controls arbitrary selections of individual entries, including those with atypically large conditional surprise. Applying a separate bound with right side $I_x$ to every row could lose a factor $2^k$.

[The sharp profile](PRICE.md) gives the infimal linear coefficient in place of 3, allowing the constant on the right to vary.

## 1. Transfer through the control transform

For an arbitrary common cost $g(S)\ge0$ on nonempty data labels put
$$
 b_S(y)=\mathbb E_x F(y,x)\chi_S(x),\qquad
 Z_y=\sum_{S\ne\emptyset} b_S(y)^2[\ln(1/b_S(y)^2)-g(S)]_+ .
$$
For every $\alpha>2\ln3$, let $\gamma=1/4-(\ln3)/(2\alpha)>0$. We claim
$$
 \sum_{S\ne\emptyset,A}p_{S,A}[\ln(1/p_S)-g(S)-\alpha a]_+
       \le\mathbb E_y Z_y+(2/\gamma)\Pr(S\ne\emptyset).           \tag{2}
$$
This step holds for real tables as well, using nonempty squared mass instead of probability on the right.

For each $S$ with $p_S>0$, use $r=b_S/\sqrt{p_S}$. It has squared norm one, and its squared Walsh law in $y$ is $p_{S,A}/p_S$. Write $D=\ln r^2$, integrating it under the measure $r^2\,dy$ with $dy$ uniform. Let $P_t$ project onto control degrees satisfying $\alpha a<t$.

For any polynomial $h$ in independent signs of degree at most $m$, $\|h\|_4\le3^{m/2}\|h\|_2$. In fact $\|h\|_4^2\le\sum_A3^{|A|}\widehat h(A)^2$. To prove this split $h=u+y_k v$, expand the fourth power and use Cauchy–Schwarz. The mean is at most $(\|u\|_4^2+3\|v\|_4^2)^2$, and induction starts at a constant. Therefore for $t>0$,
$$
 \begin{aligned}
 \|P_t(r\mathbf1_{D>t})\|_2
 &\le \sup_{\substack{P_t h=h\\ \|h\|_2=1}}
                       \|h\mathbf1_{D>t}\|_2\\
 &\le 3^{t/(2\alpha)}(\Pr_{dy}(r^2>e^t))^{1/4}
 \le e^{-\gamma t}.
 \end{aligned}
$$
Here the first step is duality and Cauchy–Schwarz, the second uses the fourth moment, and the last is Markov's inequality. Thus
$$
 \sum_{\alpha a<t}p_{S,A}/p_S=\|P_t r\|_2^2
                \le\int_{D\le t}r^2\,dy+2e^{-\gamma t}.
$$
Indeed the corresponding norms before squaring are both at most one and the first exceeds the second by at most $e^{-\gamma t}$. This allows **arbitrary interference** of the low and high input values.

Integrate over $0<t<G$ with $G=[\ln(1/p_S)-g(S)]_+$. The left side gives the desired clipped loss divided by $p_S$. If $G>0$, the integral of the first term is at most
$\int [G-D]_+ r^2\,dy$, exactly the section loss divided by $p_S$. If $G=0$ the integral is zero. Multiply by $p_S$ and sum. This proves (2).

Replacing $p_S$ in the logarithm by $q_A(S)$ costs at most $\Pr(S\ne\emptyset)/e$ in (2), by $u\ln_+(p/u)\le p/e$ applied to $u=q_A(S)$ and averaged with weights $\mu_A$. For $S=\emptyset$ pay the entire conditional term, at most $\sum_A\mu_A(1-q_A(\emptyset))=\Pr(S\ne\emptyset)$ since $\eta(u)\le1-u$. In particular the transfer error vanishes for a sign independent of all data bits, even if $I_y$ is large.

## 2. Costs for the sections

With $g$ as in (1), the sections $F(y,\cdot)$ are signs. For each of them the positive part for the first cost $2d\ln d$ sums to at most 16 times section influence by [RANGE](RANGE.md). For the second cost $d\ln(n/d)$ the corresponding factor is at most $3\ln2+1+1/e$ by [the counting estimate](../sampling/ENVELOPE.md). This uses the entropy of the degree, including the possibility of degree zero, and the uniform comparison within each positive degree. Since taking a minimum costs at most the sum of the two positive parts, $\mathbb E Z_y\le20 I_x$. Now (2) for $\alpha=3$ gives (1), since $\Pr(S\ne\emptyset)\le I_x$ and $20+2/\gamma+1+1/e<53$. For example $\ln3<1.1$ gives $2/\gamma<30$ and $1/e<1$.

## 3. Which rows can matter for FEI?

By convexity of the positive part and $g(S)\le(2/3)Ld$, (1) implies
$$
       \sum_A\mu_A[H(q_A)-(2/3)L w_A-3|A|]_+\le53I_x.              \tag{3}
$$
In particular fix $\epsilon>0$ and $L\ge9/2$. Let $\mathcal B$ be **all** rows with $w_A+|A|>0$ and
$$
             H(q_A)/(w_A+|A|)\ge (2/3+\epsilon)L .
$$
Then
$$
   \sum_{\mathcal B}\mu_A(w_A+|A|)\le\frac{53I_x}{\epsilon L},
   \qquad
   \sum_{\mathcal B}\mu_A H(q_A)
                  \le 53\frac{2/3+\epsilon}{\epsilon}\, I_x.
$$
Indeed $(2/3)L\ge3$ and the loss in (3) pays at least a fraction $\epsilon/(2/3+\epsilon)$ of entropy in these rows. This is uniform in the number of control bits and in the size of the selected family. It includes all rows attaining the leading asymptotic of [the single-event problem](FACES.md).

For any choice of a nonnegative cost on nonempty data labels, the transfer (2) reduces the row problem to the same cost on the **ordinary data signs**, with a fixed price for control degree. In particular one can replace $g(S)$ in (1) by $2d\ln d$ alone. A high conditional entropy per unit degree at bounded data degrees is then inexpensive in aggregate.

There are two limits. The row statements do not pay the marginal entropy of $A$. Also the remaining rows may have unbounded ratio below $(2/3+\epsilon)L$. Taking $k=0$ already includes the original problem. A dimension-free estimate with a fixed linear data cost uniformly over all splits would imply FEI and, by (2), would also follow from FEI. The present estimate makes no such assumption and still has a logarithmic data price.
