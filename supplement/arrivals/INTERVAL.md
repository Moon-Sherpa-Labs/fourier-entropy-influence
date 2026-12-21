# An interval test on a public parameter and a marked-coordinate comparison

Use [FLOW](FLOW.md) in nats and an initial unit table. Here $H=\mathcal H(u)$ and $S$ has the squared Walsh law. Define
$$
 D=H-\sum_i H(S_i\mid S_{-i}),\qquad
 E=\sum_i\mathbb E\eta(\Pr(S_i=1\mid S_{-i})),\qquad
 \eta(v)=-v\ln v ,
$$
where $S_i$ is the occupancy bit. Here $D$ denotes the dual total correlation. The entropy chain rule gives $D\ge0$. Since $\eta(1-v)\le v$,
$$
                        H-D-I\le E\le H .
$$
## 1. Comparing the rate with the original entropy

Generate $R$ by retaining each member of $S$ independently with probability $q<1$. Write $r=1-q$ and $v_i=\Pr(S_i=1\mid R_{-i})$. With $j,l,k,b$ of FLOW (4),
$$
 j(q)=\sum_i\mathbb E\left[v_i\ln\frac{1-qv_i}{r v_i}\right]\ \ge\
 e(q):=\sum_i\mathbb E\eta(v_i)\ \ge\ E .                        \tag{1}
$$
Given $R_{-i}$, the event $i\notin R$ has probability $1-qv_i$. The conditional probability of a still unreported occupation on this event is $r v_i/(1-qv_i)$. Use this in $J_i$ of FLOW and divide by $r$. The second comparison follows by conditional Jensen since $R_{-i}$ is obtained from $S_{-i}$ with independent coins. The same reasoning gives that $e(q)$ is nonincreasing, by achieving a smaller retention by thinning an already retained set. Also $0\le j(q)-e(q)\le I\ln(1/r)$.

For every measurable set $B\subseteq[0,1]$ of length $\beta>0$,
$$
 \boxed{\quad
 H\le\frac1\beta\int_B l(q)\,dq+D+I+\frac{2I}{\beta},\qquad
 \int_0^1 |l(q)-H|\,dq\le 2D+4I .\quad}                           \tag{2}
$$
Indeed $l\ge H-D-I-k$ by (1), and $\int k\le2I$. Also $\int j=H$ and $j\ge H-D-I$, so $\int|j-H|\le2(D+I)$. Apply the triangle inequality. A particularly useful version for the entire tail $B=[a,1]$, $0\le a<1$, is
$$
                  H\le\frac1{1-a}\int_a^1 l(q)\,dq+D+3I .         \tag{3}
$$
This uses the tail estimate $\int_a^1 k\le2(1-a)I$ of FLOW. No uniformity in the dimension is required to pass to the limit at the endpoint of one fixed finite table.

Now take a sign maximizing $H/I$ among nonconstant signs through a given dimension. Then $D\le2I$. Indeed on deleting site $i$ by a uniform input fixing, the mean energy drops by $I_i$, so maximality forces the mean entropy drop to be at least $(H/I)I_i$. The exact drop is $H(S_i\mid S_{-i})+\mathsf I(X_i;S_{-i})$, with the mixed law obtained by taking the Walsh transform only on the remaining coordinates. The last term is at most $2I_i$ by the two-point input deficit bound on each pair of amplitudes in that law, as in [the deletion calculation](../collars/DELETION.md). Sum over all $i$. A constant child has zero entropy and energy. In this argument one-bit signs have deterministic Walsh labels.

In particular the following conditions are equivalent for the sign problem.

* One finite $C$ bounds $H/I$ in all dimensions.
* There are finite $M$ and fixed $\beta>0$ such that for each dimension one can choose a maximizing nonconstant sign and a measurable set of $q$'s of length at least $\beta$ on which $l(q)\le M I$.
* There is a finite $M'$ such that for each dimension one can choose a maximizing nonconstant sign and **some** $0\le a<1$ with mean of $l(q)$ over $[a,1]$ at most $M'I$.

For the first implication use $\int l\le H$ on every sign and Markov, taking e.g. $M=2C$ and $\beta=1/2$, or $a=0$ and $M'=C$. Conversely (2) gives $C\le M+3+2/\beta$ and (3) gives $C\le M'+5$. At a maximizer the average absolute deviation of $l(q)/I$ from $H/I$ on $[0,1]$ is at most eight. Thus if the ratios diverge at a sequence of maximizers the normalized local cost must diverge in measure there. This is a necessary behavior under unboundedness, not a construction with that behavior.

## 2. Comparing individual logarithms

There is also a comparison keeping the site, the retained set and an input pair. Assume $I>0$. Choose a marked label by
$$
               \Pr(S=s,\text{mark}=i)=\mathbf1_{i\in s}p_s/I .
$$
Given these data, include each **other** member in $R$ with probability $q$, never include the mark. Use the table $u_R$ of FLOW (1). For its $i$th input pairs draw $x_{-i}$ with density $Q/I_i(u_R)$ relative to the uniform complementary cube. This is defined almost surely because under the marked law
$$
              \Pr(i,R)=I_i(u_R)/(r I).
$$
Using the unmarked original law for all conditional probabilities, put
$$
 Y_*=-\ln \Pr(S_i=1\mid S_{-i}),\quad
 Y_q=-\ln v_i,\quad Y_R=\ln(m_R/I_i(u_R)),\quad Z_q=\ln(w/Q).
$$
In $Y_q$ use $R_{-i}=R$. In $Z_q$ use the selected input pair of $u_R$. All four variables are finite almost surely. Their means are $E/I,e(q)/I,j(q)/I,l(q)/I$, respectively.

For each $q$, the marked expectation of $\exp(Y_*-Y_q)$ is at most one. Indeed condition on $i,R$ and use the conditional distribution of $S_{-i}$ under the unmarked law tilted by $\Pr(S_i=1\mid S_{-i})/v_i$. The reciprocal tilt integrates to at most one, with no contribution from points excluded by a zero numerator. Likewise $\mathbb E_{\rm mark}\exp(Z_q-Y_R)\le1$ by cancellation of the input density $Q/I_i(u_R)$ against $w/m_R$. In particular the positive parts of $Y_*-Y_q$ and $Z_q-Y_R$ have mean at most one by integration of the exponential tails. The middle increment $Y_R-Y_q=\ln((1-qv_i)/r)$ is nonnegative. Adding the absolute increments yields
$$
   \mathbb E_{\rm mark}|Z_q-Y_*|
              \le (j(q)-E+k(q))/I+4 ,
 \qquad
 \boxed{\quad\int_0^1 \mathbb E_{\rm mark}|Z_q-Y_*|\,dq
                  \le 7+D/I .\quad}                             \tag{4}
$$
Thus at sign maximizers the mean absolute error is at most nine nats even though the logarithms themselves have no such bound by this argument. The probability space in (4) is size biased. It is not the law of a uniformly chosen site or an unconditioned uniform input pair.

This comparison transfers questions about large conditional Walsh surprises to questions about small local derivatives. For instance for a set of pairs described by any event in the joined experiment (including random uniform $q$), weighting by its indicator cannot raise the bound on mean **absolute error**. It need not preserve the error bound after dividing by a small event probability. No step assumes a lower bound on that probability.
