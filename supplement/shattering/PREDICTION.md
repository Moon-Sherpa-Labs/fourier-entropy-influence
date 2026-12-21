# A rate-distortion estimate for the restriction argument

All logs are natural. This separates what one can show by predicting likely locations in a frequency label from the missing aggregate bound. Predictions can depend on the whole label and may be randomized.

## 1. Two sharp prediction costs for a bit

Let $Z$ be a Bernoulli bit of mean $u$. For $a>0$, let $C$ be any information used to predict $Z$, with error probability $b$. Put
$$
 m=\min(u,1-u),\quad \psi(u)=\ln2-h(1/2+\sqrt{u(1-u)}),\quad
 \delta=(1+e^a)^{-1},\quad c(a)=\ln2-\ln(1+e^{-a}),
 \quad \beta(a)=\min\{a/2,c(a)/\ln2\}.
$$
Here $h$ is binary entropy. We claim
$$
    \mathsf I(Z;C)+ab\ \ge\
          \max\{2c(a)m,\ \beta(a)\psi(u)\}.                      \tag{1}
$$
Both coefficients are optimal over all Bernoulli laws and prediction rules at that $a$.

One may use the better of the prediction and the constant majority bit, so the proof can assume $b\le m$. Include any private prediction coins in $C$ without changing the information. The error bit then determines $Z$ given $C$, so $H(Z\mid C)\le h(b)$. Minimizing $h(u)-h(b)+ab$ on $0\le b\le m$ gives
$$
 l_a(u)=
 \begin{cases}
       a m & m\le\delta,\\
       h(m)-\ln(1+e^{-a}) & m\ge\delta .
 \end{cases}
$$
This is attained. In the second case generate a prediction with probability $(u-\delta)/(1-2\delta)$ of one, then independently flip it with probability $\delta$ to produce $Z$. Read the resulting joint law in either conditional direction. In the first case predict the majority. The function $l_a$ is concave with slopes agreeing at the join, and $l_a(1/2)=c(a)$. The chord proves the first estimate in (1).

For the second estimate use $\psi(u)\le2m$ up to the join. Beyond it put $x=1-2m$, $s=\sqrt{1-x^2}$. Differentiate $l_a(u)-\beta(a)\psi(u)$ in $x$ to get
$$
             -\operatorname{atanh} x
                        +\beta(a)x\operatorname{atanh}(s)/s .
$$
After division by $x>0$ this is decreasing because $\operatorname{atanh}(y)/y$ increases by its power series. Thus the minimum is at one of the endpoints. The join is covered already, and zero follows from the definition of $\beta$. The coefficient $2c(a)$ is sharp at $u=1/2$. For $\beta$ use $u=1/2$ and the limit $\psi(u)/u\to2$ at zero, obtained by the entropy series.

## 2. A whole label

For a law $p$ of $S$ on the binary cube let
$$
   L_a(p)=\min_C\{\mathsf I(S;C)+a\,\mathbb E|S\triangle C|\}
         =\min_\nu\sum_s p_s\left(-\ln\sum_c \nu_c e^{-a|s\triangle c|}\right).
                                                                    \tag{2}
$$
The first minimization uses joint laws with fixed $S$ marginal and a reconstruction $C$ in the same cube. The second uses probability laws on centers. To prove equality, minimize the mean relative entropy of the conditional reconstruction distributions against a common prior $\nu$, plus the distance cost. For a fixed reconstruction channel the minimizing prior is the output distribution by the relative entropy chain rule. For a fixed prior the minimizing channel conditional on $s$ is proportional to $\nu_c e^{-a|s\triangle c|}$ by subtracting its relative entropy. All alphabets are finite. The right side shows that $L_a$ is concave, and its homogeneous extension to finite nonnegative measures uses the same linear sums without first normalizing.

Write $u_i=\Pr(S_i=1\mid S_{-i})$, and define
$$
 e(p)=\sum_i\mathbb E\min(u_i,1-u_i),\qquad
 U(p)=\sum_i \mathbb E\psi(u_i).
$$
For any prior on labels, including ones with zeros,
$$
                    2e(p)\le L_a(p)/c(a),\qquad
                    U(p)\le L_a(p)/\beta(a).                     \tag{3}
$$
In fact expose sites in any order. Given the preceding bits apply (1) to the present bit with observation $C$ and prediction $C_i$. Sum by the information chain rule. Both scalar functions on the right of (1) are concave in $u$. For $\psi$ this follows from [BINARY §2](../sparse/BINARY.md), including the limiting derivative at the midpoint. Giving each site all other bits instead of just the preceding ones can therefore only decrease the summed quantities. This proves (3). Moreover $e(p)$ is exactly the sum over frequency edges of the minimum of the two endpoint masses, by canceling the pair normalizations.

## 3. Keeping the loss due to dependence

For a sign $g$ use its squared Walsh law $p$ and put $D(p)=H(p)-\sum_i H(S_i\mid S_{-i})$. Take $g_t$ to be the restriction of the original sign retaining each coordinate with probability $t$ and setting all other inputs to independent uniform values. Write $p_t$ for the **actual** law of that restricted sign for each retention set and each fixing, prior to averaging over either. The [restriction formula](../splitting/FLOW.md), converted to nats, and (3) give
$$
 H(f)
   \le \int_0^1\frac{\mathbb E\!\left[\inf_{a>0} L_a(p_t)/\beta(a)
                                             -D(p_t)\right]}{t^2}\,dt .
                                                                    \tag{4}
$$
Indeed the formula is equality with $U(p_t)$ instead of the infimum. At zero and one surviving coordinates the restricted sign is a signed character, so the integrand before division by $t^2$ is zero on those cases. The infimum is at most $H(p_t)$ by using $C=S$ and sending $a$ to infinity. This also justifies integrability at zero in fixed dimension. One can choose any channel or prior separately for each restricted sign.

There is a simple limitation. For a uniform law on a binary affine space, all conditional probabilities given the other sites are $0,1/2,1$. Thus $U=H-D$. A law of $m$ independent fair bits attains equality in (3) for the second bound whenever $\beta(a)=c(a)/\ln2$, by independent copies of the optimal one-bit channel. A low-cost reconstruction for arbitrary restricted laws in (4) remains unproved. Even a uniform bound on the integral with $D$ deleted would be false by the [quadratic phase oscillations](../splitting/OSCILLATIONS.md), since $\int \mathbb E U(p_t)\,dt/t^2$ already dominates the positive variation there.

For a direct example of a loss from averaging the restricted laws first, take a product of $m$ signs each exceptional on one input of a square. The original frequency bits are independent and fair. For a fixed set of retained sites the averaged law on those sites is the uniform law, and $D=0$. Its $U$ is $\ln2$ per retained site, giving a divergent integral after division by $t^2$ already with one square. On the actual restricted signs a square with just one site retained is a signed character. Only fully retained squares contribute, and the formula gives $\int_0^1 2m(\ln2)t^2\,dt/t^2=2m\ln2$.

[Projection costs](PRICES.md) applies the first inequality in (3) to selected families and gives a finite purely spectral estimate with an explicit allowance for singleton labels.
