# The size of the possible saving on the linear control charge

Use [the Boolean notation](BOOLEAN.md). There is room to reduce the charge $2a$ for signed indicators, and the scale of that reduction is sharp even for genuine signs having only constants and dictators as data sections. Throughout this note the error budget in a conditional estimate is a fixed multiple of **data** influence.

**Upper bound.** For any fixed $B\ge0$ put
$$
                     Q_B(a)=(2a-Ba^{1/3})_+ .
$$
All estimates (2)–(7) of BOOLEAN hold with $Q_B(a)$ in place of $2a$ at control degree $a$, allowing constants depending on $B$. In (3) take $a=|T|-1$. Indeed in the signed indicator estimate put $t=\ln(1/b)$, $R=t^{1/3}$ for large $t$. For $a\ge t$ the loss is zero once $t\ge B^{3/2}$, since $2a-Ba^{1/3}\ge a$. For $a\le t$ use the same exponential test with cutoff $t+BR$. This multiplies the result by at most $e^B$. On bounded $t$ the nonnegative price and Parseval suffice. All other proofs use only that starting inequality, nonnegativity and that the price is fixed when the cutoff changes.

**Obstruction.** Suppose $Q$ is any real-valued charge on nonnegative integers satisfying
$$
                    (2a-Q(a))/a^{1/3}\longrightarrow+\infty .
                                                                    \tag{1}
$$
Then no fixed multiple of $I_x$ bounds
$$
      \sum_{i,A}p_{\{i\},A}[\ln(1/q_A(\{i\}))-Q(|A|)]_+           \tag{2}
$$
even when every data section is a constant or a dictator. At the exact charge $2a$, the ratio of (2) to $I_x$ can stay bounded away from zero on labels with control degree tending to infinity. The result excludes a uniformly larger-order saving. It does not preclude irregular improvements on sparse sets of degrees.

## 1. A narrow event and its spectral lower tail

Use the independent fair control signs and notation $d,\lambda=d^{1/3},X=k^{-1/2}\sum y_i$ of [LOWER](LOWER.md), this time with the **indicator**
$$
         A=\{0\le u=\sqrt d(X-2\sqrt d)\le1\},\qquad b=\Pr(A).
$$
Choose integer $d\to\infty$, first taking $k$ large at each fixed $d$. Under the normalized squared Fourier law of $\mathbf1_A$ let $a$ denote degree and put $M_{k,d}(s)=\mathbb E e^{-s(a-d)/\lambda}$. For each fixed $s>0$,
$$
 \begin{split}
 \lim_{d\to\infty}\lim_{k\to\infty} b\sqrt{2\pi d}\, e^{2d}
      &=\int_0^1 e^{-2u}\,du=:b_0,\\
 \lim_{d\to\infty}\lim_{k\to\infty}\lambda M_{k,d}(s)
      &=\frac{e^{s^3/12}}{\sqrt{4\pi s}}\,
             \frac{(\int_0^1 e^{-u}\,du)^2}{b_0}=:D_s .            \tag{3}
 \end{split}
$$
To check this, the Gaussian approximation for fixed $d$ is justified in LOWER §2 and applies to a fixed closed rectangle. The one-variable integral is
$e^{-2d}(2\pi d)^{-1/2}\int_0^1 e^{-2u-u^2/(2d)}du$. For the numerator take two correlated copies with $\rho=e^{-s/\lambda}$. Use their joint probability multiplied by $e^{sd/\lambda}$. The Gaussian formula gives
$$
 \frac{e^{sd/\lambda-4d/(1+\rho)}}{2\pi d\sqrt{1-\rho^2}}
  \int_{[0,1]^2}
   \exp\left\{-\frac{2(u+v)}{1+\rho}
        -\frac{(u+v)^2}{4d(1+\rho)}
        -\frac{(u-v)^2}{4d(1-\rho)}\right\}du\,dv .
$$
Divide by the one-variable integral. The surviving exterior exponent is $sd/\lambda-2d\tanh(s/(2\lambda))\to s^3/12$. The prefactor times $\lambda$ tends to $1/\sqrt{4\pi s}$, since $d=\lambda^3$, and the remaining integrand converges uniformly. This proves (3).

Select $k$ at each sufficiently large $d$ so each scaled quantity in (3) at $s=2.5,5,10$, including the mass, lies between half and twice its limit. In particular
$t=\ln(1/b)=2d+\frac12\ln d+O(1)$. For $Z=e^{-5(a-d)/\lambda}$, on $a\ge d-\lambda/5$ one has $Z\le e^{1/2}\sqrt Z$. Thus
$$
 \mathbb E[Z\mathbf1_{a<d-\lambda/5}]
       \ge (D_5/2-2e^{1/2}D_{2.5})/\lambda=c_0/\lambda
$$
with $c_0>0$ by (3). This use of a **lower moment** is important because $\mathbb E Z$ itself tends to zero. By Cauchy–Schwarz and $\mathbb E Z^2\le2D_{10}/\lambda$ the probability on the left is at least $c_0^2/(2D_{10}\lambda)$. The far tail $a<d-M\lambda$ has probability at most $2 D_{10} e^{-10M}/\lambda$ by the same second moment. Choose fixed $M$ sufficiently large. There is an absolute $c>0$ with
$$
                \Pr(d-M\lambda\le a<d-\lambda/5)\ge c/\lambda .  \tag{4}
$$
Under this law $\mathbb E(t-2a)_+$ is bounded below by a positive constant and above by (2) in BOOLEAN. This contrasts with the growing lower bound in LOWER, which used varying amplitudes.

## 2. Transfer to genuine conditional surprise

Take $n=\lfloor d^{-6}/b\rfloor$ translated copies $A_i$ of the event in the same control cube. Let $C_i=A_i\setminus\bigcup_{j<i}A_j$. As in [PRICE §3](../lattice/PRICE.md), independent uniform translations and Markov’s inequality give a deterministic choice (also satisfying the edge requirement in §3) with
$$
        \sum_i\Pr(A_i\setminus C_i)\le 4\tbinom n2 b^2.
$$
Let $F(y,x)=x_i$ on $C_i$ and $+1$ elsewhere. We have $V=I_x=\sum_i\Pr(C_i)\sim nb\sim d^{-6}$. Under the joint label law conditioned on nonempty data, the pair $(i,A')$ has probabilities $\widehat{\mathbf1}_{C_i}(A')^2/V$, writing $A'$ for a frequency. The reference law uses $\widehat{\mathbf1}_{A_i}(A')^2/(nb)$ instead. The two laws have total variation $O(d^{-3})$. Indeed before normalization the squared Euclidean distance of the arrays of amplitudes is at most $4\binom n2 b^2$ by Parseval. After normalizing both vectors, the distance is at most twice the unnormalized distance divided by $\sqrt{nb}$ by the reverse triangle inequality. The total variation of their squares is at most their Euclidean distance. This is $o(1/\lambda)$, which is needed at the probability scale of (4).

Under the reference law the index $i$ is uniform given $A'$ because translations preserve squared coefficients. In particular the probability of $q_{A'}(\{i\})>d^2/n$ is at most $1/d^2$ by counting, even using the conditional probabilities from the **actual** sign. On a null row one may assign any probability vector. Thus under the actual nonempty law a probability at least $c/(2\lambda)$ has degree in (4) and simultaneously
$$
            \ln(1/q_{A'}(\{i\}))\ge\ln n-2\ln d
                             \ge 2d-O(\ln d).
$$
At price $2a$ the loss on this event is at least $\lambda/5$ eventually. Under (1) it is $\omega(\lambda)$ uniformly on the same event since $a/d\to1$. Multiplication by $V=I_x$ proves both assertions on (2). In particular the linear coefficient cannot be reduced by any fixed positive amount. The order of the allowed correction in the upper estimate is attained for the singleton problem.

## 3. Scope and full ratios

This family has bounded full entropy divided by total influence. We may and do impose $k\ge d^3$ when choosing the dimensions. We show in fact $H(F)/I(F)\le 2+o(1)$ in nats. This additional estimate uses the symmetry of the **original translated events** before disjointification.

Let $G_i=1-2\mathbf1_{A_i}$ and $D_*=\sum_i I(G_i)$. Call an ordered control edge crossing $A_i$ obscured for $i$ if another translated event contains either endpoint. By independence across translations the expected total obscured crossings, normalized as in influence and counted with multiplicity over $i$, are at most $2(n-1)bD_*$. The expected loss of cell mass is at most $\binom n2 b^2$. By Markov's inequality take both costs at most four times these respective bounds. A non-obscured crossing changes the assigned index (off the cells assign index zero) and has no competing crossing. Such a change gives sign disagreement with probability $1/2$ over the data. Hence $I_y\ge(1-O(nb))D_*/2$. Moreover
$$
        I(G_i)=I(1-2\mathbf1_A)\ge
            2\mathbb E\mathbf1_A\sum_j y_j \ge 4b\sqrt{kd}
$$
by the signed derivative bound on the absolute linear coefficients and the definition of $A$. The equality is by invariance under translation.

The control marginal has mass $v$ on nonempty frequencies, with $v\le2V$, since the full constant coefficient is $1-V$. For the degree $a$ of its label the within-degree entropy is at most $\mathbb E\, k h(a/k)$ by counting and the binomial mass inequality. The entropy of the degree costs at most $h(v)+v\ln k$, including the empty flag. For the within-degree term use [WALK §1](../radial/WALK.md) on each fixed-data control sign and average. The expression is $2k$ times a nonnegative combination of even-step disagreement probabilities. Two endpoints can have distinct assigned indices only when some $G_i$ changes between them, and the chance over $x$ of disagreement given different indices is $1/2$. Hence
$$
       \mathbb E\, k h(a/k)\le
         \tfrac12\sum_i \sum_{A'}\widehat G_i(A')^2 k h(|A'|/k)
                           \le D_* .
$$
The last inequality is the symmetric estimate in WALK, applicable since each translation preserves all squared coefficients. This comparison does not add the entropies of thresholds.

Adding the data marginal costs at most $h(V)+V\ln n$ since only singletons occur besides the empty label. We have $\ln n=O(d)$, $\ln(1/V)=O(\ln d)$ and $D_*\ge 4nb\sqrt{kd}$. Thus the two marginal overheads are $o(D_*)$ uniformly for $k\ge d^3$. Subadditivity and the lower bound on $I_y$ give the asserted ratio. The failure in (1)–(2) concerns how to pay a selected conditional loss with $I_x$ alone.
