# Revealing a set by deleting extra coordinates

The calculation through §3 works for **any** law $p$ of a random subset $S$ of $[n]$, with $I=\mathbb E|S|$. Entropies are in nats. Keep $S$ hidden. Start at time zero with all positions present, and remove each position outside $S$ at its own independent rate-one exponential time. Thus for $t\ge0$ and $q=e^{-t}$ the observed set is
$$
          Y(t)=S\cup R_q,\qquad
       \Pr(j\in R_q)=q\ \text{independently, with }R_q\perp S .
$$
At any time its whole history is equivalent to its current value for inferring $S$. Indeed, given the current set $y$ and $S\subseteq y$, all removal times seen so far are independent exponentials conditioned to be at most $t$, for exactly the positions outside $y$. Their conditional law does not depend on $S$.

## 1. Entropy as the area under an uncertainty curve

Write $W(t)=\mathsf I(S;Y(t))$, $Q_t$ for the independent law of $R_q$, and let $P_t$ be the output law. For $t>0$ the likelihood ratio and posterior are
$$
 Z_t(y)=\frac{P_t(y)}{Q_t(y)}=\sum_{s\subseteq y}p_s e^{t|s|},\qquad
 \Pr(S=s\mid Y=y)=\frac{\mathbf1_{s\subseteq y}p_s e^{t|s|}}{Z_t(y)} .
$$
Only outputs of positive mass are used. Let $\pi_i(t)=\Pr(i\in S\mid Y(t))$, putting it equal to zero after removal. Then for $\eta(v)=-v\ln v$ with $\eta(0)=0$,
$$
 \boxed{\quad W(t)=t I-{\rm KL}(P_t\Vert Q_t),\qquad
 V(t):=W'(t)=\sum_i\mathbb E\eta(1-\pi_i(t)),\qquad
 H(S)=\int_0^\infty V(t)\,dt .\quad}                              \tag{1}
$$
The first identity follows by subtracting the output log likelihood from the conditional log likelihood $t|S|$. For the derivative assign each coordinate its own time. Conditional on the other outputs write $r=\Pr(i\in S\mid Y_{-i})$ and $b=r+(1-r)q$. The only term varying with the time of $i$ is $h(b)-(1-r)h(q)$, where $h$ is binary entropy. Its derivative is
$$
     q(1-r)\ln\frac{b}{q(1-r)}
          =b\,\eta\big(q(1-r)/b\big),
$$
with value zero at $r=1$. If the coordinate is present, $1-\pi_i=q(1-r)/b$, and otherwise $\pi_i=0$. Sum the partial derivatives. The right derivative at zero follows by continuity of the finite sums and the mean value theorem. At zero $W=0$, and as $t\to\infty$ the joint law of $(S,Y)$ converges to that of $(S,S)$ on a fixed finite alphabet. This proves (1), including constants. The function $V$ is nonincreasing by posterior martingality and concavity of $\eta$. It lies in $[0,I]$ since $\eta(1-x)\le x$.

Two comparisons follow from
$x-\eta(1-x)=\sum_{j\ge2}x^j/[j(j-1)]$ on $[0,1]$.
$$
 \tfrac12\sum_i\mathbb E\pi_i^2\ \le\ I-V(t)\
        \le \sum_i\mathbb E\pi_i^2 .                              \tag{2}
$$
The sum is the expected intersection size of two independent posterior draws. An initially high slope corresponds to little overlap. The integral needed in (1) concerns the entire decrease of the slope.

## 2. A comparison with exact observations of all other coordinates

For each $i$ replace $Y_{-i}$ by $S_{-i}$ in the single-coordinate derivative above. Denote the resulting **sum** of derivatives by $V_{\rm full}(t)$, without changing the time of channel $i$. Then
$$
 0\le V_{\rm full}(t)\le V(t),\qquad
 \int_0^\infty [V(t)-V_{\rm full}(t)]\,dt=D(S).                   \tag{3}
$$
Additional conditioning only decreases expected posterior entropy of absence. The integral of the $i$th replacement term is $H(S_i\mid S_{-i})$ by applying the single-bit case conditionally. This proves (3). In fact the integral up to time $t$ is
$$
      D(Y(t))+\sum_i\mathsf I(Y_i;S_{-i}\mid Y_{-i}) .
$$
To see this subtract $\sum_i\mathsf I(S_i;Y_i\mid S_{-i})$ from $W$. The sum of conditional channel entropies cancels and $H(Y_i\mid S_{-i},Y_{-i})=H(Y_i\mid S_{-i})$.

## 3. A finite cutoff and a possible weaker goal

Let $v=\Pr(S\ne\emptyset)>0$, and $t_*=\ln(nv/I)\in[0,\ln n]$. Since $S\subseteq Y$,
$$
       0\le H(S)-W(t_*)\le h(v)+2(\ln2) I .                      \tag{4}
$$
Indeed condition first on the nonempty flag. Given this flag and the observed set one can describe $S$ using at most $|Y|$ bits when nonempty, and zero otherwise. The mean number on that event is at most $I+v n e^{-t_*}=2I$. More generally at any time $t$ the bound is $h(v)+(\ln2)(I+vn e^{-t})$.

For Boolean signs $h(v)\le2(\ln2)I$ by the [indicator argument](../sampling/ENVELOPE.md). Thus $H/I\le W(t_*)/I+4\ln2$ without needing to estimate a tail at unbounded times in any fixed dimension. For example a bound $tV(t)\le K I$ for every sign and $t>0$ would imply
$$
                H/I\le 4\ln2+1+K\ln\max(1,\ln(nv/I)).
$$
Integrate the trivial bound up to one. Even this weaker hypothesis is unproved here. It is necessary if FEI holds by monotonicity of $V$. A summable bound uniform over the signs on a logarithmic time scale is too strong, as [the examples](EXAMPLES.md) show.

## 4. A Boolean comparison that retains the signs of the amplitudes

For a fixed coordinate $i$, consider the experiment of [IDENTITY](IDENTITY.md) with this noise on the other sites. For $y\subseteq[n]\setminus\{i\}$ let
$$
 A_i(y)=\sum_{T\subseteq y}e^{t|T|}a_T^2,\quad
 B_i(y)=\sum_{T\subseteq y}e^{t|T|}a_{T+i}^2,\quad
 C_i(y)=\sum_{T\subseteq y}e^{t|T|}a_T a_{T+i}.
$$
Here $a_T=\widehat f(T)$, and $a_{T+i}$ is the coefficient with $i$ adjoined. For $X_i$ the input bit observed before measuring the other sites, the information in them about that bit is
$$
 U_i(K_t)=\mathbb E_{y\sim Q_{t,-i}}
   (A_i+B_i)\psi\left(\frac{2C_i}{A_i+B_i}\right) .                \tag{5}
$$
The output mass is $(A_i+B_i)Q_{t,-i}(y)$ and its conditional input mean is the displayed ratio. A zero denominator means zero contribution. The likelihood of $i$ being present in $S$ versus absent given the other outputs is $B_i/A_i$. Discarding the signs inside $C_i$ can lose the entire cancellation at zero time, where $\sum_T a_T a_{T+i}=0$ by $f^2=1$.

A finite expansion of the numerator's mean square is
$$
 4\mathbb E_{Q_{t,-i}} C_i^2
   =\sum_{\emptyset\ne J\not\ni i}(e^t-1)^{|J|}
                       \big(\widehat{(D_J f)^2}(\{i\})\big)^2,     \tag{6}
$$
where the sum is over subsets omitting $i$ and $D_J f$ is the mixed signed half-difference on $J$. Indeed $C_i$ is the sum over $T$ of $a_Ta_{T+i}\prod_{j\in T}(\mathbf1_{j\in y}/q)$. Expand in the orthogonal products of $\mathbf1_{j\in y}/q-1$, each factor of variance $e^t-1$. The coefficient at $J$ is $\sum_{T\supseteq J}a_T a_{T+i}$ over the same $T$ omitting $i$. This is half the indicated singleton coefficient by multiplying the derivative expansion. The constant term vanishes. Equation (6) does not include the denominator of (5), which is essential to that information estimate.
