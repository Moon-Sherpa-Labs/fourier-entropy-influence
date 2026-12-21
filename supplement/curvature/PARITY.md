# Entropy after paying for single parities

Use [the raw entropy](BIASES.md) in nats. For independent symmetric biases $X_i$, write $Y_i=X_i^2$ and $q_i=\mathbb E(1-Y_i)$. Let $F_f(\mathbf q)$ be mean restriction entropy at independent hard retentions $q_i$. Set
$$
   T_f(X)=\mathbb E G_f(X)-\sum_i I_i(f)\,\mathbb E\eta(Y_i).
$$
Here $T_f$ is a number depending on the laws. For a character $G$ is exactly the sum of $\eta(Y_i)$ over its occupied variables. In particular $T$ vanishes on all characters. For the hard law $X_i=0$ with probability $q_i$ and otherwise a fair endpoint, $T_f=F_f(\mathbf q)$.

## 1. Comparison to hard restrictions

The following bounds hold without requiring identical laws.
$$
 F_f(\mathbf q)-\sum_i I_i(f)\,\mathbb E a(Y_i)
          \ \le\ T_f(X)\ \le\ F_f(\mathbf q),\qquad
 a(y)=y(1-y)+\eta(y)\le\tfrac14+1/e<.62 .                      \tag{1}
$$
A more useful estimate near zero is $\mathbb E a(Y_i)\le a(\mathbb E Y_i)$ by concavity. Near one use $a(y)\le2(1-y)$.

To prove (1), use [SHARP §1](SHARP.md) and write $c(y)=\eta(y)/(1-y)$, with $c(1)=1$. Then
$$
     -y\le d_z(y)-d_z(0)\le c(y),\qquad
             e_z(y):=d_z(y)-c(y)\ \text{is nonincreasing}.         \tag{2}
$$
Indeed, the upper bound in SHARP (2) says $K_z(u)-\ln u$ is nonincreasing in $u$. The average of $1+\ln u$ over $[y,1]$ is $c(y)$, so the same monotonicity holds for $e_z$. For the lower bound express the difference of means as $y$ times the mean on $[y,1]$ minus $y$ times the mean on $[0,y]$. Use the lower inequality in SHARP (2) for ordered points in those intervals. Limits cover the endpoints. In the replacement proof of SHARP §2, the difference from the hard law thus uses $(1-y)[d_z(y)-d_z(0)]$ multiplied by $u_T b^2$. Summing and averaging the latter weights at a given coordinate gives $I_i(f)$. Subtracting the single parity cost gives exactly (1).

More generally, use the probability law of $y$ weighted by $(1-y)/q_i$ for each $q_i>0$. If these weighted distributions are made stochastically larger at fixed $q_i$, then $T_f$ can only decrease. This follows from (2) in the same replacement argument. In particular it is important to specify the weighting when comparing laws.

## 2. Endpoint approximation

To approximate arbitrary laws at small $q_i$ we need a rate uniform over all $z$. For $0<\delta\le1/4$ and $1-\delta\le y\le1$,
$$
      0\le e_z(1-\delta)-e_z(y)
          \le \epsilon_\delta:=2\delta[1+\ln(4/\delta)].            \tag{3}
$$
Indeed with $D(r)=\int_{-1}^1\ln|r+t|\,dt$ we have
$K_z(u)=\ln u+D(z/\sqrt u)$. Thus $e_z(y)$ is two plus the mean of $D(z/\sqrt u)$ over $[y,1]$. Its change is at most $D(z/\sqrt{1-\delta})-D(z)$. For $z\ge2$ use $D'(r)=\ln|(r+1)/(r-1)|\le4/z$ on this interval, and $(1-\delta)^{-1/2}\le1+\delta$. For $0\le z<2$, the interval has length at most $2\delta$ inside $[0,3]$. Its integral of $D'$ is bounded above by integrating $\ln(4/|r-1|)$ from $1-\delta$ to $1+\delta$, since this function decreases away from its center. This is $\epsilon_\delta$. The isolated singularity of $D'$ is integrable, by the explicit primitive in SHARP.

When $q_i\le\delta$ replace $y$ under the weighted law by $y'=\min(y,1-\delta)$ and then convert back to an ordinary probability. Namely, multiply that new weighted law by $q_i/(1-y')$, put all remaining probability at $1$, and choose a fair independent sign on the square root. The mass below $1$ is $p_i\le q_i/\delta$. This preserves $q_i$, with a pure endpoint when $q_i=0$. Write $X'$ for the independent new vector. We obtain
$$
          0\le T_f(X')-T_f(X)\le\epsilon_\delta\sum_i q_i I_i(f). \tag{4}
$$
Apply (3) at each step of the replacement. Endpoint atoms are essential here. Simply truncating the original distribution would change the second moments.

## 3. Grouping parities costs exactly zero for T

Suppose the inputs of $f$ are partitioned into nonempty groups $B_j$ and $f(x)=g((\prod_{i\in B_j}x_i)_j)$ in sign notation. Set $V_j=\prod_{i\in B_j}X_i$. Then
$$
                               T_f(X)=T_g(V).                     \tag{5}
$$
The amplitudes $b_A$ in BIASES factor as the derivative of $g$ on the group label $J=\{j:B_j\cap A\ne\emptyset\}$ times $\prod_{j\in J}\prod_{i\in B_j\setminus A}X_i$, by multilinearity. The factors in the physical label probabilities inside a touched group are
$$
        \prod_{i\in A\cap B_j}(1-Y_i)\prod_{i\in B_j\setminus A}Y_i .
$$
Their sum over nonempty subsets is $1-V_j^2$. By $\eta(ab)=b\eta(a)+a\eta(b)$, the raw cost due to the extra squared amplitudes in this group, summed with their derivative weights, uses
$\sum_{i\in B_j}\eta(Y_i)-\eta(V_j^2)$.
Indeed summing over all subsets would give $\sum_{i\in B_j}\eta(Y_i)$ since every other factor sums to one, and the empty subset costs $\eta(V_j^2)$. Summing over all other groups gives the multiplier $\pi_j(V)$ of BIASES independent of $V_j$. Thus
$$
 G_f(X)=G_g(V)+\sum_j\pi_j(V)\left[\sum_{i\in B_j}\eta(Y_i)-\eta(V_j^2)\right].
$$
Taking expectations, $\mathbb E\pi_j=I_j(g)$, and $I_i(f)=I_j(g)$ for each $i\in B_j$. This proves (5) even when some biases are endpoints.

A second exact rule is useful before applying (5). Reveal independently which bits have endpoint bias and their endpoint signs. Call the remaining bits live and the resulting restriction $h$. Then
$$
                        T_f(X)=\mathbb E T_h(X_{\rm live}),         \tag{6}
$$
using the conditional bias laws on the right. This follows from the raw formula with all endpoint derivatives suppressed. For the subtraction, conditional on the live set and with $i$ live, the mean of $I_i(h)$ over fixed signs is exactly $I_i(f)$. Thus (6) holds even if the grouping in (5) is subsequently chosen using the fixed signs. In general one cannot choose the grouping after observing the live biases and retain independence.
