# The best leading cost for separate pivotal rates at a point flip

Use [FRAME (6)](FRAME.md). Let $f$ be a sign differing from a constant only at the origin of the $n$-bit cube, $n\ge1$. Consider **any** weighted subcube cover of the full cube with pointwise sum one. Let $\rho_i$ be the chance of fixing $i$ in a pattern drawn from a uniform input, $q_i$ the chance of both fixing $i$ and the input being pivotal there, and $q=\sum_i q_i>0$ the influence removed. We show
$$
 n-1-2\log_2 n\ \le\
       \inf_{\rm covers,\ q>0}
       \frac{2\sum_i \rho_i h_2(q_i/\rho_i)}q\
                         \le n-1+2/\ln2 .                          \tag{1}
$$
This cost is for a specific upper bound. The sign itself has bounded entropy divided by influence.

## 1. Endpoint counts and projections

With $\lambda_j$ the cover weights, choose a pattern at the origin with probability $\lambda_j$ for each pattern containing it. Let $F$ be its fixed set, $t_i=\Pr(i\in F)$ and $T=\sum t_i=\mathbb E|F|$. The only pivotal edge in direction $i$ is $\{0,e_i\}$. The total incident weight fixing $i$ is equal at its two endpoints since the cells leaving $i$ free are the same and both total weights are one. Hence
$$
          q_i=2^{1-n}t_i,\qquad q=2^{1-n}T .
$$
An earlier attempt used $2^{1-n}$ times the **combined** fixing weight at the two endpoints. That doubles the answer. Each individual endpoint carries mass $2^{-n}$, and no cell fixing $i$ can contain both.

For any coordinate set $U$, at a given point the total weight on patterns fixing at least one position of $U$ depends only on the input **outside** $U$. Indeed its complement is the sum of the weights of the cells leaving all of $U$ free. Evaluate this common weight at inputs with the bits in $U$ set to zero. Keep just the patterns also containing the origin. A particular one of these with $F\cap U\ne\emptyset$ contributes on the event that all positions in $F\setminus U$ are zero. Integrating over the other bits yields
$$
            \sum_{i\in U}\rho_i\ \ge\
            \mathbb E_0\,\mathbf1_{\{F\cap U\ne\emptyset\}}
                                         2^{-|F\setminus U|} .     \tag{2}
$$
Here $\mathbb E_0$ uses the pattern law at the origin. The left side counts multiplicities and thus dominates the weight on touching patterns.

## 2. Ordering the positive rates

Order the indices with $t_i>0$ by increasing $c_i=\log_2(\rho_i/q_i)$, resolving ties arbitrarily. All are nonnegative. For $U_i$ the initial segment ending at $i$, write $d_i(F)=|F\setminus U_i|$. Then by (2) and convexity of the exponential,
$$
 2^{1-n+c_i}T\ \ge\ \sum_{j\in U_i}\rho_j
       \ge t_i\mathbb E_0[2^{-d_i(F)}\mid i\in F]
       \ge t_i 2^{-\mathbb E_0[d_i(F)\mid i\in F]} .
$$
Taking logs and averaging with weights $t_i/T$, each ordered position in a realized $F$ counts the later members of $F$. Almost surely there are no positions in $F$ with zero $t_i$. Thus
$$
 \begin{split}
       \sum_i \frac{t_i}T c_i
       &\ge n-1-H((t_i/T)_i)
                         -\frac{\mathbb E_0[|F|(|F|-1)]}{2T}\\
       &\ge (n-1)/2-\log_2 n .
 \end{split}
$$
The lower bound in (1) follows by $h_2(p)\ge p\log_2(1/p)$.

For the upper bound, use the partition according to the first one in a fixed coordinate order, with the origin as the last cell. Then $t_i=1$ and $\rho_i=2^{1-i}$ for positions numbered from one, so $c_i=n-i$. Apply $h_2(p)\le p\log_2(1/p)+p/\ln2$ to get (1). Both the proof and this example account for all boundary endpoints. The case $q=0$ cannot yield a positive induction gain and is excluded from the quotient.

The implication concerns a universal attempt to pay the price in (6) by a constant times **removed** influence. The exact joint information in [FRAME (3)](FRAME.md) can cost much less. Nothing here rules out keeping that information.
