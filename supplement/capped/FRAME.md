# A conditional information bound for interference and fractional covers

This gives a second proof and strengthening of the coupling in [DISJOINT](DISJOINT.md). The main point is that a term measuring the information between the coupled labels can be **retained** in the inequality. Logs in entropies are base two. The analytic proof temporarily uses natural logs.

## 1. A finite contraction

Let $V$ be a complex matrix of operator norm at most one on Euclidean spaces, $x$ and $y=Vx$ both unit vectors. Write $p_s=|x_s|^2$ and $q_t=|y_t|^2$. There exists a coupling $(S,T)$ of $p,q$ on nonzero matrix entries with
$$
           \boxed{\quad\mathbb E\log_2(1/|V_{TS}|^2)
                        \le H(S\mid T)+H(T\mid S).\quad}            \tag{1}
$$
No positivity of the amplitudes or entries is needed.

For arbitrary real potentials $a_s,b_t$, use
$$
   G(z)=\sum_{s,t}\overline{y_t}V_{ts}x_s e^{z(a_s+b_t)},
   \qquad M_{st}=\sqrt{p_s q_t}|V_{ts}|.
$$
We have $V^*y=x$ since the positive semidefinite matrix $1-V^*V$ has zero quadratic form at $x$. Thus $G(0)=1$ and $G'(0)=\sum p_sa_s+\sum q_tb_t$. On the imaginary axis the norm bound gives $|G|\le1$. On $\Re z=1$ the triangle inequality gives $|G|\le Z=\sum M_{st}e^{a_s+b_t}>0$. The strip inequality gives $|G(u)|\le Z^u$ for $0\le u\le1$, directly by applying the maximum principle on expanding rectangles to $G(z)Z^{-z}\exp(\epsilon(z^2-1))$ then sending $\epsilon\downarrow0$. Taking the derivative at zero from the right gives
$$
                \sum p_s a_s+\sum q_t b_t\le\ln Z.                \tag{2}
$$
To see the coupling implication even with zeros, minimize $\sum \xi_{st}\ln(\xi_{st}/M_{st})$ over probability arrays supported on $M>0$ with specified marginals, taking value infinity for infeasible marginals. This closed convex function of the marginals has conjugate $\ln Z$ by tilting the finite weights $M$ to a probability. Closedness follows from compactness and continuity at zero on each allowed entry. By finite-dimensional separation, the minimum at $(p,q)$ equals the supremum of the left side of (2) minus $\ln Z$. It is therefore attained and at most zero. Expanding the logarithm and multiplying by $2/\ln2$ gives (1). The reference weights $M$ need not sum to one.

For the [orthogonal sum lemma](../lattice/COUPLING.md) take the columns to be the piece vectors and $x_j=\sqrt{\pi_j}$. Equation (1) gives the stronger conclusion
$$
       \sum_j\pi_j\mathrm{KL}_2(P_{S\mid j}\Vert q_j)
                  \le H(J\mid S)
$$
in its notation, with $S$ now the output. This controls a suitable coupling. For example take the two columns $(1,\pm1)/\sqrt2$ with relative phase $i$ and equal prior weights. Their coherent output is uniform. Coupling the index and output identically gives average divergence one bit, within the earlier budget of one bit but exceeding the conditional budget of zero. Coupling them independently meets the stronger budget.

## 2. A weighted family of subcubes

Let $C_j$ specify the bits $F_j$ to values $z_j$, with $k_j=|F_j|$. Let $\lambda_j>0$ satisfy $\sum_j\lambda_j\mathbf1_{C_j}=1$ at **every** input. Write $\gamma_j=\lambda_j2^{-k_j}$. This is a probability law. Take a real or complex table $f$ with $\mathbb E|f|^2=1$. Let $p$ be its squared Walsh spectrum, $\pi_j=\gamma_j\mathbb E_{C_j}|f|^2$ and $Q_j$ the normalized squared spectrum on the unrestricted positions of $C_j$. Omit zero rows.

Consider the map from global Fourier coefficients to the array of restricted Fourier coefficients multiplied by $\sqrt{\gamma_j}$. It is an isometry by the pointwise cover identity and Parseval. Its $(j,r),s$ entry is
$$
       \sqrt{\gamma_j}\chi_{s\cap F_j}(z_j)
                     \mathbf1_{\{s\setminus F_j=r\}} .
$$
Apply (1) with output $T=(J,R)$, of law $\pi_j Q_j(r)$. This yields a coupling to $S\sim p$ with $R=S\setminus F_J$ and, writing $U=S\cap F_J$,
$$
 \boxed{\qquad \kappa+I(S;J)\le H(U\mid J,R),\qquad
                   \kappa=\mathrm{KL}_2(\pi\Vert\gamma).\qquad}   \tag{3}
$$
Indeed the cost on the left of (1) is $H(J)+\kappa$, and $H(J,R\mid S)=H(J\mid S)$. The exact entropy difference therefore satisfies
$$
 \kappa\le H(p)-\sum_j\pi_j H(Q_j)
       = H(U\mid R,J)+I(S;J)\le 2H(U\mid R,J)-\kappa.             \tag{4}
$$
In particular, let $\rho_i=\Pr(i\in F_J)$ and
$$
     q_i=\Pr_p(i\in S)-\sum_{j:i\notin F_j}\pi_j\Pr_{Q_j}(i\in R).
$$
Then $q_i=\Pr(i\in U)$ for the coupling above, so $0\le q_i\le\rho_i$. Let $k=\mathbb E k_J=\sum\rho_i$ and $q=\sum q_i$. Subadditivity and concavity give
$$
             H(U\mid R,J)\le \sum_i\rho_i h_2(q_i/\rho_i)
                                         \le k h_2(q/k) .          \tag{5}
$$
Terms with zero prefactor are zero.

## 3. Consequences for signs and indicators

For signs $\pi=\gamma$ and $\kappa=0$. By the flip formula in each unrestricted direction, $q_i$ equals the probability of a pivotal edge at $i$ with $i$ fixed in the sampled pattern, drawing a uniform input followed by $j$ with probability $\lambda_j\mathbf1_{C_j}$. Consequently
$$
       H(f)\le \sum_j\gamma_j H(f|_{C_j})
                 +2\sum_i \rho_i h_2(q_i/\rho_i),\qquad
          q=I(f)-\sum_j\gamma_j I(f|_{C_j}).                       \tag{6}
$$
This improves the $2k$ charge in [the fractional cover argument](../activation/PARTITIONS.md) for coordinate subcubes. For example it vanishes when none of the selected bits is pivotal, or when all are pivotal. It also applies to a partition that cannot be represented by a decision tree with exactly those leaves. For $f$ composed with the depth $r$ majority trees of [OBSTRUCTION](OBSTRUCTION.md), the conditional fixed-leaf estimate applies on each cell, so $q\le2k/(r+2)$ even for fractional covers. Thus at $r\ge2$ the charge is at most $2k h_2(2/(r+2))$. Dividing by the actual $q>0$ can still cost a growing logarithm.

For the normalized indicator of a nonempty set $A$, define $A_j'$ as its section on the free positions. Use $b,B,D$ as in [DISJOINT](DISJOINT.md), in each case relative to the appropriate cube. We have $\pi_j/\gamma_j=2^{b-b(A'_j)}$ and $\kappa=b-\mathbb E b(A'_J)$. Thus
$$
 \begin{split}
 0&\le B(A)-\mathbb E B(A'_J)\le2[k h_2(q/k)-\kappa],\\
 0&\le D(A)-\mathbb E D(A'_J)=2q-\kappa .
 \end{split}                                                       \tag{7}
$$
To prove the second lower bound, let $X$ be uniform on $A$ and draw $j$ on covering cells with probability $\lambda_j$. The joint law here is spatial, distinct from the frequency coupling. Its information is $I(X;J)=k-\kappa$. The expected number of selected positions with a missing neighbor is $2q$ by the indicator flip formula. At each free edge the total weight of incident subcubes fixing that bit is the same at both endpoints. Indeed the weight on cells leaving it free is identical and the total weight at either endpoint is one. Therefore the prefix argument of [DISJOINT §1](DISJOINT.md) charges the full selected free incidence $k-2q$ to $I(X;J)$, pairing equal weights. This proves $\kappa\le2q$.

For disjoint cells covering just $A$, complete the cover by singleton cells outside their union. Then $\kappa=k-H(J)$ and (7) strengthens (1) of DISJOINT. This does not apply to arbitrary ordered overlapping covers of $A$. For example if both a singleton and the full cube have positive weight and they alone are used on a cube of dimension at least one, the pointwise identity cannot hold.

## 4. Beyond the separate positions

The per-coordinate price in (6) still fails as a universal inductive estimate. [An exact obstruction](MARGINAL.md) gives its optimal leading cost for a one-point flip, including every fractional cover. This does not rule out using (3) before subadditivity. For instance if $z=\Pr(U\ne\emptyset)$ then
$$
                 H(U\mid R,J)\le h_2(z)+n z,\qquad z\le\Pr(S\ne\emptyset).
$$
This follows by coding the nonempty flag and then the subset. For a one-point flip and the partition into individual inputs this upper bound is $O(I)$ since the nonempty chance is at most $4/2^n$ and $I=2n/2^n$. The separate-position estimate for this partition is much larger. We have no general linear estimate on the conditional entropy in (4).
