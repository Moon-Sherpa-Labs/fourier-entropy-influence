# Exact remaining laws for disjoint containing subcubes

Let $A$ be a nonempty subset of a binary cube. Suppose coordinate subcubes $C_j$ are **pairwise disjoint in the ambient cube** and cover $A$. Drop those missing $A$ and use $B_j=A\cap C_j$. Use the notation of [CUT](CUT.md), with $J$ of law $\pi_j=|B_j|/|A|$, $F_j$ the fixed positions, $k_j=|F_j|$, and $A'_j$ obtained by dropping them from $B_j$. Use bits. Write $p$ for the normalized squared Walsh law of $\mathbf1_A$ and $Q_j$ for that of $\mathbf1_{A'_j}$, indexed by subsets of the complement of $F_j$. For any set $E$ with normalized squared law $p_E$, use
$$
        B(E)=H(p_E)-b(E),\qquad D(E)=2\mathbb E_{p_E}|S|-b(E),
        \qquad b(E)=\log_2(1/\Pr(E)).
$$
## 1. Simultaneous monotonicity

We prove
$$
 \boxed{\quad
 0\le B(A)-\mathbb E B(A'_J)\le 2 H(J),\qquad
 0\le D(A)-\mathbb E D(A'_J)=H(J)-2c/|A|\le H(J).
 \quad}                                                            \tag{1}
$$
Here $c$ counts undirected internal edges of $A$ between pieces. Dimensions may vary between pieces. The result does not require the subcubes to cover inputs outside $A$.

For the second assertion, at a crossing edge in direction $i$ the two patterns must specify **opposite** values of $i$. Indeed they must conflict somewhere by ambient disjointness, and the endpoints agree everywhere else. In the proof of [CUT (1)](CUT.md) condition again on a prefix in any fixed order. At this prefix if the two bit probabilities are $p$ and $1-p$, each crossing pair contributes two terms to the information lower bound, with equal endpoint weights. Their average surprise is $-\tfrac12\log_2(p(1-p))\ge1$. Deterministic bits have no crossing pairs. Thus the information chain rule pays for both endpoints, $2c/|A|\le H(J)$. Now apply [CUT (3)](CUT.md).

In fact the same proof gives an explicit lower bound for the slack. At each prefix let $u$ be the conditional probability of a crossing endpoint in the current direction, and $w_a$ the conditional probability of an endpoint fixed by its pattern to $a$ with neighbor outside $A$. Write $p_a$ for the conditional probability of bit value $a$. After paying $u$, the conditional information left is at least
$$
          \frac{u}{2}\log_2\frac1{4p_0p_1}
                            +\sum_a w_a\log_2(1/p_a).               \tag{2}
$$
Omit terms with zero multiplier. Averaging and summing gives a lower bound for $H(J)-2c/|A|$ in every order. In particular if a set maximizes $B/D=K>0$ through its dimension, this sum is at most $2H(J)/K$ by (1). Indeed the expected piece $B$ is at most $K$ times the expected piece $D$, also at zero deficit.

## 2. An exact coupling of exterior frequencies

There exists a coupling with
$$
 \begin{split}
  &S\sim p,\qquad \Pr(J=j,R=r)=\pi_j Q_j(r),\qquad R=S\setminus F_J,\\
  &0\le A_0=\mathbb E k_J-H(S\cap F_J\mid J,R)\le H(J).
 \end{split}                                                       \tag{3}
$$
Thus the coupling of [RESIDUAL](RESIDUAL.md) can keep the **actual** exterior spectrum of each piece. No entropy or size hypothesis on the code is needed for (3).

For each $j$ and $r$ with $Q_j(r)>0$, use the unit vector supported on $C_j$ proportional to the character $\chi_r$, orienting its sign to match the coefficient in the normalized indicator of $A'_j$. Take the Walsh transform, denoting the resulting vector by $v_{jr}$. These vectors are orthonormal by disjointness and character orthogonality in each subcube. Their squared coordinate laws $q_{jr}$ are uniform on labels $s$ with $s\setminus F_j=r$. In particular for a **fixed** $j$ the vectors have disjoint frequency supports as $r$ varies. With $\rho_{jr}=\pi_j Q_j(r)$, the sum $\sum\sqrt{\rho_{jr}}v_{jr}$ is the Walsh vector of the normalized indicator of $A$ by Fourier inversion in each subcube.

We give the refinement needed to avoid paying $H(R\mid J)$ in the coupling. Use natural logarithms temporarily. Write $V$ for the isometry with these columns and $T$ for a diagonal matrix with entries $\exp(u_s)>0$. Put $a_{jr}=\langle v_{jr},T v_{jr}\rangle$. The disjoint frequency supports within each group yield
$$
 \left\|\sum_{jr}x_{jr}T^{1/2} v_{jr}\right\|^2
 \le\left(\sum_j\sqrt{\sum_r |x_{jr}|^2 a_{jr}}\right)^2
 \le\sum_{jr}|x_{jr}|^2 a_{jr}/\pi_j .
$$
Consequently $V^*(\ln T)V\le\ln(V^*TV)\le\mathrm{diag}(\ln(a_{jr}/\pi_j))$ by compression and monotonicity of the matrix logarithm as proved in [COUPLING §1](../lattice/COUPLING.md). Evaluating on $\sqrt{\rho}$ gives
$$
          \sum_s p_s u_s-\sum_{jr}\rho_{jr}\ln a_{jr}
                                        \le (\ln 2)H(J).
$$
Apply the finite conjugacy argument in the same lemma. Explicitly, minimizing $\sum\rho_{jr}\mathrm{KL}_{\rm nat}(t_{jr}\Vert q_{jr})$ over row laws with given output gives a closed convex function of that output, since the allowed row simplices are compact. Its conjugate is $\sum\rho_{jr}\ln a_{jr}$ by rowwise exponential tilting. The inequality for all real $u$ therefore gives feasible row laws with output $p$ and average divergence at most $(\ln 2)H(J)$. The row supports force $R=S\setminus F_J$. Their divergences from the uniform reference on that fiber give exactly $A_0$ after changing to bits. This proves (3) including output zeros.

Now
$$
       H(S)=\mathbb E k_J+\sum_j\pi_j H(Q_j)+I(S;J)-A_0 .
$$
Since $\mathbb E b(A'_J)=b(A)+H(J)-\mathbb E k_J$, subtraction gives
$$
       B(A)-\mathbb E B(A'_J)=H(J)+I(S;J)-A_0 .
$$
Both information terms $I(S;J)$ and $A_0$ are between zero and $H(J)$. This proves (1). The same matrix argument applies to any orthonormal system whose columns are grouped with disjoint output supports in each group.

## 3. Failure for overlapping patterns

On the full one-bit cube take the first pattern $0$ and then the full cube. The two piece probabilities are $1/2$. The empty output label must have probability one, whereas (3) permits at most $1/2+(1/2)(1/2)=3/4$. The second pattern did not specify a bit that happened to be constant on its piece. To avoid that issue take the full two-bit cube with $00$ followed by the full cube. The second piece now spans both coordinates and the analogous upper bound is $1/4+(3/4)^2=13/16$. Tensoring with a three-point two-bit set makes $D>0$ and satisfies the budget of [RESIDUAL (1)](RESIDUAL.md). Use the event that the first two frequency bits are zero for the same contradiction. The actual pieces in all examples are disjoint.

For a general overlapping family one can still test the necessary and sufficient support condition for an exterior coupling alone. For every set of full frequency labels $E$ it is
$$
                p(E)\le\sum_j\pi_j Q_j(\{s\setminus F_j:s\in E\}).
$$
This is the finite flow criterion, since a row $(j,r)$ can supply precisely the labels with that projection. It says nothing by itself about the divergence cost.

## 4. What recursion would need

If each positive-deficit set in a class closed under the resulting pieces could be split this way into smaller dimensions with $2c/|A|\le(1-\delta)H(J)$ for a common $\delta>0$, (1) would give $B\le(2/\delta)D$ by induction. No such certificate is obtained here. In fact the condition is impossible for some simple sets, as shown in [the obstruction](OBSTRUCTION.md). The overlapping code of [PATTERNS](PATTERNS.md) need not have disjoint containing subcubes, and both the exact exterior coupling and the sign of the deficit change can fail for overlapping lists.
