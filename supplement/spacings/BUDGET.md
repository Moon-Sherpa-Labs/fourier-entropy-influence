# A conditional completion with just one average constraint

Use [MASK](MASK.md). A **completion law** is any distribution $Q_{P,T}$ supported on the positive-probability supersets of the observed $T$. It may depend on the entire mask and on $T$, and is chosen without access to the realized $K$. The reference law is
$$
        \mu_T(B)=p_B\mathbf1_{B\supseteq T}/W,\qquad
        W=\Pr(B\supseteq T),\qquad z_P(B)=|B\cap P|.
$$
For $\beta\ge\alpha$ let
$$
 R_\beta(p)=
 \min\{\mathbb E{\rm KL}(Q_{P,T}\Vert\mu_T):
                         \mathbb E\mathbb E_{Q_{P,T}} z_P(B)\le\beta I\}.
$$
This budget controls only the **mean number of hits in the hidden part**. In particular large $B$ can be used. There is no requirement on $|B\cap J|$ except that it includes $T$. The outer average uses the true observation law of $(P,T)$. The exact posterior $p(\cdot\mid B\cap J=T)$ is feasible since its mean charge is $\alpha I$. All spaces are finite. Define
$$
 \Theta=H(T\mid P)-\mathbb E\ln(1/W)
       =\mathbb E\ln[W/p_P(T)],\qquad
 D_\alpha=\sup_{f:I>0} H(T\mid P)/I
$$
where the supremum uses sign spectra. $\Theta$ is the cost of the exact posterior. This conditional-mask quantity differs from the earlier unobserved-mask $\Theta_q$ of [CONTAINMENT](../smoothing/CONTAINMENT.md).

## 1. Uniform comparison for a single experiment

For any probability law $p$ and $\beta\ge\alpha$,
$$
 \boxed{\quad
 \Theta-(q+\beta)I\ln(1/\alpha)
                 \le R_\beta(p)\le\Theta,\qquad
 R_\alpha(p)\le\mathbb E M\le\Theta+H(K\mid P,T).\quad}           \tag{1}
$$
For $s\ge0$ put $Z(s)=\mathbb E_{\mu_T} e^{-s z_P(B)}$ at a fixed observation. The log-sum inequality gives
$$
          {\rm KL}(Q\Vert\mu_T)+s\mathbb E_Q z_P\ge-\ln Z(s)
$$
with equality at $\mu_T(B)e^{-s z_P(B)}/Z(s)$. When $s=\ln(1/\alpha)$ the reference mass from MASK is $\alpha^{|T|}W Z(s)$. The normalization proved there gives
$$
    H(T\mid P)\le q I s+\mathbb E\ln(1/W)+\mathbb E[-\ln Z(s)].
$$
Combine the inequalities to get the first lower bound. For the second, condition $\mu_T$ on $z_P(B)\le K$, costing $M=\ln(W/V)$. Then mix these conditional laws over the actual distribution of $K$ given $P,T$. The result only depends on $P,T$, still has mean charge at most $\alpha I$, and costs at most $\mathbb E M$ by convexity of relative entropy. The remaining bound follows from (1) of MASK.

In particular allowing a mean charge of $\beta I$ only, with no upper cutoff at individual observations, relaxes the exact posterior cost by at most $(q+\beta)I\ln(1/\alpha)$. For any competing law one can allow both an information and a mean charge on the same left side,
$$
  \mathbb E{\rm KL}(Q\Vert\mu_T)
    +s\,\mathbb E\mathbb E_Q z_P
                    \ \ge\ \Theta-q I s\qquad(s=\ln(1/\alpha)).   \tag{2}
$$
## 2. Relating the optimized cost to the full sign supremum

Write $C=\sup H/I$ on nonconstant signs in nats, $\mathcal R_\beta=\sup_f R_\beta(p_f)/I(f)$ and $\mathcal M=\sup_f\mathbb E M/I(f)$. For every fixed $0<\alpha<1$ and $\beta\ge\alpha$,
$$
 \boxed{\begin{aligned}
 qC\le D_\alpha=\sup_f\Theta/I&\le qC+2\alpha,\\
 D_\alpha-(q+\beta)\ln(1/\alpha)
       \ \le\ \mathcal R_\beta&\le D_\alpha,\qquad
 \mathcal R_\alpha\le\mathcal M\le C .
 \end{aligned}}                                                   \tag{3}
$$
Interpret the inequalities as inequalities of extended numbers. In particular if $R_\beta\le LI$ on every sign, then
$$
               C\le[L+(q+\beta)\ln(1/\alpha)]/q.                 \tag{4}
$$
For the sampled-count test with $\alpha=1/2$, it suffices to prove $\mathbb E M\le LI$ and (4) gives $C\le 2L+2\ln2$ by taking $\beta=\alpha$. The single-sign inequality of MASK (4) degenerates at this very parameter. Formula (4) here makes a comparison **between all-dimension suprema**.

For the proof, $H(T\mid P)\ge qH$ by the entropy chain rule. For any mask, condition instead on a uniform input on $P$ and take the Walsh spectrum of the resulting sign on $J$. The gain on mixing over the input assignment is at most $2\sum_{i\in P} I_i$, by the information estimate of [LOCAL §2](LOCAL.md) applied in the order with $J$ first, or by tensorizing the ordinary input entropy bound for each partial coefficient. Details of the former argument are as follows. The one-site input deficits for the suffix $P$ sum to $\mathsf I(S;X_P)$ by the chain rule in reverse order and are at most $2\sum_{i\in P}I_i$. The marginal given these inputs on the label $T$ is exactly the restricted sign spectrum. The gain is $\mathsf I(T;X_P)\le\mathsf I(S;X_P)$. Its expected conditional influence is $\sum_{j\in J}I_j$ by averaging flips. Use the sign supremum on each restriction when $C<\infty$ and average masks.

To show the equality in (3), use the rare parity modification of CONTAINMENT with any fixed nonconstant seed $f$ on $n$ bits. Form $F=f^{\otimes m}$ and use a fresh sign $z$, along with $r=\lceil3\log_2(m+1)\rceil$ selector bits. On their all-positive input use the parity of all $mn$ seed bits and $z$, otherwise use $F$. Write $\delta=2^{-r}$. The energy is
$$
           I_*=(1-\delta)m I(f)+\delta(mn+1)+r\delta .
$$
Each selector flip is relevant with probability $\delta$ since the other selectors must all be positive and the independent $z$ makes disagreement fair. The full label has probability $\delta^2$, by its coefficient on the parity branch. Thus all inclusion probabilities $W$ are at least $\delta^2$, giving $\mathbb E\ln(1/W)=O(\ln m)$. The squared Walsh law has a component of weight $(1-\delta)^2$ equal to the original product law with $z$ and selector labels empty. This follows by projecting onto empty selector label and absence of $z$. Concavity of entropy conditional on the independent mask gives $H_*(T\mid P)\ge (1-\delta)^2 m H_f(T\mid P)$. Divide by $I_*$ and take $m\to\infty$ with the seed fixed. This proves $\sup\Theta/I\ge D_\alpha$, the reverse being immediate. Formula (1) completes (3).

The change to the seed is essential here. One cannot presume that $\mathbb E\ln(1/W)$ is small for the original sign. Nor does controlling $\Theta$ on the modified signs entail a new bound on $C$ without an estimate on those signs.

## 3. Exact scalar optimization and tensor products

Put $L(s)=\mathbb E[-\ln Z(s)]$. Then
$$
                   R_\beta(p)=\sup_{s\ge0}[L(s)-s\beta I].        \tag{5}
$$
The derivative $L'(s)$ is the mean hidden count in the tilted laws of §1. The second derivative is minus their mean variance. Thus for $L'(0)\le\beta I$ use the unchanged laws. For $\mathbb E\min_{\mu_T>0} z_P(B)<\beta I<L'(0)$, a finite tilt attains the prescribed mean by continuity. At the smallest feasible charge use the reference laws conditioned on their minima and let $s\to\infty$ in the scalar formula. These cases and the zero-input case exhaust the possibilities. In particular the **same** tilt parameter applies to all masks and observations. The particular choice $s=\ln(1/\alpha)$ already comes within $(q+\beta)I\ln(1/\alpha)$ of optimality by §1.

For $m$ independent copies of a fixed law, the moment generating functions factor conditional on the observations, so $R_\beta(p^{\otimes m})=m R_\beta(p)$. For the actual sampled-count test let $M^{(m)}$ be its random log ratio on the concatenation, with a **single** count cap summed over the copies. Then
$$
                  \lim_{m\to\infty}\frac{\mathbb E M^{(m)}}m
                                     = R_\alpha(p).              \tag{6}
$$
Here the limit fixes the finite law. To verify it, couple all the observations by an infinite independent sequence of triples $(P_j,T_j,K_j)$. The mass $e^{-M^{(m)}}$ is the probability under the product of the reference laws that $\sum z_{P_j}(B_j)\le\sum K_j$. By (5) and the exponential bound, the lower limit of $M^{(m)}/m$ is at least $R_\alpha$ almost surely, using the law of large numbers for the finitely many observation frequencies and the actual counts.

For the other direction put $a_0=\mathbb E\min_{\mu_T>0}z_P(B)$. If $a_0=\alpha I$, then $K$ equals that minimum almost surely, so all independent completions must achieve their individual minima. This gives (6) immediately. If $a_0<\alpha I$, choose any finite tilt with $L'(s)<\alpha I$. Conditional on the observations, under this product tilt the sample mean of the hidden counts is within $\epsilon$ of $L'(s)$ with probability tending to one by bounded variance and the empirical observation frequencies. Choose $\epsilon$ smaller than the slack. On this event the constraint holds eventually and the reference probability divided by the tilted probability is at least
$$
        \exp\!\left(\sum_{j=1}^m\ln Z_j(s)
                               +ms(L'(s)-\epsilon)\right).
$$
Hence $\limsup M^{(m)}/m\le L(s)-s L'(s)$ on sending $\epsilon$ to zero. Approach the optimizing mean from below, or use $s=0$ if it already has strict slack. If the zero tilt attains equality, positive tilts approach it since some conditional variance must be nonzero when $a_0<\alpha I=L'(0)$. This proves the almost sure limit. Each normalized log is bounded by $\max_{S:p_S>0}\ln(1/p_S)$ since the actual $S$ always qualifies, giving convergence of expectations. No convergence rate uniform over laws of growing support is used.


### The minimum boundary for actual mask experiments

In the stated regime $0<\alpha<1$, the boundary $a_0=\alpha I$ occurs **exactly for a point mass**. In that case every conditional completion law is deterministic and the optimum costs zero, even for nonempty deterministic labels. Otherwise choose two positive labels $S_0,B_0$ in an order such that $S_0\setminus B_0\ne\varnothing$. Sampling $S_0$ and taking $P=S_0\setminus B_0$ has positive probability. Then $K>0$, while $B_0$ contains $T=S_0\cap B_0$ and has zero hidden hits. Everywhere the minimum is at most $K$. Thus $a_0<\alpha I$. In particular a strictly active constraint for $\beta\ge\alpha$ always has a **finite** optimizer. The proof supplies no uniform positive slack in $a_0<\alpha I$ over growing supports.

For signs, a point mass at $S_0$ means exactly $f=\pm\chi_{S_0}$ by Walsh inversion. The distinction is relevant to (6) even when $I>0$.
