# What can every nonnegative walk comparison detect?

This is a limitation of a family of proofs suggested by the [single comparison for symmetric signs](../mixtures/COMMON.md). It concerns unrestricted signs. Use nats and the uniform $N$-bit cube. Identify Fourier labels with binary vectors. For any probability law $P$ on these labels define
$$
       d_P(u)=\Pr_{S\sim P}[S\cdot u=1],\qquad v_P=1-P(0).
$$
If $P=\widehat f^{\,2}$ for a sign, then $d_P(u)=\Pr_X[f(X)\ne f(X+u)]$ by autocorrelation. In particular $I(f)=\sum_i d_P(e_i)$. Throughout, a comparison law $Q$ can be **any probability law**. It need not come from a sign.

For arbitrary coefficients $\lambda_u\ge0$ define
$$
    W(S)=\sum_{u\ne0}\lambda_u\mathbf1_{\{S\cdot u=1\}},
    \qquad Z=\sum_{S\ne0}e^{-W(S)}.
$$
Thus $\mathbb E_P W=\sum_u\lambda_u d_P(u)$. This includes any nonnegative summable mixture of translation walk losses, since a walk endpoint displacement has a probability law on finitely many $u$. No symmetry or restriction on the sizes of the coefficients is imposed. They can be optimized anew for each $P$. Let
$$
              \mathcal V(P)=\max_{Q:\ d_Q(u)\le d_P(u)\ \forall u} H(Q).
$$
The [example](EXAMPLE.md) makes $\mathcal V(P)/I$ unbounded while $H(P)/I$ tends to zero.

## 1. Exact optimum within the method

There are two equivalent infima for $\mathcal V(P)$:
$$
 \boxed{\begin{split}
  \mathcal V(P)&=\inf_{\lambda\ge0}[\mathbb E_P W+\ln(1+Z)]\\
     &=\inf_{\lambda\ge0,\ R}
                  [\mathbb E_P W+R(v_P)] .
 \end{split}}                                                     \tag{1}
$$
In the second line $R$ must be nondecreasing on $[0,1]$ and the inequality
$H(Q)\le\mathbb E_Q W+R(v_Q)$ must hold for **every** probability law $Q$. At fixed $W$ it suffices to take
$$
           R(v)=\max_{0\le a\le v}\big[h(a)+a\ln Z\big].
$$
This follows by conditioning on the nonempty labels and applying the entropy comparison to the law proportional to $e^{-W}$ there. Equality at fixed nonempty mass $a$ is attained by putting that conditional law on the nonempty labels and the remaining mass at zero. This permits a sharper monotone charge than $v(1+\ln\max(1,Z)-\ln v)$ from COMMON.

To prove the first identity, the relative entropy inequality against the full Gibbs law gives an upper estimate on every feasible $H(Q)$. Conversely increase all the upper constraints by $\epsilon>0$. Minimize
$$
     \sum_{u\ne0}\lambda_u(d_P(u)+\epsilon)+\ln(1+Z)
$$
in the nonnegative orthant. A minimizer exists since this is at least $\epsilon\sum_u\lambda_u$ and continuous. Its partial derivatives are $d_P(u)+\epsilon-d_{Q_\epsilon}(u)$ where $Q_\epsilon(S)=e^{-W(S)}/(1+Z)$. Each derivative is nonnegative and vanishes at a positive coefficient. Thus the minimizer gives a feasible law for the relaxed constraints, and the objective is exactly its entropy by complementary slackness. As $\epsilon$ decreases to zero any limit point of these laws is feasible for the original problem by compactness. Entropy is continuous, and the relaxed minimum is at least the original infimum. This proves equality, including zero constraints.

For the second identity, averaging over uniform displacements gives $\mathbb E_u d_Q(u)=v_Q/2$. Thus feasibility implies $v_Q\le v_P$, so monotonicity gives $H(Q)\le\mathbb E_P W+R(v_P)$. Conversely the constant function $R=\ln(1+Z)$ is allowed. This proves (1).

For Walsh signs the resulting optimum is no larger than the elementary counting bound
$$
                    \mathcal V(P)\le I\ln(eN/I),                  \tag{2}
$$
with value zero at $I=0$. Indeed every feasible $Q$ has expected size $J\le I$ by the singleton constraints. Subadditivity and concavity bound its entropy by $N h(J/N)\le J\ln(eN/J)$, increasing up to $N$. The examples attain (2) up to $o(I)$ even allowing **all** displacements in the optimization.

## 2. Why the restriction to monotone charges matters

If the variance is fixed at exactly $v_P$, nonnegative slack in each displacement and equality of their average force $d_Q=d_P$ everywhere. Since $1-2d_Q$ is the Walsh transform of $Q$ in the probability convention, inversion forces $Q=P$. At this level the exact constraints retain the original distribution.

There is a corresponding observation on the price side. If $R$ need not be monotone one can always approach $H(P)$ itself using $h(v)+v\ln Z$. To see this, for $v_P>0$ choose any positive probability $q$ on nonempty labels approaching the conditional law of $P$ there. Set $w(0)=0$ and $w(S)=-\ln q(S)$ elsewhere. Its Walsh expansion in the **label** variable gives
$$
  w(S)=\sum_{u\ne0}(-2\widehat w(u))\mathbf1_{\{S\cdot u=1\}} ,
$$
since $w(0)=0$. Add $K\mathbf1_{\{S\ne0\}}$ with $K\ge0$ sufficiently large. Each coefficient in this representation increases by $2K/2^N$, so all are now nonnegative. The new normalizer is $e^{-K}$. In the conditional comparison, the resulting $K v_P$ cancels exactly against $v_P\ln Z$. The limit is $H(P)$. At $v_P=0$ the entropy is already zero. This calculation supplies no upper bound by influence. It shows why dropping or keeping the normalization cancellation changes the question.

In particular the negative result in (1) does not apply to all uses of signed losses, to entropy estimates using additional Boolean identities, or to choosing a comparison only after restricting the domain of possible label laws. No universal FEI constant or disproof is obtained.
