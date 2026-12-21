# Common output angles, including acute angles

Use $C_*$, $E$, $V$, $c$ and $b_2$ in [BONUS](BONUS.md). Here $J_{\rm ang}$ is the sum over input directions of the mean change of angle divided by $\pi$. The chord cost $V_{\rm ch}$ uses half the Euclidean distance. Neither symbol stands for the scalar variation or the variance of BONUS. The [original comparison](../reconciliation/ANGLES.md) proves exact factors for $\theta\ge\pi/2$. We extend the reduction to every $\theta>0$ and the same factors to a larger interval. This gives no universal upper bound for signs.

## 1. Reduction for every common angle

Let $0<\theta\le\pi$ and set $\alpha=\sin^2(\theta/2)$, $\lambda=2\alpha=1-\cos\theta$. A unit-vector field with distinct values all at this angle defines a partition with law $Q(S)=\sum_j\widehat{\mathbf1_{A_j}}(S)^2$. Its first-power Fourier law and costs are
$$
 q_1=(1-\lambda)\delta_0+\lambda Q,\qquad
 J_{\rm ang}=(2\theta/\pi)I(Q),\qquad V_{\rm ch}=2\sqrt\alpha\, I(Q).
$$
These follow from the constant off-diagonal Gram entry and the change probability $2I(Q)$. Put $d=1-Q(0)$. Feasibility implies $\lambda d\le1$ even if $\lambda>1$.

**Every such field with at least three distinct values admits a binary coloring that strictly increases both first-power ratios at the same angle.** Use [the biased coloring](../vector/COARSENING.md) with independent colors of probability $t$ where $t(1-t)=1/6$. Write $R$ for the two-cell partition law after coloring. For $S\ne0$, letting $a_j=\widehat{\mathbf1_{A_j}}(S)$ and $Y=\sum_j(B_j-t)a_j$, one has $R(S)=2Y^2$ since $\sum a_j=0$. The centered second and fourth moments of each color are $1/6$ and $1/12$ respectively. Independence yields
$$
   \mathbb E R(S)=Q(S)/3,\qquad
   \mathbb E R(S)^2=Q(S)^2/3,\qquad
   \mathbb E I(R)=I(Q)/3 .
$$
For $Q(S)>0$, reweight the coloring law proportionally to $R(S)$, giving reweighted mean $Q(S)$. Jensen for $-\log_2(\lambda x)$ now gives
$\mathbb E\eta(\lambda R(S))\ge\eta(\lambda Q(S))/3$. At zero mass this holds by zero expectation.

Let $W=1-R(0)$. This is the probability that two independent inputs get different colors conditional on the coloring. Thus $0\le W\le d$, and $\mathbb E W=d/3$. Concavity of $\eta(1-\lambda W)$ on this whole interval gives
$$
                 \mathbb E\eta(1-\lambda W)\ge\eta(1-\lambda d)/3.
$$
The inequality is strict for at least three cells, because a nontrivial coloring merging two cells has $0<W<d$ and occurs with positive probability. The expression at $W=0$ is zero. Summing and taking the ratio to the mean cost proves the claim. Constant colorings contribute zero entropy and cost. Either two unit vectors at angle $\theta$ are feasible as the new outputs. For a binary partition $Q=(\delta_0+p_f)/2$ where $f$ is its sign. This proves the reduction even in each fixed dimension.

## 2. The profile

For $0<\alpha\le1$ define
$$
 \Gamma(\alpha)=\sup_{I(f)>0}
      \frac{H((1-\alpha)\delta_0+\alpha p_f)}{\alpha I(f)}
$$
over all signs on finite uniform cubes. Thus the exact common-angle suprema are
$$
 \boxed{\quad C_J^{\rm eq}(\theta)=\frac{\pi\alpha}{\theta}\Gamma(\alpha),
     \qquad C_V^{\rm eq}(\theta)=\sqrt{\alpha}\,\Gamma(\alpha).\quad} \tag{1}
$$
In particular $\Gamma\ge C_*$ by entropy concavity. For $v=V(f)>0$ put $M(x)=\eta(1-x)/x$ on $0<x\le1$, $M(0)=c$. Direct expansion gives
$$
  H((1-\alpha)\delta_0+\alpha p_f)/\alpha
     = E(f)+v\big[\log_2(1/\alpha)+M(\alpha v)\big].                 \tag{2}
$$
Since $M(x)\le c$ and $v\le I(f)$, [BONUS](BONUS.md) gives
$$
 \max\{C_*,h_2(\alpha)/\alpha\}\le\Gamma(\alpha)
       \le C_*+[\log_2(1/\alpha)+c-b_2]_+ .
$$
The second lower bound is a one-bit dictator. In particular
$$
       \boxed{\Gamma(\alpha)=C_*
          \quad\text{for }\alpha\ge\alpha_0=e\,2^{-b_2}.}           \tag{3}
$$
Here $e$ is the base of natural logarithms. The endpoint is about $0.0353$, or about $0.378$ radians after applying $2\arcsin\sqrt{\alpha_0}$. At $\theta=2\pi/3$ the angular factor in (1) is $(3/4)/(2/3)=9/8$. This recovers the [Gap audit multiplier](../reconciliation/TRACE.md) independently of any edge screen. There is no $9/8$ input influence in this argument.

If $C_*=\infty$, all the values of $\Gamma$ are infinite. If $C_*<\infty$, (3) cannot extend to every positive angle because $h_2(\alpha)/\alpha\to\infty$ as $\alpha\downarrow0$. The next calculation finds a range where the dictator gives the exact answer in that case.

## 3. A bound by the excess over variance

For a sign put $D=I-v=\sum_{|S|\ge2}(|S|-1)p_S$ and $a=\max_i|\widehat f(\{i\})|$, taking zero if there are no directions. If $C_*<\infty$, then
$$
                  E(f)\le5 C_* D,\qquad v(1-v)\le4D.              \tag{4}
$$
The second inequality is unconditional. Indeed $|\widehat f(\{i\})|\le I_i$ by taking the mean of the signed half-difference, whose magnitudes are zero and one. Hence when $a\le1/2$ we have $v\le a I+D$, giving $I\le4D$. When $a>1/2$ use a maximizing direction $i$. Then $D\ge I_i-a^2\ge a(1-a)$, so $1-v\le1-a^2\le3D$. Multiplication by the character in this direction permutes the spectrum and changes influence to
$$
        I(f\chi_i)=I+1-2I_i\le D+2(1-a)\le5D.
$$
Use $E(f)\le H(f)=H(f\chi_i)$ in this case. Constants and signed dictators have $D=E=0$.

In particular, with $L(\alpha)=h_2(\alpha)/\alpha$, for finite $C_*$,
$$
 \boxed{\quad
 0<\alpha\le\tfrac12,\quad L(\alpha)\ge5C_*+4c\alpha
        \quad\Longrightarrow\quad \Gamma(\alpha)=L(\alpha).\quad}  \tag{5}
$$
Indeed $M(x)=c(1-\sum_{k\ge1}x^k/[k(k+1)])$ for $0\le x<1$. On $[0,1/2]$ its derivative has magnitude at most $c/[2(1-x)]\le c$. Thus (2) is at most
$$
           E(f)+v L(\alpha)+c\alpha v(1-v)
       \le v L(\alpha)+(5C_*+4c\alpha)D .
$$
Use $I=v+D$ and the one-bit equality case. Condition (5) depends on the unknown $C_*$. It supplies no numerical small-angle threshold without a finite sign bound.

The function $M$ is continuous decreasing on $[0,1]$. Formula (2), $v/I\le1$ and uniform continuity of $M$ give continuity of $\Gamma$ on $(0,1]$ when finite, by a common modulus on each compact subinterval. It is nonincreasing. Thus in the finite case the equality set $\Gamma=C_*$ is a closed upper interval $[\alpha_c,1]$ with $0<\alpha_c\le\alpha_0$. Neither the exact transition nor the entire intervening profile has been determined here. The arguments use common angles throughout. The [unequal-angle obstruction](../reconciliation/UNEQUAL.md) remains.
