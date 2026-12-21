# Cutting off small retention in the determinant integral

This is a new test, distinct from the [amplitude and graph cutoffs](../leveled/LIMITS.md). Use [AVERAGING](AVERAGING.md) and [BALL](BALL.md) with $Q=2/3$. Only nonconstant signs of finite dimension are used for ratios. For $0\le\epsilon\le Q$ set
$$
  Z_f^\epsilon=\int_\epsilon^Q(1-q/Q)
                \frac{2\bar A(q)-\bar\Delta(q)}{q^2}\,dq,\qquad
  W=\sup_{n\ge1}\ \max_{f\ {\rm on}\ n\ {\rm inputs}}\frac{Z_f^0}{I(f)} .
$$
Thus $Z_f^0=Z_f(Q)$, with the continuous polynomial extension of the integrand at zero for each fixed sign. Denote by $C$ the full fair FEI supremum in nats. Then, allowing infinity,
$$
 \boxed{\begin{aligned}
    \lim_{\epsilon\downarrow0}\sup_n\max_f Z_f^\epsilon/I(f)
       &=W=\sup_n\lim_{\epsilon\downarrow0}\max_f Z_f^\epsilon/I(f),\\
                       W&\le C\le W+2+1/3+1/5+2\ln(3/2).
 \end{aligned}}                                                    \tag{1}
$$
There is no presumption of monotonicity in $\epsilon$ or of a uniform convergence rate over signs.

## 1. Proof and exact error

Since the integrand is $(1-q/Q)Y'(q)$ with $Y(0)=0$, the missing term is
$$
 \boxed{\displaystyle
   R_f(\epsilon)=Z_f^0-Z_f^\epsilon
      =(1-\epsilon/Q)Y(\epsilon)+\frac1Q\int_0^\epsilon Y(q)\,dq,
 \qquad 0\le R_f(\epsilon)\le4\epsilon V_2 .}                     \tag{2}
$$
This uses positivity **after integration** in BALL (2), then BALL (3). Thus the error divided by influence is uniform on every class with bounded $V_2/I$, in particular all signs up to fixed dimension $n$, where $V_2/I\le n-1$. The upper comparison $Z_f^\epsilon\le Z_f^0$ is simultaneous over every dimension. For the reverse, fix a finite sign, take the lower limit of the supremum as $\epsilon\downarrow0$, then take the supremum over finite signs. This proves the first line of (1). For the other order use finiteness at fixed dimension, or the stated uniform estimate. The second line is [AVERAGING (6)](AVERAGING.md).

In particular, if $C=\infty$, for every fixed $\epsilon>0$ up to $Q$ the supremum of $R_f(\epsilon)/I$ is infinite. Indeed $R_f(\epsilon)\ge(\epsilon/Q)Z_f(\epsilon)$, and (6) of AVERAGING works at $\epsilon$ with $2\ln(1/\epsilon)$ in place of $2\ln(3/2)$. Conversely if $C<\infty$, (2) and $Y(q)\le C I$ give $R_f(\epsilon)/I\le C$ simultaneously. Finiteness is very different from convergence to zero.

## 2. No dimension-uniform vanishing error

Take $L\ge2$ and $k=\lceil2\log_2 L\rceil$. On $2L+k$ independent fair signs form the products $U,V$ of two disjoint groups of $L$ signs each. Let $f=-1$ precisely when all $k$ further control signs are $+1$ and $U=V=-1$. Write $\delta=2^{-k}$. Then
$$
   I=\delta(L+k/2),\qquad
   H(f)=O(\delta(k+2)),\qquad s_{\max}(f)=2L+k .
$$
Indeed every data bit changes the sign with probability $\delta/2$ since the other product must be negative, and every control bit with probability $2\delta/4$. At every negative vertex all directions are sensitive, and these vertices have mass $\delta/4$. The fair spectrum is supported on unions of whole data groups and arbitrary controls, at most $2^{k+2}$ labels. Nonempty mass is $\delta(1-\delta/4)$, giving the entropy estimate by the chain rule. In particular $I\to0$ and even $H/I\to0$.

In (2) of BALL fix one data site $i$. On its exterior require all controls fixed at $+1$, all remaining data fixed except one live site $j$ in the opposite group. The induced two-bit function is negative at just one vertex. In the pair $T=\{j\}$ we have $|a|=|b|=1/2$ for either orientation. Its contribution is $u_j\Omega(1)/4$. All other contributions are nonnegative. There are $L$ mutually exclusive choices for $j$. The live probability times the conditional mean of $u_j$ is $q$, and fixed coordinates occur with probability $1-3q/2$. Summing over $i$ gives
$$
     Y(q)\ge 2L^2\delta(1-3q/2)^{2L+k-2}
                    \frac{q\ln2}{4}
$$
using $\Omega(1)\ge\ln2$. At $\epsilon_L=1/(3L)$, equation (2) implies
$$
      \liminf_{L\to\infty}\frac{R_f(\epsilon_L)}{I(f)}
                        \ge\frac{\ln2}{6e}>0 .                    \tag{3}
$$
For an arbitrary vanishing $\epsilon$ the same conclusion holds with $L=\lfloor1/(3\epsilon)\rfloor$ by $L\epsilon\to1/3$. Because $V_2/I\le2L+k-1$, this example also prevents replacing the factor $V_2/I$ in (2) by a universal sublinear function of dimension for a bound linear in $\epsilon$. The example can make $Z_f^\epsilon$ negative while $Z_f^0\ge0$. For that last statement, the hard restriction entropy for this family is $O(\delta(k+2))$ in expectation by the same group support argument, concavity of $h$ and expected negative mass $\delta/4$. Apply $Z_f^0\le B(Q)$.

## 3. Zero error and signs

Here zero cutoff includes the entire integral, and $\epsilon=Q$ gives zero. These are direct identities. The construction and every comparison above already use signs. No thresholding or change of signs on rare inputs enters (1). The test gives no uniform bound for $W$.

For comparison, the earlier [amplitude cutoff](../leveled/LIMITS.md) on $n=d^2$ has $\lim_{\rho\downarrow0}\sup_d U_d(\rho)=C$ while $\sup_d\lim_{\rho\downarrow0}U_d(\rho)=2\ln2$. Its upper comparison controls average influence after arbitrary rounding on unsaturated vertices. The per-vertex conclusion can fail. For the earlier bounded [graph cutoff](../replacements/KERNEL.md), reversing the order gives $\sup_f H(f)/s_{\max}(f)$, whose equality to $C$ is not shown. No step transfers a pointwise sensitivity estimate through a rounding.
