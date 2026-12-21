# An exact nonnegative integral using the signed transform

Let $f$ be a sign on $n$ independent uniform signs. Use the multilinear polynomial with its Walsh coefficients $a_s=\mathbb E f(X)\chi_s(X)$, also for arguments outside the cube. Set $p_s=a_s^2$, $S\sim p$, $\mu_i=\Pr(i\in S)$, $I=\sum_i\mu_i$ and $H=H(p)$ in nats. For time parameters $t_i\ge0$, $q_i=e^{-t_i}$, take independent variables
$$
 Z_i=q_i^{-1/2}D_i X_i,\qquad
       \Pr(D_i=1)=q_i,\quad \Pr(D_i=0)=1-q_i ,
$$
with $D$ independent of the fair signs $X$. Each variable is centered with second moment one. Define $A_i,B_i$ by
$$
           f(Z)=A_i(Z_{-i})+Z_i B_i(Z_{-i}).
$$
In particular $\mathbb E B_i^2=\mu_i$ by orthogonality. Introduce the functions
$$
 \phi(u)=u^2\ln u^2,\quad
 \Phi(z)=z\big[(z+1)\ln|z+1|+(z-1)\ln|z-1|-2z\ln z\big]\quad(z\ge0)
$$
with continuous conventions at zeros. Define
$$
  G(\boldsymbol t)=\sum_i t_i\mu_i-\mathbb E\phi(f(Z)).
$$
**Theorem.** Along the common time path $t_i=t$,
$$
     \boxed{\quad H=\int_0^\infty
          \sum_i\mathbb E B_i^2\,
                   \Phi\!\left(e^{-t/2}|A_i/B_i|\right)\,dt .\quad}       \tag{1}
$$
The expectation applies to the whole product. A zero $B_i$ means zero summand. All contributions are nonnegative. One may also integrate the individual partial derivatives along any piecewise smooth nondecreasing path starting at zero and sending all times to infinity. The integrand uses the actual signed coefficients before taking absolute values.

## 1. The derivative

With all other entries held fixed, write $a=A_i$, $b=B_i$, $q=q_i$ and $u=b/\sqrt q$. The conditional mean of $\phi$ is
$$
    (1-q)\phi(a)+\tfrac q2[\phi(a+u)+\phi(a-u)] .
$$
Its derivative in $t_i$ is
$$
  q\left(\phi(a)-\tfrac12[\phi(a+u)+\phi(a-u)]
               +\tfrac u4[\phi'(a+u)-\phi'(a-u)]\right).
$$
The derivative $\phi'(x)=2x(1+\ln x^2)$ extends continuously at zero. Subtracting the display from $b^2=q u^2$, and canceling the terms in $\ln u^2$ when $u\ne0$, gives $b^2\Phi(|a/u|)$. When $u=0$ the conditional mean is independent of the parameter. Hence
$$
         \partial_i G=\mathbb E B_i^2\Phi(\sqrt{q_i}|A_i/B_i|).
$$
For $z>0$,
$$
            \Phi(z)=z\int_0^1\ln\frac{z+x}{|z-x|}\,dx>0 .
$$
Integrating $\ln |z-x|$ gives the expression above and the possible singularity is integrable. For $z=0$ the defining expression gives zero.

For $0<z\le1$ one has
$$
 z^2(2\ln2-2\ln z)\le\Phi(z)\le z^2(2-2\ln z).
$$
Indeed $[(1+z)\ln(1+z)-(1-z)\ln(1-z)]/z$ is the average of $2+\ln(1-x^2)$ on $[0,z]$, decreasing from two to $2\ln2$. For $z\ge1$, expand the integral into the positive power series
$\Phi(z)=\sum_{k\ge0}z^{-2k}/[(2k+1)(k+1)]$, also valid at one by monotone convergence. Thus $1\le\Phi(z)\le 2\ln2$ there, and $\Phi$ is bounded by two everywhere.

## 2. The endpoints and the link to the noisy observation

For $D=y$ (viewed as a set), put
$$
    g_y(x)=\sum_{s\subseteq y} a_s\chi_s(x)\prod_{i\in s}q_i^{-1/2},
      \qquad m_y=\mathbb E_X g_y(X)^2 .
$$
Then $f(Z)=g_D(X)$. If $Q$ denotes the law of $D$, the output $Y=S\cup D$ with $S,D$ independent has law $P(y)=Q(y)m_y$. This holds even at $q_i=1$ on the support of $Q$. With $W=\mathsf I(S;Y)$ in nats, the likelihood computation of [NOISE](../channels/NOISE.md) gives
$$
 \begin{split}
       W&=\sum_i t_i\mu_i-\mathbb E_Q m_y\ln m_y,\\
       W-G&=\mathbb E_Q\operatorname{Ent}_X(g_y^2),\qquad
            0\le W-G\le2I.                                         \tag{2}
 \end{split}
$$
Here $\operatorname{Ent}(r)=\mathbb E r\ln(r/\mathbb E r)$ for nonnegative $r$, zero at zero mean. The upper bound follows from the two-point inequality of [GRAPH §1](../channels/GRAPH.md) applied at each $y$. The expected squared coefficient at $s$ is precisely $p_s$. This calculation is valid for arbitrary real $f$ of unit norm.

For signs, $G(0)=0$. More generally $G(0)=-\operatorname{Ent}(f^2)$. When all times diverge, $W\to H$ by finite-alphabet continuity. For every $y$ of positive $p_y$, the normalized polynomial $g_y/\sqrt{m_y}$ tends to $\operatorname{sgn}(a_y)\chi_y$ since every proper subset term has at least one extra factor $\sqrt{q_i}$ relative to that term. Thus $\operatorname{Ent}(g_y^2)/m_y\to0$. For $p_y=0$ the output probability tends to zero and the conditional relative entropy is at most $n\ln2$. Zero $m_y$ needs no term. Therefore $W-G\to0$. Integrating proves (1), and gives $H+\operatorname{Ent}(f^2)$ for any real unit vector. The zero-dimensional sign has both sides zero.

A more specific interpretation holds for a sign. The joint law $Q(y)2^{-n}g_y(x)^2$ has uniform $X$ marginal and output law $P$. Indeed
$$
     \mathbb E_Q g_y(x)^2
        =\sum_{s,u}a_sa_u\chi_{s\triangle u}(x)
                       \prod_{j\in s\triangle u}\sqrt{q_j}=1
$$
by $f^2=1$. So $W-G$ is mutual information between the output and the spatial sign vector in this new joint law. The independent experiment defining $W$ need not include this spatial variable.

## 3. What remains

For a positive $I$ the desired inequality is equivalent to bounding the area of (1) divided by $I$. The pointwise bound $2I$ does not suffice. The difference between integrals of this new rate and of [the detection rate](../channels/NOISE.md) over any single interval is at most $2I$ by (2). This does not bound the sum of the absolute differences over many intervals. The zero-time derivative in (1) vanishes for a sign because $A_i B_i=0$ on the ordinary cube. This differs from the derivative of $W$ there.
