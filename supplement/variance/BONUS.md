# A uniform variance term at the optimal sign constant

Let $C_*$ be the supremum of $H(f)/I(f)$ for nonconstant signs on all finite uniform cubes. Entropies here are in **bits**. The following identity of suprema allows $+\infty$. All arguments are local written calculations for review.

On the uniform binary cube write $a_S=\mathbb E g(x)(-1)^{S\cdot x}$, $p_S=a_S^2$, $\eta(p)=-p\log_2 p$, $\eta(0)=0$, and define
$$
  V(g)=\sum_{S\ne0}p_S,\quad E(g)=\sum_{S\ne0}\eta(p_S),\quad
  P_b(g)=E(g)+bV(g),\quad
  J(g)=\tfrac12\sum_i\mathbb E|g(x)-g(x\oplus e_i)|.
$$
Here $0$ denotes the empty label, and $V$ is variance. For signs $H=E+\eta(p_0)$ and $J=I=\sum |S|p_S$. The graph has unordered Hamming edges, so $J$ sums their absolute differences divided by the number of vertices. Internal edges of a sign class contribute zero. See [the earlier error and its correction](../reconciliation/TRACE.md). The symbol $J$ in this note denotes scalar total variation, distinct from the angular cost in that trace.

Set $c=1/\ln 2$ and
$$
               b_2=\frac{54+36\log_2(4/3)}{11}=6.267395\ldots .
$$
We prove, for each $3c\le b\le b_2$,
$$
 \boxed{\quad
 C_*=\sup_{f\text{ sign}}\frac{P_b(f)}{I(f)}
     =\sup_{|g|\le1}\frac{P_b(g)}{J(g)} .\quad}                      \tag{1}
$$
All denominators in suprema must be positive. The sign equality works for $c\le b\le b_2$. In particular this identifies the constant in [the earlier real-function reduction](../transport/DUAL.md) exactly after converting nats to bits. It also provides a new variance term in [the partition and angle comparisons](ANGLES.md). It does not upper-bound $C_*$ by a number.

## 1. Combining two disjoint copies

Choose the larger sign class $A$ of a nonconstant sign $f$, either one at balance. Put $q=\Pr(A)$, $1/2\le q<1$, $v=V(f)=4q(1-q)$, and let $g$ be positive precisely on $A\times A$ on two independent copies of the cube. The squared-mass entropy of an indicator, including its constant coefficient, is denoted by $T(A)=\sum_S\eta(\widehat{\mathbf1_A}(S)^2)$. Elementary rescaling gives
$$
 4T(A)=E(f)+B(q)v,\qquad
 B(q)=2+\frac{2q}{1-q}\log_2(1/q).
$$
Indeed the nonempty terms on the left give $E(f)+2v$, and the constant gives $4\eta(q^2)$. The same identity holds on either sign class with its own probability. By the product rule $T(A\times A)=2qT(A)$, since the total mass of the indicator spectrum is $q$. A changing edge of either copy matters exactly when the other input belongs to $A$. Thus
$$
 I(g)=2qI(f),\qquad V(g)=q(1+q)v,\qquad
 E(g)+B(q^2)V(g)=2q(E(f)+B(q)v).
$$
In particular writing $r(q)=(1+q)/2$ gives the two exact updates
$$
 \begin{split}
 \frac{V(g)}{I(g)}&=r(q)\frac v{I(f)},\\
 \frac{P_b(g)}{I(g)}-\frac{P_b(f)}{I(f)}
     &=\frac v{I(f)}A_b(q),\\
 A_b(q)&=B(q)-r(q)B(q^2)-(1-r(q))b\\
       &=(1-q)(1-b/2)-2q\log_2 q .
 \end{split}                                                       \tag{2}
$$
At the next step choose the larger class afresh, with probability $Q(q)=\max(q^2,1-q^2)$. In particular $B(q^2)$ in (2) uses the actual product class even when $q^2<1/2$.

## 2. The two-step calculation

One step suffices for $b=6$. Indeed
$$
 D(q):=2+\frac{4q}{1-q}\log_2(1/q),\qquad
 A_b(q)=(1-r(q))(D(q)-b).
$$
$D$ is increasing since $\ln(1/q)>1-q$ for $q<1$. Its value at $1/2$ is six. A balanced input gives a **negative** first increment for $b>6$.

For $b=b_2$ the two-step increment, divided by $v/I(f)$, satisfies
$$
                G(q)=A_b(q)+r(q)A_b(Q(q))\ge0.                    \tag{3}
$$
Equality occurs exactly at $q=1/2$. We give details to avoid relying on numerical sampling. Write $A=A_b$, $s=1/\sqrt2$. The identities
$$
 A'(q)=b/2-1-2\log_2 q-2c,\qquad A''(q)=-2c/q
$$
show $A$ is strictly concave and increasing on $[1/2,3/4]$ because $A'(3/4)>0$. Useful elementary bounds are $0.4150<\log_2(4/3)<0.4151$, $c<1.443$, $6.267<b<6.268$, $D(9/16)>6.268$ and $0.707<s<0.708$. The logarithm interval follows by raising to the 10,000th power, the bound on $c$ from the first four positive terms of $\ln2=2\sum_{j\ge0}3^{-2j-1}/(2j+1)$. Use $\log_2(16/9)=2\log_2(4/3)$ for $D(9/16)$. Exact comparisons are in [the checks](bonus_checks.py).

* For $1/2\le q\le s$, $Q=1-q^2\in[1/2,3/4]$. Here $A(Q)$ is concave and decreasing, so multiplying by the positive increasing affine $r$ preserves concavity by the second derivative rule. Hence $G$ is strictly concave. At $1/2$ its value is $(54+36\log_2(4/3)-11b)/32=0$. At $s$, $A(s)=(1-s)(1-b/2)+s>0.081$, and $A(1/2)=(6-b)/4>-0.067$. This gives $G(s)>0$ and proves the assertion throughout this interval.
* For $s\le q\le3/4$, both $q$ and $Q=q^2$ lie in $[1/2,3/4]$. Therefore $A(q)\ge A(s)>0.081$ and $r(q)A(Q)\ge -0.067$.
* For $3/4\le q<1$, both arguments are at least $9/16$. Use $D(9/16)>b$.

At balance the expression for $G(1/2)$ is also a counterexample to increasing $b$ beyond $b_2$ in this particular two-step monotonicity assertion. There is no claim that $b_2$ is the largest possible coefficient in (1).

## 3. Passing to the sign supremum

Iterate the construction. From any starting $q<1$ the sequence eventually enters $[1/2,3/4]$, since while above $3/4$ it repeatedly squares. The interval is invariant. Thereafter each $r\le7/8$, so $v_j/I_j\to0$. By (3) the even terms of $P_{b_2}/I$ are nondecreasing. Since $0\le\eta(p_0)\le c(1-p_0)=cV$ for a sign, the difference from $H/I$ tends to zero. Every starting $P_{b_2}(f)/I(f)$ is therefore at most $C_*$. Conversely $P_b(f)\ge H(f)$ for $b\ge c$. This proves the sign comparison for the stated interval. No finite maximizing sign or limit maximizing sign is assumed.

## 4. Transfer to bounded real functions

For a real $g$ with $|g|\le1$ and $t$ uniform on $[-1,1]$, put $f_t=2\mathbf1_{\{g\ge t\}}-1$. Then $\mathbb E_t f_t=g$ and $\mathbb E_t I(f_t)=J(g)$ by taking the length of the threshold interval on each edge. For $|z|\le1$ set $\phi_b(z)=\eta(z^2)+bz^2$ with $\phi_b(0)=0$. Its derivative is continuous at zero and away from zero
$$
             \phi_b''(z)=2(b-3c-2\log_2|z|).
$$
Thus $\phi_{3c}$ is convex. Jensen on every nonempty coefficient gives a remainder for $b\ge3c$,
$$
 P_b(g)+(b-3c)(\mathbb E_t V(f_t)-V(g))
       \le\mathbb E_t P_b(f_t).
                                                                    \tag{4}
$$
At finite $C_*$ the right side is at most $C_* J(g)$ by the sign result. The reverse supremum inequality follows by using signs, also if $C_*=\infty$. When $J=0$ the function is constant and all terms on the left are zero. The nonnegative remainder equals $b-3c$ times the sum of the variances in $t$ of the nonempty coefficients.

If $\mu=\mathbb E g^2>0$ and $p^g_S=\widehat g(S)^2/\mu$, then
$$
              \mu H(p^g)\le E(g)+c V(g).
$$
In fact the nonempty contribution is $E(g)+V(g)\log_2\mu\le E(g)$, and the empty contribution is at most $cV(g)$. Hence $\mu H(p^g)+(b_2-c)V(g)\le P_{b_2}(g)$. This form will be useful for [one conditioned group of labels](FIBERS.md).
