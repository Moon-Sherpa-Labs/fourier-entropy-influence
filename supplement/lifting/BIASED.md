# The exact price for a nonuniform bit

This supplies a separate proof of the proposed price (5) in [TRANSFER](TRANSFER.md) and determines the sharp price. The reversed interpolation step recorded there remains false. This proof uses the convexity of a two-variable expression after rescaling by the input probabilities.

Fix $L>1$, $\rho=1/L$, $r=2/(1+\rho)$ and a random bit with probabilities $0<p\le q=1-p<1$. Interchange the two outcomes if necessary. Put $h=\tfrac12\ln(q/p)$, $v=4pq=\operatorname{sech}^2 h$ and $A_L=L\ln((L+1)/(L-1))$. For any real $g$ on this bit the largest $\lambda$ for which
$$
           (\mathbb E g)^2+\lambda\operatorname{Var}g\le\|g\|_r^2
                                                                    \tag{1}
$$
holds for every $g$ is
$$
 \boxed{\displaystyle \lambda_*=
       \frac{\sinh((1-\rho)h)}{\sinh((1+\rho)h)}\quad (h>0),\qquad
       \lambda_*=r-1\quad(h=0).}                                    \tag{2}
$$
Consequently with zero price for the constant the least allowable price in the transfer theorem for the other coefficient is $c_L(h)=-L\ln\lambda_*$. It satisfies
$$
 2h\coth h\ \le\ c_L(h)\ \le\
      A_L+2(h\coth h-1)\ \le\ A_L+\ln(1/v).                         \tag{3}
$$
At $h=0$ use $h\coth h=1$. The first bound is the limit as $L\to\infty$.

## 1. The scalar convexity

For nonnegative $a,b$ not both zero put $t=2ab/(a^2+b^2)$. By homogeneity and symmetry
$$
    \phi(t)=\frac{(a^r+b^r)^{2/r}}{a^2+b^2}
$$
is well defined for $0\le t\le1$. It is strictly convex. To prove this put $\alpha=r/2\in(1/2,1)$, $a=e^{z/2}$, $b=e^{-z/2}$, $z\ge0$. Then $t=1/\cosh z$ and
$$
 \phi(t)=2^{1/\alpha-1}\frac{\cosh(\alpha z)^{1/\alpha}}{\cosh z},
 \qquad
 \phi'(t)=2^{1/\alpha-1}\cosh(\alpha z)^{1/\alpha-1}
                       \frac{\sinh((1-\alpha)z)}{\sinh z}.
$$
For $z>0$ this last expression is positive. Its logarithmic derivative in $z$ is
$$
      (1-\alpha)[\tanh(\alpha z)+\coth((1-\alpha)z)]-\coth z<0.
$$
Indeed the inequality reduces to
$(1-\alpha)\sinh z<\cosh(\alpha z)\sinh((1-\alpha)z)$, or equivalently
$\sinh((2\alpha-1)z)<(2\alpha-1)\sinh z$ by strict convexity of $\sinh$ on the positive half-line. Since $t$ decreases with $z$, $\phi'$ increases strictly with $t$. Continuity includes the endpoints.

## 2. The tangent inequality and equality cases

Assume $p<q$ and set $a=p^{1/r}g_1$, $b=q^{1/r}g_2$, initially for nonnegative values. In $(a,b)$ the left side of (1) has diagonal coefficients
$$
           p^{-\rho}(p+\lambda q),\qquad q^{-\rho}(q+\lambda p)
$$
and cross term $2(pq)^{1-1/r}(1-\lambda)ab$. Equating the two diagonals gives precisely (2), by writing $p=e^{-h}/(2\cosh h)$, $q=e^h/(2\cosh h)$. In particular $0<\lambda_*<1$. After division by $a^2+b^2$ this quadratic form is an affine function of $t$.

At $g_1=g_2=1$ the two sides of (1) agree and have the same first derivatives in both coordinates. Each derivative is twice the probability of its coordinate. The corresponding $t$ is interior and varies with nonzero derivative when varying $g_1$, since $a\ne b$. The affine expression is therefore the tangent to $\phi$ at that point. Section 1 proves (1), including a vanishing entry by continuity. For signed entries replacing both by their absolute values leaves the right side unchanged and can only increase the left, because the coefficient of $ab$ is positive.

In addition to the constants there is equality at the exchanged pair of rescaled coordinates, namely
$$
          (g_1,g_2)=((q/p)^{1/r},(p/q)^{1/r}).
$$
It has positive variance, which proves optimality. By strict convexity and the sign of the cross term, the constants and all multiples of this pair are exactly the equality cases for $p<q$. The zero vector is included.

For $p=q$, take a limit in (1) using (2). The limit of the affine functions is the tangent at $t=1$ by the finite limit of $\phi'(t)$ there. Strict convexity gives equality only for constants. The fair perturbation in [TRANSFER §5](TRANSFER.md) proves optimality.

## 3. Comparison with simple prices

For $u>0$ let $F(u)=\ln(\sinh u/u)$ with $F(0)=0$. Its derivative $F'(u)=\coth u-1/u$ is concave. Indeed $F'''(u)=2\cosh u/\sinh^3 u-2/u^3\le0$ follows from $(\sinh u/u)^3\ge\cosh u$. For the latter inequality the log difference vanishes at zero. The sign of its derivative is the sign of $u(3+2\sinh^2 u)-3\sinh u\cosh u$, which vanishes at zero and has derivative $4\sinh u(u\cosh u-\sinh u)\ge0$.

Now $c_L(h)-A_L=L[F((1+\rho)h)-F((1-\rho)h)]$. By concavity of $F'$ its average over this symmetric interval is at most $F'(h)$, so the difference is at most $2h F'(h)$. Finally $\ln\cosh h-h\coth h+1$ increases from zero with derivative $(h-\tanh h)/\sinh^2 h\ge0$. This proves the upper bounds in (3). For the lower bound use that the derivative of $\ln\sinh u$ is $\coth u$, a convex function on $u>0$. Its average over the same interval is at least $\coth h$. The shrinking interval gives the stated limit. The fair case follows by continuity.

## 4. Consequences for restrictions

Apply the two-component norm triangle inequality in [TRANSFER §4](TRANSFER.md) using (1) in each direction. For any independent family of nondegenerate binary inputs the norm comparison holds at **additive** price $\sum_{i\in U} c_L(h_i)$, where $h_i=\tfrac12|\ln(p_i/(1-p_i))|$. It is optimal among additive prices by testing functions of one bit. No optimality statement about arbitrary prices of multi-element sets follows. Deterministic bits are removed first.

In [TAIL](TAIL.md) the choice
$$
                   B_i=2(h_i\coth h_i-1)
$$
therefore works throughout, and so does the simpler $\ln(1/v_i)$. In particular the bias subtraction in §5 can be taken quadratic near zero bias, since $2(h\coth h-1)=2h^2/3+O(h^4)$. The exact prices (2) can be used inside (7) of TAIL with the corresponding $L$ for each step. For fair inputs all these choices give the same $A_L$, which stays above two. This improvement addresses the bias cost only.
