# Retaining three components of one Gaussian projection

Here is a strengthening of [SHIFT](SHIFT.md) in the original dimension. It includes a mixed fourth moment, with the cross terms before any estimates. Use nats, a unit field $v_x$ on $n$ bits, and $q_j(s)=\|\mathbb E_x\chi_s(x)v_x^{\otimes j}\|^2$. Thus $q_1=p$ and every $q_j$ is a probability. Use $P_b$ of [PROJECTION](PROJECTION.md).

For a single shifted Gaussian sign $F_t$ as in SHIFT take $\beta=t^2\in[.237,.239]$. Set
$$
      c_1=(2/\pi)e^{-\beta},\qquad c_2=c_1\beta/2,\qquad
      c_3=c_1(1-\beta)^2/6.
$$
Then
$$
        \boxed{\quad\mathbb E P_{13/3}(F_t)
                         \ \ge\ \sum_{j=1}^3 c_j P_1(q_j).\quad}    \tag{1}
$$
This requires no independent tensor copies of the input cube. The higher powers can have smaller entropy than the first, as in [the unequal-angle example](../reconciliation/UNEQUAL.md). We never assume entropy monotonicity.

## 1. A weighted scalar bound

Let $|X|\le1$, $\mathbb E Z^2=1$ and $M=\mathbb E Z^4<\infty$ with arbitrary dependence. For $p=(\mathbb E XZ)^2>0$, $a=\mathbb E X^2$ we claim
$$
        \mathbb E X^2(13/3+\ln(1/X^2))
                  \ge p[1+\ln(1/p)+3.3-\ln M].                    \tag{2}
$$
For $p=0$ take zero on the right. To check the constants put $b=10/3$, $f(u)=(b-2\ln u)^{-1}$ for $0<u\le1$, $f(0)=0$. Use its tangent extension $g$ equal to $f$ through $1/2$ and linear thereafter. If $T=b+2\ln2$ then on $[1/2,1]$
$$
                 g(u)=(T-2+4u)/T^2 .
$$
This is an increasing concave majorant of $f$. Indeed $f''$ has sign $4-b+2\ln u$ and changes once after $1/2$ from negative to positive. The tangent dominates through the change, then it suffices to check the other endpoint $g(1)=(T+2)/T^2>1/b$. Moreover
$$
                          1/g(u)+2\ln u\ge3.3 .
$$
On the first interval this quantity is $b$. On the second, differentiation gives critical points $1/2$ and $(T-2)^2/8$, with the minimum at the latter. There the expression is $2T/(T-2)+2\ln((T-2)^2/8)>3.3$, by $4.719<T<4.721$ and $\ln x\ge1-1/x$. The interval for $T$ follows, for instance, by the series for $2\operatorname{atanh}(1/3)$.

By Jensen with density $Z^2$ and Cauchy–Schwarz,
$$
   \mathbb E\frac{Z^2}{b+\ln(1/X^2)}
      \le g(\mathbb E Z^2|X|),\qquad
   1/g(\mathbb E Z^2|X|)\ge3.3+\ln(1/a)-\ln M.
$$
The second inequality uses $\mathbb E Z^2|X|\le\sqrt{Ma}$ and remains valid for a negative right side. Weighted Cauchy–Schwarz as in PROJECTION now gives the lower bound $p[3.3+\ln(1/a)-\ln M]+a$. Since $a/p-\ln(a/p)\ge1$, this proves (2).

## 2. Fourth moments without an independence assumption

Let $P_j^{\rm H}$ be the normalized real Hermite polynomials defined by
$\exp(tz-t^2/2)=\sum_j P_j^{\rm H}(z)t^j/\sqrt{j!}$. In this section only, $P_j^{\rm H}$ denotes a polynomial. Let $Y_j$ be any linear combination of $P_j^{\rm H}(\langle G,u\rangle)$ with finite-dimensional unit vectors $u$, for $j=1,2,3$. Suppose $Y=Y_1+Y_2+Y_3$ has squared norm one. By Gaussian orthogonality $x=\mathbb E Y_1^2$, $y=\mathbb E Y_2^2$, $z=\mathbb E Y_3^2$ sum to one. Then
$$
 \begin{split}
 M=\mathbb E Y^4
  &\le 3x^2+15y^2+93z^2+30xy+42xz+186yz\\
  &\hspace{2em}+\sqrt{6xz}\,(4x+48y+36z).                         \tag{3}
 \end{split}
$$
In particular the order-three pure fourth moment bound used here is 93.

For a proof, write the symmetric coefficient tensor of each $Y_j$ as the same combination of $u^{\otimes j}$. Its squared norm is $\mathbb E Y_j^2$ by the generating function. For any four specified degrees $d_i$, multiply four generating functions and take expectation. The exponential of the sum of the six pair products, with their inner products as weights, gives contractions indexed by six nonnegative integers $m_{ij}$ with incident sums $d_i$. Each coefficient is $\sqrt{\prod_i d_i!}/\prod_{i<j}m_{ij}!$. Every contraction in absolute value is bounded by the product of the four tensor norms. Contract tensors 1 and 2 along their common indices. The norm of the resulting array is at most the product of their norms by Cauchy–Schwarz, including the case of no common index. Do the same on 3 and 4. The remaining expression is a scalar product up to an index permutation. This proves the comparison for arbitrary degree choices and arbitrary signs of coefficients.

Thus the upper bound equals the scalar fourth moment of
$\sqrt{x}Z+\sqrt{y}(Z^2-1)/\sqrt2+\sqrt{z}(Z^3-3Z)/\sqrt6$
at a single standard Gaussian $Z$. Expanding with $\mathbb E Z^{2k}=(2k-1)!!$, odd moments zero, gives (3).

## 3. Paying for the fourth moment

Let $r=(x,y,z)$ and $v=(16/27)y+z$ (a scalar only in this section). We need
$$
                 \ln M\le 3.3+\sum_{j=1}^3 r_j\ln(r_j/c_j).       \tag{4}
$$
First use $\sqrt{6xz}\le5(x+z)/4$ in (3). The polynomial becomes
$$
 \begin{split}
 8x^2+15y^2+138z^2+90xy+92xz+246yz
     &=8+74y+76z-67y^2+80yz+54z^2\\
     &\le 8+76v+54v^2+(29+16v)y-94y^2\\
     &\le 10.5+79v+55v^2
      \le 22.5 e^{(11/5)v}.
 \end{split}
$$
Substitute $z=v-(16/27)y$ for the first inequality. The second uses the maximum $(29+16v)^2/376$ of the quadratic part. For the last, use the cubic Taylor lower bound, with cubic coefficient at least 39 after multiplication by 22.5, and $v^3\ge3v/4-1/4$ by convexity. The difference is at least $2.25-.25v-.55v^2>0$ for $0\le v\le1$.

With $l=(0,(11/5)(16/27),11/5)$ let $Z_c=\sum c_j e^{l_j}$. Then $Z_c<1.2$, since $c_1<.51$, $c_2/c_1<.12$, $c_3/c_1<.098$ and the two nontrivial exponentials are below 3.7 and 9.1. Relative entropy against the probabilities $c_j e^{l_j}/Z_c$ gives
$$
       \sum r_j\ln(r_j/c_j)\ge (11/5)v-\ln Z_c .
$$
Now $22.5 Z_c<27<e^{3.3}$, proving (4). The exact finite bounds for all decimal inequalities here are checked in [the polynomial checker](three_checks.py).

## 4. Transfer and consequences

Fix a nonempty label $s$ and put $X=\widehat F_t(s)$. Let $\gamma_j=\mathbb E[(2\mathbf1_{Z>t}-1)P_j^{\rm H}(Z)]$ for a standard Gaussian $Z$. The expectation against the generating function is $2\Phi_{\rm normal}(u-t)-1$ at parameter $u$, by completing the square. Differentiating at zero gives $\gamma_j^2=c_j$ for $j=1,2,3$. Set
$$
              B_j=\gamma_j\mathbb E_x\chi_s(x)P_j^{\rm H}(\langle G,v_x\rangle).
$$
Gaussian conditional expectation or the same generating function gives
$$
   \mathbb E XB_j=\mathbb E B_j^2=c_j q_j(s)=p_j,\qquad
   \mathbb E B_i B_j=0\quad(i\ne j).
$$
Indeed conditional expectation of the degree-$j$ normalized polynomial in one normal given another of correlation $\rho$ is $\rho^j$ times the same polynomial in the second normal. Averaging the pair relation gives the power kernel $\langle v_x,v_y\rangle^j$.

For $p=\sum p_j>0$, take the predictor $(B_1+B_2+B_3)/\sqrt p$. It has squared norm one and squared correlation with $X$ in the sense of (2) equal to $p$. Use (2) and (4) with $r_j=p_j/p$ to bound the expected contribution at $s$ below by
$$
 p\left[1+\ln(1/p)-\sum_j r_j\ln(r_j/c_j)\right]
           =\sum_{j=1}^3 c_j q_j(s)(1+\ln(1/q_j(s))).
$$
If $p=0$ the right side is zero. Sum over nonempty labels for (1). All cancellations in the rounded Walsh coefficient are retained. Using only the entropy of the expected law would reverse the needed Jensen inequality.

At $\beta=\beta_*$ of SHIFT one has, with $C_n^{(b)}=\max P_b(f)/I(f)$ on nonconstant signs in this dimension,
$$
 \boxed{\quad P_1(q_1)+\tfrac{\beta_*}{2}P_1(q_2)
       +\tfrac{(1-\beta_*)^2}{6}P_1(q_3)
            \le \kappa\, C_n^{(13/3)} V(v) .\quad}                \tag{5}
$$
Indeed the expected influence is at most $c_1\kappa V$. The supremum of $C_n^{(13/3)}$ over all dimensions is $C$ by [BONUS](../variance/BONUS.md), since $13/3<(54\ln2+36\ln(4/3))/11$. Also $P_1(q)\ge H(q)$ for a probability $q$. This further comparison holds without knowing whether $C$ is finite.

For example if all vectors lie in dimension $d\ge1$ then
$$
                     H(q_3)\ge \frac3{d+2}H(q_1).
$$
Indeed tracing two indices of the symmetric tensor $\widehat{v^{\otimes3}}_s$ gives $\widehat v_s$ since every vector has unit norm. The adjoint of this trace on symmetric tensors sends $w$ to the average of the three placements of $w$ times the identity tensor on the other two sites. Its squared norm is $(3d+6)\|w\|^2/9$ by expansion. Thus $q_3(s)\ge3q_1(s)/(d+2)$ for every label. Entropy concavity proves the assertion, with equality of the laws when $d=1$. Consequently (5) improves the factor $\kappa$ in the global chord comparison for fields of output dimension at most $d$ to
$$
                \frac{\kappa}{1+(1-\beta_*)^2/(2(d+2))}.
$$
There is no uniform lower estimate on $H(q_2)$ by a positive multiple of $H(q_1)$, since a sign can have a constant square. The dimension-dependent trace estimate does not give a uniformly smaller factor as $d$ grows. None of these comparisons bounds $C$ absolutely.
