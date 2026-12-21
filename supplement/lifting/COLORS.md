# Simultaneous selections under a change of basis

Suppose a Fourier label is given a random color and each color has its own spatial reference law or its own required information bound. Optimizing one binary color at a time can overfill the same outcome. The following extension of [TRANSFER](TRANSFER.md) gives simultaneous fractions and an exact test of the required hypothesis in the presence of a spare color. The arguments are finite dimensional and use natural logs.

## 1. Statement

Use the same orthonormal basis, input weights $p_y>0$ and real $g$ normalized by $\sum_y p_y g(y)^2=1$. Put $u_j=\widehat g(j)^2$, $w_y=p_y g(y)^2$. Fix $L>0$. For each member $a$ of a finite set of colors choose a positive reference probability law $\pi_{a,y}$, a number $\theta_a\ge0$, and costs $C_{ja}\ge0$. Write $s_a=\theta_a/L$. Assume for **all** real functions $v$ and each color separately that
$$
 \sum_j e^{-C_{ja}/L}\widehat v(j)^2
       \le \left(\sum_y \pi_{a,y}^{s_a/(1+s_a)}
                    (p_y v(y)^2)^{1/(1+s_a)}\right)^{1+s_a}.         \tag{1}
$$
When $\theta_a=0$ the right side is the squared norm, so zero cost is possible. When $\pi_a=p$ and $0<\theta_a<L$, the right side is the squared $2/(1+s_a)$ norm, and on a binary product the prices
$C_{ja}=\theta_a\sum_{i\in j} c_{L/\theta_a}(h_i)$
work by [BIASED](BIASED.md). The formulation (1) also covers larger $s_a$ without assuming a norm property.

For any row probability vectors $A_{ja}$ let $q_a=\sum_j u_j A_{ja}$. Then there exist row probability vectors $B_{ya}$ with $\sum_y w_y B_{ya}=q_a$ for each color and
$$
 \boxed{\displaystyle
 \sum_a\theta_a q_a D\big((w_yB_{ya}/q_a)_y\ \|\ \pi_a\big)
     +L\left[\sum_j u_j H(A_j)-\sum_y w_y H(B_y)\right]
                          \le \sum_{j,a}u_j A_{ja} C_{ja}.}          \tag{2}
$$
Here $H$ is Shannon entropy. Zero-mass colors contribute zero. The same $B$ works for all the terms in this single inequality. No claim is made about a separate inequality for every color with that same choice of $B$.

## 2. Proof

Omit colors of zero mass and spatial rows with $w_y=0$ from the minimization. Minimize the left side over the matrix $X_{ya}=w_yB_{ya}$ of prescribed row and column sums. A minimum exists by compactness and the positive feasible matrix $w_y q_a$ shows that every minimizer is positive. Indeed on moving a fraction $\epsilon$ toward that matrix any zero entry contributes a negative term proportional to $\epsilon\ln(1/\epsilon)$ from its positive coefficient of $X\ln X$. Changes on the finitely many positive entries are $O(\epsilon)$. Strict convexity gives uniqueness there.

Set $D_{ya}=w_y B_{ya}/(q_a\pi_{a,y})$. On the positive rectangle the derivatives of the objective with respect to $X_{ya}$ are
$$
     L\ln B_{ya}+\theta_a\ln D_{ya}+\theta_a+L .
$$
Their alternating sums on every rectangle vanish by perturbing the four corners while preserving margins. Thus the derivative array is a row function plus a column function, also when one of the dimensions is one. Absorb the color constants to get
$$
       B_{ya}=t_a D_{ya}^{-s_a}/Z_y,\qquad
       Z_y=\sum_a t_a D_{ya}^{-s_a},\quad t_a>0 .
$$
For any positive $D_a$ of mean one under $\pi_a$, the right side of (1) is at most $\sum_y p_y v(y)^2 D_{ya}^{-s_a}$ by Hölder, with equality possible in the limit by choosing $D_a$ proportional to $(p_y v(y)^2/\pi_{a,y})^{1/(1+s_a)}$. For $s_a=0$ the two sides agree identically. Hence multiplication by $D_a^{-s_a}$ dominates the operator with diagonal $e^{-C_{ja}/L}$ in the source basis. Multiply by $t_a$ and **sum before taking the operator logarithm**. By [the resolvent proof](TRANSFER.md) applied to these positive sums,
$$
         \sum_y w_y\ln Z_y\ge
             \sum_j u_j\ln\sum_a t_a e^{-C_{ja}/L}.
$$
Take $D_a$ from the minimizer, extending it by zero at spatial rows of zero weight. It has mean one under $\pi_a$. Regularize by $(D_a+\epsilon)/(1+\epsilon)$ and take the limit to justify this use at any zeros. Since $B$ is proportional to $t_a D_{ya}^{-s_a}$, the output-dependent part of the left of (2) equals
$L(\sum_a q_a\ln t_a-\sum_y w_y\ln Z_y)$.
Use the displayed comparison followed by
$$
       \ln\sum_a t_a e^{-C_{ja}/L}
       \ge H(A_j)+\sum_a A_{ja}(\ln t_a-C_{ja}/L).
$$
This proves (2). Zero-weight rows omitted earlier can be filled by any probability vectors.

If a color $0$ with $\theta_0=C_{j0}=0$ is available, (1) is also **necessary** for (2) for all $g,A$. Use just $a,0$, set $A_{ja}=\epsilon\mu_j/u_j$ on positive $u$ for any law $\mu$ supported there, and let $\epsilon$ tend to zero. As in [TRANSFER §5](TRANSFER.md), the result after minimization is
$$
  \inf_\nu [\theta_a D(\nu\|\pi_a)+L D(\nu\|w)]
                       \le \inf_\mu[\mathbb E_\mu C_{ja}+L D(\mu\|u)] .
$$
Normalizing the geometric product on the left gives $-(L+\theta_a)\ln\sum_y\pi_{a,y}^{s_a/(1+s_a)}w_y^{1/(1+s_a)}$. The right is $-L\ln\sum_j u_j e^{-C_{ja}/L}$. This is (1). Thus simultaneous feasibility at the prices of the individual comparisons is exact in this sense.

## 3. Two limitations

* On a fair bit with $w=p$ and two colors of masses $1/2$, let both references be $(3/4,1/4)$ with $\theta_a=1$. When one color is selected at a time with an unpriced complementary flag, its binary minimizer allocates strictly more than half of the first outcome to it. Indeed the derivative of the binary objective at equal fractions along a shift toward that outcome is strictly negative from the reference term, and the entropy derivative is zero. The two separate optimizers together require more than the available weight. The simultaneous optimizer for the two colors is uniform on both rows by symmetry and uniqueness.
* When all the priced colors have the same $\theta$ and reference and there is a spare color, splitting a selected event into these colors gives no automatic new saving. For a fixed union of the priced colors, their relative entropies include the information about which priced color occurred, and the output entropy term favors keeping the color proportions constant within that union. The minimum is attained by these constant proportions by the chain rule. Also any positive $\theta$ with a reference other than $p$ requires a nonzero constant-mode price in (1) when the constant is a basis vector. Test $v=1$ and use strict Hölder. Thus introducing different references does not by itself bypass the sharp fair-bit cost or prove a bound on FEI.
