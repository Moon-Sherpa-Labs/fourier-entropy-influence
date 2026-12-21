# Transferring a selected part of a squared coefficient law

**Written theorem for review.** This argument gives a choice of child fractions in a change of orthonormal basis. It applies at once to a whole block of exterior coordinates. The only inputs are a norm inequality and the elementary order property of the matrix logarithm proved below. No claim about FEI is required. Logs in this directory are natural.

## 1. The finite-dimensional statement

Use a finite probability space with probabilities $p_y>0$, an orthonormal basis $(e_j)$ of real functions for its weighted inner product, and numbers $c_j\ge0$, $L>1$. Set $r=2L/(L+1)$. Suppose **for every real function** $g$ on the space,
$$
            \sum_j e^{-c_j/L}\widehat g(j)^2
                              \le\|g\|_r^2 .                         \tag{1}
$$
Fix any real $g$ of squared norm one. Write $u_j=\widehat g(j)^2$ for its spectral law and $w_y=p_y g(y)^2$ for its spatial law. Given any fractions $0\le a_j\le1$ let $q=\sum_j u_j a_j$. There exist fractions $0\le b_y\le1$ with $\sum_y w_y b_y=q$ and
$$
 \boxed{\displaystyle
 q D\big((w_y b_y/q)_y\ \|\ p\big)
   +L\left[\sum_j u_j h(a_j)-\sum_y w_y h(b_y)\right]
                           \le\sum_j u_j a_j c_j .}                  \tag{2}
$$
Here $h(t)=-t\ln t-(1-t)\ln(1-t)$ is binary entropy, $D$ is relative entropy and $0\ln0=0$. At $q=0$ the first term is zero. The bracket is the change of mutual information with a binary selection flag, measured after the basis change minus before. It can be negative. The bound charges the cost $c_j$ only to the selected source masses. It preserves the actual output law $w$ and never assigns more selected mass to an outcome than $w_y$.

## 2. The operator comparison

For any positive $A_y$ of mean one under $p$, Hölder with exponents $2/r$ and $2/(2-r)$ gives
$$
              \|g\|_r^2\le\sum_y p_y g(y)^2 A_y^{-1/L}.
$$
This holds for arbitrary $g$ by inserting $A_y^{-r/(2L)}A_y^{r/(2L)}$ in the $r$-th moment, using $r/[L(2-r)]=1$. Hence the multiplication operator by $A^{-1/L}$ dominates the operator with diagonal $e^{-c_j/L}$ in the $e_j$ basis, in positive semidefinite order. For $t>0$ add the identity to $t$ times each operator and apply the matrix logarithm. This preserves the order. Indeed for $P\ge Q>0$, the identity
$$
 \langle v,P^{-1}v\rangle=\sup_x(2\langle v,x\rangle-\langle x,Px\rangle)
$$
gives $P^{-1}\le Q^{-1}$. Integrating the resolvent identity
$\ln P=\int_0^\infty[(1+s)^{-1}\mathrm{Id}-(P+s\mathrm{Id})^{-1}]\,ds$
then proves the assertion by diagonalization. Taking the quadratic form on our normalized $g$ gives
$$
             \sum_y w_y\ln(1+tA_y^{-1/L})
                    \ge\sum_j u_j\ln(1+t e^{-c_j/L}).                \tag{3}
$$
The comparison is between operators **before** taking the quadratic form. A scalar Jensen inequality on the single function $g$ would not justify this step.

## 3. A choice of fractions using one scalar equation

First let $0<q<1$. For $w_y>0$ choose $b_y$ to solve
$$
         \frac{b_y^{\,1+1/L}}{1-b_y}
                        = t\left(\frac{q p_y}{w_y}\right)^{1/L}.   \tag{4}
$$
There is a unique solution in $(0,1)$ for each $t>0$ by strict monotonicity. Its weighted sum increases continuously from zero to one, so precisely one $t$ makes the sum $q$. At $w_y=0$ set $b_y=0$. Take $A_y=w_y b_y/(q p_y)$. This has mean one and is positive on the support of $w$. At zeros use $(A+\epsilon)/(1+\epsilon)$ in (3) first and pass to the limit, dropping zero weights.

Equation (4) says $b_y/(1-b_y)=tA_y^{-1/L}$. Thus
$$
 \begin{aligned}
 q D\big((w b/q)\|p\big)-L\sum_y w_y h(b_y)
 &= L\left[q\ln t-\sum_y w_y\ln(1+tA_y^{-1/L})\right]\\
 &\le L\left[q\ln t-\sum_j u_j\ln(1+t e^{-c_j/L})\right]\\
 &\le \sum_j u_j\big[a_j c_j-L h(a_j)\big].
 \end{aligned}
$$
The last step uses $\ln(1+v)\ge a\ln v+h(a)$ for $0\le a\le1$ by binary relative entropy. This proves (2). At $q=0$ choose $b=0$. At $q=1$ choose $b=1$ on the support. One can take $a_j$ constant tending to one and use continuity since $\sum w_y b_y\to1$ forces each positive-weight fraction to tend to one.

These are also the minimizing fractions on the left of (2) for fixed $q$. Indeed the only part depending on $b$ is
$\sum w_y[b_y\ln(w_y b_y/(q p_y))-L h(b_y)]$. At (4) the derivative per unit weight is the common value $1+L\ln t$, and strict convexity gives the claim.

## 4. Concrete prices for arbitrary biases

On independent binary inputs with means $x_i\in(-1,1)$ use the orthonormal products of $\xi_i=(X_i-x_i)/\sqrt{v_i}$, where $v_i=1-x_i^2$. Write $A_L=L\ln((L+1)/(L-1))$. The initial derivation of the following price failed. A [separate convexity proof](BIASED.md) now establishes this price and determines the optimum
$$
             c_U=\sum_{i\in U}\big[A_L+\ln(1/v_i)\big].
                        \tag{5}
$$
We prove (6) below, which agrees with (5) on fair inputs. In particular $A_L=2+O(L^{-2})$ as $L\to\infty$.

For a proof let $1<r<2$. For functions $a,b$ on a finite space, the second derivative of $F(t)=\|a+tb\|_r^2$ is at least $2(r-1)\|b\|_r^2$. To verify it let $z=a+tb$, $m=\mathbb E|z|^r$. Away from zero crossings the derivative calculation gives a nonnegative term from differentiating $m^{2/r-1}$ and the term
$2(r-1)m^{(2-r)/r}\mathbb E|z|^{r-2} b^2$.
Hölder on $|b|^r=(|z|^{r-2} b^2)^{r/2}|z|^{r(2-r)/2}$ proves the assertion. Ignore identically zero entries. The function is continuously differentiable across isolated crossings, and a crossing of the whole vector gives a scalar quadratic. Thus integration on the finitely many intervals gives the same lower bound with the linear Taylor term.

For constants $a,b$ apply this fact to $a+t b\xi_i$. The linear term at zero vanishes by centering. Also $\|\xi_i\|_1=\sqrt{v_i}$ and $\|\xi_i\|_2=1$. The failed step in a proposed proof of (5) was the inequality
$$
             \|\xi_i\|_r^2\ \ge\ v_i^{(2-r)/r}.
$$
For clarity, interpolation of the first and second norms by itself gives the **opposite** inequality. Indeed $|\xi_i|$ takes two distinct positive values for a nonzero bias, so the interpolation inequality is then strict by the strict case of Hölder. Instead, use $|\xi_i|\le 2/\sqrt{v_i}$ and $\mathbb E|\xi_i|^2=1$. This gives
$$
             \|\xi_i\|_r^2\ge (v_i/4)^{(2-r)/r}.
$$
Thus the valid general price obtained from this argument is
$$
 \boxed{\displaystyle c_U=\sum_{i\in U}\left[A_L+
           \ln\left(\frac{(1+|x_i|)^2}{v_i}\right)\right].}         \tag{6}
$$
Indeed $|\xi_i|\le(1+|x_i|)/\sqrt{v_i}$ is the exact bound, and $(2-r)/r=1/L$, $r-1=(L-1)/(L+1)$. Formula (5) does not follow from this interpolation. We use (6) in the original proof of [the tail estimate](TAIL.md). On fair bits (5) and (6) agree.

Finally tensorize the scalar inequality. Write $g=a+\xi_i b$ with functions on the remaining variables. Induction on those variables and the triangle inequality for $\ell_{2/r}$ applied to the pair of functions $|a|^r$ and $[(r-1)\|\xi_i\|_r^2]^{r/2}|b|^r$ give
$$
      \|g\|_r^2\ge \|a\|_r^2+(r-1)\|\xi_i\|_r^2\|b\|_r^2 .
$$
The initial case is a constant. This proves (1) for (6). For nonuniform bits a valid refinement of (6) uses the exact value $-L\ln\|\xi_i\|_r^2$ in place of the log odds.


## 5. The converse and the optimal scalar price

In fact, if (2) holds for all normalized $g$ and all selections with fixed $p$, basis, $L$ and prices, then (1) holds for all $g$. To prove this take any probability $\mu$ supported on the positive entries of $u$, and put $a_j=q\mu_j/u_j$ for $q>0$ sufficiently small. Write $\nu_y=w_y b_y/q$ for the output selected law. Uniformly over $\nu$ on the support of $w$, the expansion $h(t)=t\ln(1/t)+t+O(t^2)$ gives
$$
 \sum_j u_j h(a_j)=q[\ln(1/q)+1-D(\mu\|u)]+O(q^2),\quad
 \sum_y w_y h(b_y)=q[\ln(1/q)+1-D(\nu\|w)]+O(q^2).
$$
The positive probabilities have a minimum for this fixed $g$, which is all the uniformity needed. Divide (2) by $q$, minimize its output expression over all $\nu$ and let $q$ decrease to zero. Then minimize over $\mu$. The result is
$$
 \inf_\nu[D(\nu\|p)+L D(\nu\|w)]
          \le\inf_\mu[\mathbb E_\mu c+L D(\mu\|u)] .
$$
Normalizing the geometric products on the left and the exponential weights on the right gives
$$
 -(1+L)\ln\sum_y p_y^{1/(1+L)}w_y^{L/(1+L)}
             \le -L\ln\sum_j u_j e^{-c_j/L}.
$$
This is precisely (1). The implication is homogeneous and includes $g=0$.

For a single fair bit with empty price zero, (1) forces $e^{-c_1/L}\le r-1$ by taking $g=1+\epsilon X$ and expanding the right side as $1+(r-1)\epsilon^2+o(\epsilon^2)$. Thus $c_1\ge A_L$ and (6) is sharp in this setting. At finite $L>1$ we have $A_L>2$ by the logarithm series. Merely improving the binary choice of fractions in (2) cannot make this price tend to zero as $L$ grows. This is a limitation of a uniform norm comparison. It does not claim equality for the paired coefficients of any fixed sign.
