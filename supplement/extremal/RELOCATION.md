# Moving one parity frequency at an exact maximizer

**Written theorem for review.** Fix $n\ge1$. Let $C$ be the largest ratio $H/I$ of a nonconstant Boolean sign on at most $n$ inputs. All logarithms are in bits except $\ln$. No bound independent of $n$ is assumed. We give a necessary condition for a sign attaining $C$, including for parity patterns on a small part of its domain. It bounds their mass when they have little interaction with the remaining Fourier coefficients.

## 1. A variational principle for signs and their derivatives

For a real function on a uniform sign cube use the ordinary expectation-normalized Walsh transform and write
$$
 T(u)=\sum_s\phi(\widehat u(s)),\quad
 \phi(a)=-a^2\log_2 a^2,\quad \phi(0)=0,\qquad
 W(u)=\sum_s |s|\,\widehat u(s)^2,\qquad
 F(u)=T(u)-C W(u).
$$
These are unnormalized in the squared norm of $u$. For a sign $f$, $T(f)=H(f)$ and $W(f)=I(f)$. A maximizing $f$ has $F(f)=0$ and $F(g)\le0$ for every sign $g$ on the same cube, including constants.

Writing $f(x,z)=a(x)+z h(x)$ in any one bit $z$ gives two ternary functions with disjoint supports and $|a|+|h|=1$. In particular $h=D_z f$ is the signed face derivative. Exactly
$$
              F(f)=F(a)+F(h)-C\mathbb E h^2.                 \tag{1}
$$
One can replace $h$ by **any** choice of signs on its support, keeping it zero elsewhere. This preserves Boolean values and the last term. The same holds for $a$. Thus each of $a,h$ maximizes $F$ over all signings of its own support. The statement includes empty supports. More generally take a nonzero direction $d$ on a binary cube and split into $(f(x)\pm f(x+d))/2$. The supports are disjoint, and the frequency supports satisfy $s\cdot d=0,1$ respectively. Each part maximizes the ambient $F$ over signings of its support that retain its respective symmetry or antisymmetry under $d$. An unconstrained signing need not have that symmetry. The single-bit statement uses the remaining coordinates, which absorb the required sign factor.

For the rest of this note $u$ is any ternary function maximizing $F$ on its support. It can be $f$ itself or either part of (1).

## 2. Relocation inequality

Split the variables into $d$ bits $x$ and $b$ bits $y$. For $R\subseteq[d]$ define the partial coefficients
$$
                       u_R(y)=\mathbb E_x u(x,y)\chi_R(x).
$$
Suppose that on a nonempty event $E$ in $y$ the function is $w(y)\chi_R(x)$ for a sign $w$ there. Set $w=0$ off $E$, $\mu=\Pr(E)$, $k=|R|$. The rest of $u$ is completely arbitrary. Write
$$
 u(x,y)=v(x,y)+w(y)\chi_R(x),\qquad v(x,y)=0 \text{ on }E .
$$
Use $J$ for the frequency in $y$ and $v_\gamma$ for the partial coefficients of $v$. Set
$$
 \begin{aligned}
 M_\gamma &=\sum_{J:\widehat w(J)\ne0}\widehat v_\gamma(J)^2,\qquad
 x_\gamma=M_\gamma/\mu,\\
 L_R &=F(v_R+w)-F(v_R)-F(w),\\
 \Delta_\gamma&=T(v_\gamma)+T(w)
           -\tfrac12 T(v_\gamma+w)-\tfrac12 T(v_\gamma-w).
 \end{aligned}
$$
In $L_R$ and $\Delta_\gamma$ the functionals act on $y$ alone. Then for every $\gamma\subseteq[d]$,
$$
 \boxed{\quad C(k-|\gamma|)\mu\ \le\ L_R+\Delta_\gamma .\quad} \tag{2}
$$
**Proof.** Compare $u$ to $v\pm w\chi_\gamma$ with the two signs equally likely. Both replacements are ternary with the same support as $u$. The contribution to energy from the $x$ bits is additive because $v_\gamma w=0$ pointwise, even when $\gamma=R$. For the $y$ bits the original cross term is in $L_R$ and the replacement cross term averages to zero. Entropy splits into separate sums over the partial coefficients. In detail
$$
 \begin{aligned}
 F(u)&=F(v)+F(w)-C k\mu+L_R,\\
 \mathbb E_\pm F(v\pm w\chi_\gamma)&=F(v)+F(w)-C|\gamma|\mu-\Delta_\gamma .
 \end{aligned}
$$
Maximality proves (2). In particular this comparison includes cases where some replacement is a constant. It would not be legitimate to divide by its influence.

## 3. The price of merging at a destination

For $x\ge0$ set
$$
 B(x)=(1+x)\log_2(1+x)-x\log_2 x
               +\frac{2}{\ln2}\min(1,x)
$$
using the continuous value at zero. We have
$$
 0\le\Delta_\gamma/\mu
 \le \min\{4\sqrt{x_\gamma}, B(x_\gamma)\},
 \qquad B(x)\le\log_2(1+x)+3/\ln2 .                            \tag{3}
$$
For each pair of coefficients $a=\widehat v_\gamma(J), c=\widehat w(J)$ put $s=a^2+c^2$, $t=c^2/s$ for $s>0$. Its contribution is exactly
$$
 s\left[h_2(t)+1-h_2\left(\tfrac12+\sqrt{t(1-t)}\right)\right].
$$
This follows by substituting $a\pm c$ into $\phi$. The second part in the brackets is at most $2\min(t,1-t)/\ln2$ by the [two-point estimate](../upper/RELAXATION.md). It is also at most $2\sqrt{t(1-t)}$ by concavity of $h_2$ on $[1/2,1]$. The first part is at most $2\sqrt{t(1-t)}$. For the latter inequality put $z=|1-2t|$. The derivative of $\sqrt{1-z^2}-h_2((1-z)/2)$ on $(0,1)$ has the sign of
$\sqrt{1-z^2}\operatorname{atanh}(z)/z-\ln2$. The first term decreases from one to zero because $\operatorname{atanh}(z)>z$. The difference vanishes at both endpoints so is nonnegative throughout. Summing the square root bounds uses Cauchy-Schwarz. Summing $s h_2(t)$ only where $c\ne0$ uses concavity with total mass $M_\gamma+\mu$. This proves the two estimates. Finally $x\log_2(1+1/x)\le1/\ln2$ for $x>0$.

## 4. A counting consequence

Define $D=C k-L_R/\mu$ and, for real $t$, let
$$
               G(t)=\max\{(t_+)^2/16,\ 2^{t-3/\ln2}-1,\ 0\},
               \qquad t_+=\max(t,0).
$$
The zero weight on missing Fourier coefficients is essential. By (2) and (3),
$$
 \boxed{\quad
 \mu\left[1+\sum_{j=0}^d\binom dj G(D-Cj)\right]
                              \le\mathbb E u^2 .\quad}          \tag{4}
$$
Indeed each destination needs at least $\mu G(D-C|\gamma|)$ of mass in the specified $y$ frequencies. These demands are on disjoint $x$ labels and $\sum_\gamma M_\gamma\le\mathbb E v^2=\mathbb E u^2-\mu$.

If $M_R=0$ then $L_R=0$ because all cross terms vanish. In particular every $\gamma$ with smaller degree than $k$ must be occupied when $C>0$. The destination $\varnothing$ alone gives
$$
             \mu\le (\mathbb E u^2)\,2^{-Ck+3/\ln2} .          \tag{5}
$$
For a subcube $E$ of codimension $r$ this implies $Ck\le r+3/\ln2$ since $|u|\le1$. There is no assumption that the branches on other inputs are identical. If $E$ consists of a single value of $y$, $M_R=0$ means every other slice has zero $R$ coefficient. This hypothesis is stronger than saying no other slice is the pure parity $\chi_R$ up to sign.

When the original mass overlaps, (4) remains valid with its actual $L_R$. The [interference estimate and its counterexample](INTERFERENCE.md) quantify the difference. Neither (4) nor (5) supplies a finite universal bound by itself.
