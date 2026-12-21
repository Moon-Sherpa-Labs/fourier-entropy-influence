# A differential identity for the conditional entropies

Use the notation of [BOUNDARY](BOUNDARY.md) and [CURVATURE](CURVATURE.md), now at **arbitrary** product biases. Work in the relative interior of a product face with fixed coordinates deleted. Assume every coefficient there either is nonzero at the point or vanishes identically on this face. The assumption holds at the attained interior records studied above, and almost everywhere on each face by induction on the number of variables for a nonzero polynomial. In particular support is downward closed. Empty sums are zero.

Write $h(t)=-t\ln t-(1-t)\ln(1-t)$ with the continuous extension. Let
$$
  L_i=(u_i/2)\partial_{ii},\quad L=\sum_i L_i,\quad
  E_i=H(S_i\mid S_{-i}),\quad
  J_i=\sum_{T\not\ni i} p_{T+i}\ln(p_T/p_{T+i}),\quad
  W_i=\mathbb E[\theta_i(1-\theta_i)].
$$
Drop terms with zero prefactor. Here $\theta_i$ conditions on all other label bits. Thus $\mathcal B_i=E_i-J_i=\mathbb E[-\ln(1-\theta_i)]$, $\mathcal B=\sum_i\mathcal B_i$ and $\mathcal D=H(p)-\sum_i E_i$.

## 1. Scalar trace

For every sign with these biases
$$
 \boxed{\begin{aligned}
      L I&=-I, &L_i H(p)&=-J_i-2\pi_i,\\
      (L+1)G&=\mathcal D+\mathcal B-3I .
 \end{aligned}}                                                     \tag{1}
$$
Indeed $\pi_j$ is affine in the other biases separately. For $G$ the calculation of the diagonal in [CURVATURE §2](CURVATURE.md) with $K=0$ gives $L_i G=-3v_i-J_i-v_i\ln u_i$. Subtract $L_i(v_i\ln u_i)=-v_i(1+\ln u_i)+2x_i^2\pi_i$ and use $u_i+x_i^2=1$. Summing the raw identity gives the last equality. If all inputs are fixed, the equations reduce to $0=0$.

## 2. Conditional terms

For each **ordered** pair $i\ne j$ group the signed amplitudes $\sqrt{u_S}b_S$ by the exterior label $T$ on the other inputs. Denote the entries in order $T,T+i,T+j,T+i+j$ by $a,b,c,d$. Set
$$
    m=a^2+b^2,\quad l=c^2+d^2,\quad t=b^2/m,\quad s=d^2/l ,
$$
and omit blocks with $l=0$. Otherwise $m>0$. Define sums over blocks
$$
    \Delta_{ij}=\sum_T l\,{\rm KL}({\rm Ber}(s)\Vert{\rm Ber}(t)),
       \qquad
    A_{ij}=\sum_T\frac{(ad-bc)^2}{m}.
$$
The divergence means $s\ln(s/t)+(1-s)\ln((1-s)/(1-t))$. It is finite here, with zero when $s=t=0$. For a twice differentiable $\psi$ let $V_i^\psi=\mathbb E\psi(\theta_i)$. Then
$$
 L_j V_i^\psi=\sum_T
 \left\{l[\psi(t)+\psi'(t)(s-t)-\psi(s)]
       +2\psi''(t)t(1-t)\frac{(ad-bc)^2}{m}\right\}.              \tag{2}
$$
Only derivatives at $t$ are needed. A block with $s=t=0$ contributes zero even for $\psi=h$.

To see this, write $F(z,w)=(z+w)\psi(w/(z+w))$. Displace $x_j$ by $\epsilon\sqrt{u_j}$. The first two amplitudes become $a+\epsilon c,b+\epsilon d$. The masses of the last two acquire a common multiplier $1-2x_j\epsilon/\sqrt{u_j}-\epsilon^2$. The coefficient of $\epsilon^2$ in the block contribution to $V_i^\psi$ therefore equals
$$
 \nabla F(a^2,b^2)\cdot(c^2,d^2)-F(c^2,d^2)
       +2\,D^2 F(a^2,b^2)[(ac,bd),(ac,bd)] .
$$
For a direction $(v,w)$ this Hessian is $\psi''(t)((1-t)w-tv)^2/m$. This proves (2) by substitution. In particular $L_j E_i=\Delta_{ij}-2A_{ij}$.

For $j=i$, the mass of the pair indexed by $T$ is $u_T(b_T^2+u_i b_{T+i}^2)$, affine in $x_i$ with derivative $2u_T b_{T+i}(b_T-x_i b_{T+i})$. Consequently
$$
    L_i H(S_{-i})=-2P_i,\qquad
    P_i=\sum_{T\not\ni i}p_{T+i}
       \frac{(b_T-x_i b_{T+i})^2}{b_T^2+u_i b_{T+i}^2}.           \tag{3}
$$
This follows by differentiating $-z\ln z$ twice. In general $P_i$ can differ from $W_i$ because the derivative of $u_i$ matters. At $x_i=0$ the two coincide.

It follows exactly, using $\mathcal D=H-\sum E_i$, that
$$
 \boxed{\displaystyle
      L\mathcal D=\sum_{i\ne j}(2A_{ij}-\Delta_{ij})-2\sum_i P_i .} \tag{4}
$$
The order in each KL divergence matters. Squared amplitudes alone do not determine the determinants.

## 3. Signed ratios

Hold $x_i$ fixed. Let $M_i^\Phi=\sum_{T\not\ni i}p_{T+i}\Phi(b_T/b_{T+i})$ on terms with positive prefactor. In the same block write $r=\sqrt{u_i}\,a/b,\ z=\sqrt{u_i}\,c/d$ for $d\ne0$. For $j\ne i$,
$$
 L_j M_i^\Phi=\sum_{T:d\ne0}d^2
 \left[\Phi(r)+\Phi'(r)(z-r)+\tfrac12\Phi''(r)(z-r)^2-\Phi(z)\right]
       +\frac{u_i}2\sum_{T:b\ne0,\ d=0} c^2\Phi''(r).             \tag{5}
$$
The second sum uses just $r$. Indeed expand
$(b+\epsilon d)^2\Phi(\sqrt{u_i}(a+\epsilon c)/(b+\epsilon d))$
to second order and subtract $d^2\Phi(z)$ if $d\ne0$. If $b=0$, downward closure implies $d=0$. For an affine $\Phi$ the expression is zero, as expected from the signed first moment. A quadratic polynomial still has a residual when $d=0$ because we omit terms with zero prefactor.

Taking $\Phi(r)=\ln r^2$ in a block with $d\ne0$ gives
$$
        d^2[2(\lambda-1)-(\lambda-1)^2-\ln\lambda^2],
                        \qquad \lambda=bc/(ad).                  \tag{6}
$$
The scalar expression at $\lambda=1/2$ is $\ln4-5/4>0$, at $2$ it is $1-\ln4<0$ and at $-1$ it is $-8$. This is a local calculation only. Integrating (6) across a coefficient zero without further justification is invalid because the second derivative of $\ln r^2$ is not integrable there. [The integrated identity](AVERAGING.md) will instead use bounded continuous entropy functionals with locally integrable second derivatives.
