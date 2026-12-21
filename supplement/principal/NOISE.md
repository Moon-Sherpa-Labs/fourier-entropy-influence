# A noise bound for rare sets near correlation one

Here is a separate written argument using only a scalar induction over pairs of sets. The constants are absolute, with existence shown by taking parameters in order. This lemma needs no Boolean entropy conjecture. All logs are natural.

**Claim.** For some absolute $C<\infty$ and $\delta_0>0$, if $0<\delta\le\delta_0$, $\rho=(1-\delta)/(1+\delta)$ and $X,Y$ are pairs of uniform sign vectors with independent coordinate pairs of correlation $\rho$, then for arbitrary events $A,B$ of positive probabilities $a,b$,
$$
 \Pr(X\in A,Y\in B)
 \le C(ab)^{(1+\delta)/2}
       \frac{\exp(C\delta\sqrt{1+\delta s})}{\sqrt{1+\delta s}},
 \qquad s=-\tfrac12\ln(ab).                                      \tag{1}
$$
The useful range here includes $s$ of order $\delta^{-3}$. In that range the factor after the power is of order $\delta$. At zero probability use zero. The correction in the exponential is retained in this proof. [A stronger version](POWER.md) changes the function used in the induction and gives the sharp fixed-correlation power.

## 1. Function for the induction

Use $\alpha=\delta/(1+\delta)$, $q=(1+\delta)/2$, and $z=\frac12\ln(b/a)$. Fix a large width $L\ge1$ and put
$$
 K_L(z)=(1+z^2/L^2)^{-1},\qquad U(S,z)=\mathbb E K_L(z+G_S),
 \qquad G_S\sim N(0,2S)
$$
with $G_0=0$. Define
$$
 \begin{split}
 V(s,z)&=\exp\left(\lambda\delta^2\int_0^s\frac{du}{\sqrt{1+\alpha u}}\right)
          U(\alpha s,z),\\
 B(a,b)&=(ab)^q V(s,z).
 \end{split}                                                      \tag{2}
$$
In $B(a,b)$ the letter $B$ means the numerical function. Set it to zero if $ab=0$. Choose $L$ first, then a sufficiently large $\lambda\ge1$, and finally a sufficiently small $\delta_0$. Throughout the proof take $\lambda\delta\le1$. From the Gaussian density and $\int K_L=\pi L$, $U(S,z)\le C_L/\sqrt{1+S}$. Since $\delta/2\le\alpha\le\delta$ for $\delta\le1$, (2) is bounded by the right side of (1) with a suitable absolute constant. At $(1,1)$ it equals one.

For $\xi,\eta\in[-1,1]$ put
$$
 A_1=1+\xi e,\quad B_1=1+\eta f,\quad
 w=(\xi+\eta)/2,\quad h=(\xi-\eta)/2 ,
$$
where $e,f$ are a sign pair of correlation $\rho$. Assume $a(1+|\xi|),b(1+|\eta|)\le1$. On positive branches use
$$
 u=-\tfrac12\ln(A_1B_1),\qquad v=\tfrac12\ln(B_1/A_1).
$$
It suffices to show
$$
 F_\delta(w,h):=\mathbb E_\rho (A_1B_1)^q
                   \frac{V(s+u,z+v)}{V(s,z)}\ \le1.                \tag{3}
$$
A zero branch contributes zero. Indeed the two relative changes can represent the two child densities of each event, and the law on the remaining sign pairs is unchanged. Induct from zero dimensions using (3). The two child probabilities of each event average to its parent probability. When a parent probability vanishes so do its children.

## 2. Derivative estimates

We use the estimates below uniformly in $s\ge0,z\in\mathbb R$. In Taylor arguments about $(w,h)=(0,0)$ we also use $V$ in a fixed small interval of **negative** $s$. Here is a precise extension to remove any boundary issue. For $-1\le S<0$ put $U(S,z)=\sum_{j=0}^6 S^j K_L^{(2j)}(z)/j!$. Use (2) unchanged for $-1\le s<0$. These extensions are needed only for Taylor estimates. They do not enter the event bound.

On $S\ge0$, $U_S=U_{zz}$ by Gaussian integration by parts and continuity at zero. Mixed derivatives follow by iteration since all required derivatives are bounded. The extension matches through order six in $S$. For fixed $i,j$ in the needed range $0\le i,j\le 6$,
$$
       |\partial_S^i\partial_z^j U|\le C_{ij} L^{-2i-j}U           \tag{4}
$$
on $S\ge-1$ for sufficiently large $L$. Indeed $|K_L^{(m)}|\le C_m L^{-m} K_L$ by differentiation, and on the short extension the nonconstant terms together are $O(L^{-2})K_L$. Thus $V$ is positive there. For bounded $i+j\le5$ with $i+j>0$, the analogous relative derivative of $V$ is bounded by $C/L$ for $i=0$, and by $C\delta(L^{-2}+\lambda\delta)$ for $i>0$. This follows by differentiating the exponential in (2), using $\alpha\le\delta$, $\lambda\delta\le1$. The constants in these last bounds are independent of $L,\lambda$.

We also need decay for large $S$. With $D_0=1+S$ and $S\ge0$,
$$
 \frac{|U_z|+|U_{zzz}|}{U}\le C_L D_0^{-1/4},\qquad
 \frac{|U_{zz}|+|U_{zzzz}|}{U}\le C_L D_0^{-1/2}.                 \tag{5}
$$
For $S\le1$ use (4). For $S\ge1$ move one or two derivatives to the Gaussian density, leaving $K_L$ or $K_L''$. Its absolute derivative ratios are $|G_S|/(2S)$ and at most $G_S^2/(4S^2)+1/(2S)$. On $|G_S|\le S^{3/4}$ these give (5). Outside, $K_L(z+g)\le 2(1+g^2)K_L(z)$ by the triangle inequality for squares. Also $U\ge c K_L(z)/\sqrt S$ by restricting to $|G_S|\le1$ and applying the same bound in reverse. The Gaussian tail beyond $S^{3/4}$ times any fixed polynomial, divided by this lower bound after canceling $K_L(z)$, decays faster than any inverse power. For example take out $e^{-\sqrt S/8}$ from the Gaussian exponent and integrate the remaining polynomial with $e^{-g^2/(8S)}$.

At the parent put $D_0=1+\alpha s$. From (2),(5) we have
$$
 \begin{split}
 V_s&=\alpha V_{zz}+\lambda\delta^2 D_0^{-1/2}V,\\
 |V_{ss}|/V&\le C_L\delta^2 D_0^{-1/2},\\
 (|V_{sz}|+\delta |V_z|)/V&\le C_L\delta D_0^{-1/4}.
 \end{split}                                                      \tag{6}
$$
These constants do not require a prior choice of $\lambda$. To see this put $c=\lambda\delta^2 D_0^{-1/2}\le\delta D_0^{-1/2}$. The second ratio is bounded by the absolute sum from $\alpha^2 U_{zzzz}/U+2\alpha c U_{zz}/U+c^2+c'$ and $|c'|\le\delta^2 D_0^{-3/2}/2$. The mixed ratio uses $\alpha U_{zzz}/U+cU_z/U$.

## 3. Comparison with the scalar power

Let $G_\delta=\mathbb E_\rho(A_1B_1)^q$ be the expression (3) with the ratio replaced by one. Define $F_0$ using $\rho=1$, $q=1/2$ and **frozen** ratio $V(s,z+v)/V(s,z)$ with the parent parameters of (2). No differentiation in $\delta$ of that parent value is used. Then
$$
 |F_\delta-F_0-(G_\delta-G_0)|\le C\delta(L^{-1}+\lambda\delta). \tag{7}
$$
The same estimate holds for every derivative in $w,h$ of order at most four on $|w|,|h|\le1/8$. We give details to ensure uniformity even near zero child probabilities.

Write $T=\ln(4/(A_1B_1))\ge0$ on a positive branch. Both $|u|,|v|$ are bounded by $T+2$. By §2, the frozen ratio differs from one by at most
$C L^{-1}(T+2)e^{C(T+2)/L}$, and the change from unfreezing it is at most
$$
 C\delta(L^{-2}+\lambda\delta)(T+2)
       e^{C(L^{-1}+\delta)(T+2)} .
$$
The segment between $s$ and $s+u$ is nonnegative for admissible splits. The probability of each sign pair changes by $O(\delta)$, and the power factor changes from the square root by at most $C\delta(T+2)e^{-T/2}$. Each power itself is at most $4e^{-T/2}$. Multiply these bounds, choosing $L$ large and $\delta_0$ small to leave at least $e^{-T/4}$ decay. This proves (7), with zero branches understood by continuity. In the small square the increments and all their derivatives of orders through four are bounded, the possible negative $s+u$ is within the extension, and the power factors and their derivatives change by $O(\delta)$. For the unfrozen difference integrate $V_s(s+\theta u,z+v)u$ in $0\le\theta\le1$. For the frozen difference from one integrate $V_z(s,z+\theta v)v$. Apply the product and chain rules with (4) and its consequences through order five. This proves the derivative assertion.

There is an absolute $c_1>0$ such that
$$
                   F_0\le1-c_1 h^2.                              \tag{8}
$$
Indeed on the two common branches set $r=(A_1+B_1)/2$. Then $\sqrt{A_1B_1}=r/\cosh v$ and $(B_1-A_1)/2=r\tanh v$. For $l=V_z(s,z)/V(s,z)$ we have uniformly in real $v$
$$
 \left|\frac{V(s,z+v)}{V(s,z)\cosh v}
              -\frac1{\cosh v}-l\tanh v\right|
             \le C L^{-1}(1-1/\cosh v).
$$
For $|v|\le1$ expand to first order by (4) and use $v-\sinh v=O(|v|^3)$. Otherwise use the exponential bound on the ratio minus one from $|\partial_z\ln V|\le C/L$ and $\cosh v\ge e^{|v|}/2$. The linear term times $r$ averages to zero. The common-branch mean of $r$ is one, and $r-\sqrt{A_1B_1}=h^2/(r+\sqrt{A_1B_1})\ge h^2/4$ when $r>0$. At a zero $r$ one also has $h=0$. The limiting inequality at a zero factor holds by continuity. Taking $L$ large proves (8).


## 4. Closing the induction

The scalar derivative for equal splits is
$$
 \left.\partial_\delta G_\delta(w,0)\right|_0
  =g(w)=\tfrac12[(1+w)\ln(1+w)+(1-w)\ln(1-w)]
                                +\sqrt{1-w^2}-1.
$$
Indeed common branches have probability $1/(1+\delta)$ in total and opposite branches $\delta/(1+\delta)$. The derivative is strictly negative at every $0<|w|\le1$. For $w>0$ its derivative in $w$ is $\operatorname{atanh}w-w/\sqrt{1-w^2}<0$ by differentiating once more, with the endpoint obtained by continuity. At zero $g(w)=-w^4/24+O(w^6)$. Also $G_0(0,h)=\sqrt{1-h^2}$.

Consequently there is a fixed $0<r_*<1/8$ such that on $|w|,|h|\le r_*$ for large $L$ and sufficiently small $\delta_0$ (with $\lambda\delta_0$ sufficiently small) one has
$$
 \partial_h^2 F_\delta(w,h)\le-c_2,\qquad
 \partial_w^4 F_\delta(w,0)\le-c_2\delta                           \tag{9}
$$
for some absolute $c_2>0$. For the first inequality use continuity for $G_\delta$ and the $O(1/L)$ derivative difference between $F_0$ and $G_0$ in this square, together with (7). For the second use $F_0(w,0)=G_0(w,0)=1$ and $g^{(4)}(0)=-1$. The quotient $(G_\delta-G_0)/\delta$ tends to $\partial_\delta G_\delta|_0$ in four derivatives on the small square by smoothness there. Equation (7) applies also to this comparison after division by $\delta$.

Outside that square, if $|h|\ge h_*>0$ the deficit in (8) absorbs the uniform $O(\delta)$ change in (7) and in the scalar power by decreasing $\delta_0$. For $|w|\ge r_*$ and $|h|\le h_*$ choose $h_*>0$ small enough that $(G_\delta-G_0)/\delta$ is bounded above by a strictly negative constant for small $\delta$. This is possible by compactness and the formula for $g$, since $\partial_\delta G_\delta$ is continuous up to zero factors by $x^q\ln x\to0$ uniformly for $q\ge1/2$ in the present range. Increasing $L$ and decreasing $\lambda\delta_0$ makes (7) absorbable. Take $h_*<r_*$. This proves (3) outside the square.

For the remaining splits compute the coefficients at zero directly. Write $H(w,h)=F_\delta(w,h)$. By simultaneous reversal of the two signs $H(w,h)=H(-w,-h)$. The coefficient of $w^2$ and of $wh$, respectively, is
$$
  \frac{-V_s+\alpha V_{zz}+(1-\alpha)V_{ss}}{2V},
      \qquad \frac{-\delta V_z+V_{sz}}{V}.                         \tag{10}
$$
For verification the power alone has zero $w^2$ and $wh$ coefficients. With $W=(A_1B_1)^q$, the $w^2$ coefficient of $\mathbb E Wu$ is $1/2-q(1+\rho)=-1/2$. For $\mathbb E Wv$ the $wh$ coefficient is $1-2q=-\delta$. The quadratic parts of $\mathbb E Wu^2,\mathbb E Wv^2,\mathbb E Wuv$ are $(1-\alpha)w^2+\alpha h^2$, $\alpha w^2+(1-\alpha)h^2$ and $wh$, respectively. Missing mixed or pure terms vanish by symmetry. These expansions use the logarithms of the **relative probability changes**, including their second-order terms.

From (6),(9),(10), Taylor expansion of the even function $H(w,0)$ gives
$$
 H(w,0)\le1-\tfrac12(\lambda-C_L)\delta^2 D_0^{-1/2}w^2
                     - (c_2/24)\delta w^4.
$$
The first derivative in $h$ at $h=0$ satisfies
$$
 |H_h(w,0)|\le C_L\delta D_0^{-1/4}|w|+C\delta |w|^3.
$$
Indeed it is odd in $w$ with linear coefficient from (10). Its third derivative in $w$ is $O(\delta)$ by (7), since $(F_0)_h(w,0)=0$ by (8) and equality there at $h=0$, and the corresponding derivatives of $G_\delta-G_0$ are $O(\delta)$. By (9) the maximum gain from allowing $h$ is at most $|H_h(w,0)|^2/(2c_2)$, bounded by
$$
            C'_L\delta^2 D_0^{-1/2}w^2+C'\delta^2 w^6.
$$
Choose $\lambda>C_L+2C'_L+1$ and take $\delta_0$ sufficiently small. This gain is covered by the two preceding negative terms. All choices are consistent. The radius and scalar margins come first, then $L$, then $\lambda$, then $\delta_0$. This proves (3) and (1).
