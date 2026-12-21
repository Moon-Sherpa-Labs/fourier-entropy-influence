# Removing the exponential correction in the rare-event bound

This strengthens [NOISE](NOISE.md). Fix $0<\rho_0<1$. Uniformly over all dimensions, all $\rho_0\le\rho\le1$ and all pairs of events of probabilities $a,b>0$ in the two sign cubes with independent coordinate pairs of correlation $\rho$,
$$
 \boxed{\quad
 \Pr(X\in A,Y\in B)\le C_{\rho_0}(ab)^{1/(1+\rho)}
        \left(1+(1-\rho)\ln(1/\sqrt{ab})\right)^{-\rho/(1+\rho)}.
 \quad}                                                           \tag{1}
$$
Constants may depend on $\rho_0$ only. At zero probability use zero. The proof below uses a different function in the scalar induction. Simply omitting the correction in the earlier one fails.

## 1. A power of the Gaussian convolution

Write $\delta=(1-\rho)/(1+\rho)\in[0,\delta_1]$ with $\delta_1<1$ fixed. For $\delta=0$ the claim follows by Cauchy–Schwarz. Use the parameters $\alpha=\delta/(1+\delta)$, $q=(1+\delta)/2$, and the variables $s,z,w,h,u,v$ from NOISE §§1–3. Keep $U(S,z)$ and its extension there. Set
$$
 \gamma=1-\delta,\qquad D=L^2+\alpha s,\qquad
 V(s,z)=U(\alpha s,z)^\gamma
      \exp\left(\lambda\delta^2\int_0^s (L^2+\alpha t)^{-3/2}dt\right).
                                                                    \tag{2}
$$
Choose a large $\lambda$ and then $L$ sufficiently large, with $L\ge\lambda\ge1$. All unspecified constants in the estimates below can be taken independently of these choices. The exponential is at most $e^{2\lambda\delta^2/(\alpha L)}\le e^4$ on $s\ge0$. Also $U\le C L/\sqrt{L^2+\alpha s}$ by Gaussian integration and $U\le1$. The induction function $(ab)^q V(s,z)$ therefore has the bound in (1), since $\alpha=(1-\rho)/2$ and $\gamma/2=\rho/(1+\rho)$. It is one at $(a,b)=(1,1)$. As before we need only $F_\delta(w,h)\le1$ in NOISE (3) using (2).

At a parent point $s\ge0$ write $Z=V_z/V$. We have the exact equality
$$
 \frac{V_s}{V}=\alpha\frac{V_{zz}}{V}
           +\frac{\delta^2}{1-\delta^2}Z^2+\lambda\delta^2D^{-3/2}. \tag{3}
$$
Indeed $U_S=U_{zz}$, and the additional term has coefficient $\alpha(1-\gamma)/\gamma=\delta^2/(1-\delta^2)$. This specific coefficient will pay for allowing the two relative probability changes to differ.

Here are the derivative bounds for the error terms. For $1\le j\le4$,
$$
       |\partial_z^j U(\alpha s,z)|/U(\alpha s,z)\le C D^{-3j/8}.
$$
To prove this, first scale to $L=1$, $S=\alpha s/L^2$, $z'=z/L$. For $S\le1$ use bounded relative derivatives of $K_1$. For $S\ge1$ put all $j$ derivatives on the Gaussian density. Each term relative to the density is a constant times $g^{j-2l}/S^{j-l}$ for $0\le l\le j/2$, by differentiation. On $|g|\le S^{5/8}$ this is at most $C_j S^{-3j/8}$. Outside this range use the argument for (5) of NOISE, now taking out $e^{-S^{1/4}/8}$. Scaling back contributes $L^{-j}(1+\alpha s/L^2)^{-3j/8}\le D^{-3j/8}$. From (2) and the heat equation it follows that
$$
 \begin{array}{ll}
 |Z|\le C D^{-3/8}, & |V_{zz}|/V\le C D^{-3/4},\\
 |V_s|/V\le C\delta D^{-3/4}, & |V_{sz}|/V\le C\delta D^{-9/8},\\
 |V_{ss}|/V\le C\delta^2 D^{-3/2}.&
 \end{array}                                                       \tag{4}
$$
For clarity, a logarithmic derivative of the extra exponential contributes $c=\lambda\delta^2 D^{-3/2}\le\delta^2 D^{-1}$ and $|c'|\le(3/2)\delta^2 D^{-2}$. Derivatives of the power of $U$ are products of the relative derivatives bounded above, with $\alpha$ for each $s$ derivative and two $z$ derivatives substituted for one $S$ derivative. This gives (4) including constants uniform for $L\ge\lambda$.

## 2. Scalar comparison on the full range of correlations

Use $F_\delta,G_\delta,F_0,G_0$ as in NOISE §3, keeping the same convention of freezing the **current** $V$ in $F_0$. We now have
$$
  |F_\delta-F_0-(G_\delta-G_0)|\le C\delta/L,\qquad
              F_0\le1-c_1 h^2.                                  \tag{5}
$$
The first bound holds with all partial derivatives in $w,h$ through order four on the small square of that note. To verify the hypotheses of its proof, (4) of NOISE for $U$ and (2) here give relative derivatives of $V$ through order five of size $O(1/L)$ for at least one $z$ derivative and no $s$ derivatives, $O(\delta/L^2)$ for at least one $s$ derivative. This holds also on $-1\le s<0$ by the same extension. For admissible branches the ratio bounds in NOISE §3 therefore involve $\exp(C(T+2)/L)$ where $T=\ln(4/(A_1B_1))$ in that proof. A branch changing from $\rho=1$ has probability change $O(\delta)$, and $q\ge1/2$ still supplies $O(e^{-T/2})$. The estimates and the cancellation for $F_0$ give (5) with uniform constants. Also $F_\delta-G_\delta=O(1/L)$ uniformly including small-square derivatives, by the same bounds or by adding the estimate for $F_0-G_0$.

The scalar comparison $G_\delta<1$ holds for $\delta>0$ unless $w=h=0$. Indeed $G_\delta$ is the inner product of $e\mapsto(1+\xi e)^q$ and the one-bit noise transform of $f\mapsto(1+\eta f)^q$. Each input has norm one in exponent $1/q=1+\rho$. Cauchy–Schwarz after assigning half the noise time to each factor gives the result by the $1+\rho$ to $2$ contraction of [TRANSFER §1](TRANSFER.md) with $K=2\mathcal N$ and time $-\frac12\ln\rho$. The differential proof there holds for every $R>1$, here $R=1/\delta$. Strictness for a nonconstant one-bit input follows as well. In the dual $2$ to $(1+\rho)/\rho$ comparison, the entropy step at time zero is strict at every nonconstant input because $\psi(v)<2v$ for $v>0$ by strict decrease of the slope before $1/2$ and symmetry. The norm derivative stays negative on a short initial interval. Equality in the dual comparison starting at the $1+\rho$ end would require the normalized $2$-output to be a constant, impossible by invertibility for $\rho>0$.

Consequently outside any fixed small square around $w=h=0$ one has $F_\delta\le1$ for $L$ sufficiently large. Here and below restrict to $|w\pm h|\le1$ and admissible parent probabilities. For $\delta$ bounded away from zero this follows from compactness of the scalar comparison and $F_\delta-G_\delta=O(1/L)$. Near zero use (5) directly. For $|h|$ separated from zero the $h^2$ deficit pays the $O(\delta)$ difference. For $|w|$ separated from zero and $|h|$ small the quotient $(G_\delta-G_0)/\delta$ is strictly negative uniformly by $g(w)<0$ and continuity as in NOISE §4. These choices cover the exterior with finitely many fixed margins.

## 3. Optimizing over unequal splits in the small square

Write $H=F_\delta$ in this section and $B_0=1-\delta^2\ge1-\delta_1^2>0$. At the origin the scalar derivatives are
$$
          (G_\delta)_{hh}(0,0)=-B_0,\qquad
          (G_\delta)_{wwww}(0,0)=-\delta B_0.
$$
For the second equality the equal-split expression is
$$
 G_\delta(w,0)=\frac{[(1+w)^{1+\delta}+(1-w)^{1+\delta}]/2
                         +\delta(1-w^2)^q}{1+\delta}.
$$
Its fourth-order coefficient is $-\delta B_0/24$. These estimates persist with strict margins $H_{hh}\le-c_2$ on a fixed small square and $H_{wwww}(w,0)\le-c_2\delta$ there. Use (5), $F_0(w,0)=G_0(w,0)=1$ and continuity of the fourth derivative of $(G_\delta-G_0)/\delta$ including at zero. The radius can first be chosen using the scalar derivatives only, then decreased below. Constants below work uniformly on that initial small square once $L$ is large enough.

Formula (10) of NOISE is unchanged. With (3),(4) this gives for some $c_3>0$
$$
 \begin{split}
 H(w,0)&\le1-\frac{\delta^2 Z^2}{2B_0}w^2
     -\tfrac12(\lambda-C)\delta^2D^{-3/2}w^2-c_3\delta w^4,\\
 H_h(w,0)&=(-\delta Z+O(\delta D^{-9/8}))w+O(\delta |w|^3),\\
 H_{hh}(w,h)&=-B_0+O(D^{-3/4}+w^2+h^2).
 \end{split}                                                       \tag{6}
$$
For the second line, use oddness and the third derivative bound $O(\delta)$ by (5) and $(F_0)_h(w,0)=0$. In the last line the value at the origin follows by expanding as in NOISE (10). The correction to $-B_0$ is
$[(1-2\delta)V_s+\alpha V_{ss}+(1-\alpha)V_{zz}]/V$.
The linear terms vanish by simultaneous sign reversal, and the fourth derivatives are uniformly bounded.

It suffices to consider $h$ with $H(w,h)>H(w,0)$. By strict concavity and the second line of (6),
$$
          |h|\le 2|H_h(w,0)|/c_2
                 \le C\delta(D^{-3/8}|w|+|w|^3).
$$
Thus on the segment from zero to $h$ the last line of (6) is at most $-B_0+C(D^{-3/4}+w^2)$. Decrease the square radius and increase $L$ so the error is at most $B_0/2$. Optimizing this quadratic upper estimate gives
$$
 \begin{split}
 H(w,h)-H(w,0)
  &\le \frac{|H_h(w,0)|^2}{2B_0}\big[1+O(D^{-3/4}+w^2)\big]\\
  &\le \frac{\delta^2 Z^2}{2B_0}w^2
       +C\delta^2 D^{-3/2}w^2
       +C\delta^2(D^{-3/8}w^4+w^6).
 \end{split}
$$
Indeed the mixed product of $Z$ and the $D^{-9/8}$ term costs $O(D^{-3/2})$, and $Z^2D^{-3/4}=O(D^{-3/2})$. The leading term cancels exactly. Take the final radius sufficiently small for the $w^6$ error, $\lambda$ sufficiently large for the $D^{-3/2}$ error, and $L\ge\lambda$ sufficiently large for the $D^{-3/8}$ term and all earlier bounds including the exterior. This proves (1). The earlier unpowered function would leave a positive term proportional to $\delta^2Z^2$, whose available bound need not be integrable in $s$.

## 4. Sharpness of the power for fixed correlation

Fix $0<\rho<1$. Use the events $\sqrt d(X-2\sqrt d)\in[0,1]$ from [SHARP §1](SHARP.md) on both sides, first letting dimension tend to infinity at fixed $d$. Their common probabilities are comparable to $e^{-2d}/\sqrt d$. Their joint probability is comparable, with constants depending on $\rho$, to $e^{-4d/(1+\rho)}/d$ by the same Gaussian rectangle calculation with fixed correlation. Choose a sufficiently large finite dimension at each $d$ to preserve these comparisons. The ratio to $(ab)^{1/(1+\rho)}$ is therefore comparable to $d^{-\rho/(1+\rho)}$, with $\ln(1/\sqrt{ab})\sim2d$. This proves the power in (1) cannot be increased at any fixed interior correlation. No assertion of an optimal multiplicative constant is made.
