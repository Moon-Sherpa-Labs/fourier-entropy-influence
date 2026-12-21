# The exact limiting error for bounded edge flows

This calculation sharpens [the dual test](DUAL.md) by identifying its full optimal error profile. The resulting formula uses the unknown optimal FEI constant. It supplies **no proof that this constant is finite**.

Keep the notation of DUAL, including entropy in nats. Let $K\ge0$ be fixed. Define for $t>0$
$$
  P_t(K)=\sup\{R_{K/t}(b): n\ge1,\ \mathbb E b=0,\
                      \|b\|_2\le1,\ \|\widehat b\|_\infty\le e^{-t}\}.
$$
Allow $C=+\infty$ and put $1/C=0$ then. The constant is positive by, for example, a single exceptional vertex in the square. We prove
$$
 \boxed{\displaystyle
 \lim_{t\to\infty}P_t(K)=\max_{0\le x\le1}
                      \big[x-2Kx^2/C\big]
 =\begin{cases}
        1-2K/C,&4K\le C,\\
        C/(8K),&4K>C.
   \end{cases}}                                                     \tag{1}
$$
In particular **any** fixed $K>0$ with a strict asymptotic gap below one proves a finite bound. To see a fixed gap one may restrict to $b$ that are nearly signs and spectrally concentrated by [DUAL §4](DUAL.md). For $4K\le C$ the same value in (1) already occurs on such examples. For the other branch our construction uses nonconstant spatial magnitudes.

## 1. Upper bound

Fix a test $b$ and a sign $f$ in the maximum of DUAL (2), with $\alpha=\mathbb E bf\in[0,1]$. A maximizer must have nonnegative correlation since a constant gives zero. For $0<r<t$ let
$$
       m=\sum_{S:\ |\widehat f(S)|\le e^{-t+r}}
                                     \widehat f(S)^2 .
$$
The complement has sum of absolute coefficients at most $e^{t-r}$. Therefore $\alpha\le\sqrt m+e^{-r}$. On the small coefficients the entropy is at least $2(t-r)m$. If $C<\infty$ this proves
$$
       R_{K/t}(b)\le \alpha-\frac{2K}{C}
                          (1-r/t)(\alpha-e^{-r})_+^2 .
$$
For infinite $C$ use the trivial bound one. At finite $C$ take $r=\sqrt t$ for $t>1$ and use uniform convergence on $[0,1]$. This gives the upper bound in (1).

## 2. Exact flow on a product sign

Fix a nonconstant sign $f$ of influence $I>0$, entropy $H>0$ and let $F_m$ be its product on $m$ independent copies. Define $s_f(x)=\#\{i:f(x)\ne f(x^{(i)})\}$ and $V_s=\operatorname{Var}(s_f)$. For any capacity $\lambda\ge0$,
$$
  (1-\lambda mI)_+
 \le R_\lambda(F_m)\le
          (1-\lambda mI)_++\frac{\sqrt{V_s}}{I\sqrt m}.              \tag{2}
$$
There is no centering requirement here. For the lower bound take $g=F_m$ in DUAL (2) and use nonnegativity of $R$. For the upper bound choose $u_i=\min(\lambda,1/(mI))D_i F_m$. These are admissible and
$$
 \sum_i D_i F_m(x)=F_m(x)\sum_{a=1}^m s_f(x_a).
$$
The sum of sensitivities has mean $mI$ and variance $mV_s$. Replacing it by the mean in the absolute residual costs at most the last term of (2). A pointwise formula for the optimum is unnecessary.

More generally, take a nonempty event $A$ on separate fair bits with probability $x^2$ for $0<x\le1$, and let $B_m=\mathbf1_A F_m/x$. Then
$$
 x(1-\lambda x mI)_+-\lambda I_A
    \le R_\lambda(B_m)
    \le x(1-\lambda x mI)_+ +x\frac{\sqrt{V_s}}{I\sqrt m},           \tag{3}
$$
where $I_A=I(2\mathbf1_A-1)$. For the upper bound use only the product directions, taking the flow from (2) at capacity $\lambda x$ multiplied by $\mathbf1_A/x$. For the lower bound test with the sign equal to $F_m$ on $A$ and one elsewhere. Its correlation is $x$ and its influence at most $x^2mI+I_A$. Also use $R_\lambda\ge0$. This explains the square of the correlation in (1).

## 3. Passing to the required small coefficients

Fix $0<a<H$, and, for every sufficiently large real $t$, take $m=\lceil 2t/(H-a)\rceil$. Let $G_m$ be the projection of $F_m$ onto nonempty labels of squared mass at most $\exp(-m(H-a))$. One may also require degree within $m^{2/3}$ of $mI$. Then $\|G_m-F_m\|_2\to0$ by the finite-variance product argument of DUAL. Put $b=\mathbf1_A G_m/x$. It is centered with norm at most one. The Fourier coefficients of $\mathbf1_A/x$ are bounded in magnitude by $x$, so $\|\widehat b\|_\infty\le e^{-t}$. By the triangle inequality, $|R_\lambda(b)-R_\lambda(B_m)|\le\|b-B_m\|_1=o(1)$. Thus at $\lambda=K/t$, (3) proves
$$
          \liminf_{t\to\infty} P_t(K)\ge
                    x\left(1-\frac{2Kx I}{H-a}\right)_+ .
$$
Here the number of bits defining the event $A$ was fixed before $t\to\infty$. First take $a\downarrow0$, then use signs with $H/I$ approaching $C$, or arbitrarily large if $C$ is infinite. The square roots of positive dyadic probabilities are dense in $[0,1]$ and the profile is continuous in $x$. Maximizing yields (1) by a quadratic calculation. At $x=1$ the event can be the whole space and the projected functions satisfy $\||b|-1\|_2\to0$.

## 4. Consequences and a sharper obstruction

Suppose $K>0$ and $\limsup P_t(K)\le\delta<1$. At $\delta\ge1/2$ the resulting bound is $C\le 2K/(1-\delta)$, and for $0<\delta<1/2$ it improves to $C\le8K\delta$. A zero limiting error at fixed finite $K$ is impossible, since (1) is strictly positive for every finite $K$. In particular even if FEI is true, a proposed flow procedure with error tending to zero **uniformly** on the class in DUAL (3) must fail.

For every fixed $K$ the proof of the lower bound can keep the degree in a band of relative width tending to zero, and the nonzero coefficient magnitudes can also be required to have logarithms in a band of vanishing relative width around $-t$. Indeed project onto $|\ln(1/p_S)-mH|\le m^{2/3}$ and choose $m$ as the smallest sufficiently large integer with $mH-m^{2/3}\ge2t$. Then $m/t\to2/H$, the spectral mass still tends to one, and the fixed event contributes only bounded shifts on its positive support. This establishes (1) even if tests must be so concentrated along the realizing sequences. It does not impose exact homogeneity or exact constancy of coefficient magnitudes.
