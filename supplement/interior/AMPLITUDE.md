# Rounding and the two orders of the amplitude tolerance

Use [ROUNDING](ROUNDING.md). Here the edge tolerance $\rho$ is distinct from the retention cutoff $\epsilon$ in [CUTOFF](CUTOFF.md). We give a positive integral test, including a strict distinction between the two orders of **edge** limits.

Define
$$
  J_f(q)=\sum_i\mathbb E_{-i}\sum_{T\not\ni i}u_T\Gamma_{\rm unif}(a,b),
  \qquad \mathcal X(f)=\frac1Q\int_0^Q [Y_f(q)+J_f(q)]\,dq,
          \quad Q=2/3
$$
with $a,b$ from [BALL](BALL.md), for every real table $|f|\le1$. On signs $q J_f(q)=2\bar P(q)$, and [AVERAGING (4)](AVERAGING.md) gives
$$
  \mathcal X(f)=\bar G(Q)/Q-I(f)/3,\quad
  \mathcal Z(f)\le\mathcal X(f)\le\mathcal Z(f)+2I(f).
$$
The first identity is only being asserted for signs. Let $X_*=\sup_f\mathcal X(f)/I(f)$ over nonconstant fair signs in all finite dimensions. By [PARITY (1)](../curvature/PARITY.md) and [FLOW §2](../splitting/FLOW.md),
$$
   \mathcal X(f)\le B_f(Q),\qquad
   H(f)\le\mathcal X(f)+(1/3+1/5+2\ln(3/2))I(f),\qquad
   X_*\le C\le X_*+1/3+1/5+2\ln(3/2).                             \tag{1}
$$
Here $B_f$ is normalized hard restriction entropy. A universal upper bound on $X_*$ is still missing.

## 1. Transfer of the extra summand

For $r>0$ the function $\Gamma_{\rm unif}(r,1)$ is increasing and its ratio to $r^2$ is decreasing. This follows from [BALL §2](BALL.md) up to 1 and symmetry and homogeneity beyond 1. Thus the derivative of its square root is between zero and $\sqrt{\Gamma_{\rm unif}(r,1)}/r\le\sqrt2$ away from 1. Continuity and even symmetry, homogeneity and interchange of arguments give the Lipschitz constant $\sqrt2$ in either variable. The two sums of squares of $\delta a,\delta b$ together integrate to $D=n\|f-g\|_2^2$ by exterior Parseval with an additional fair bit. Consequently the difference in the square roots of $J_f(q)$ and $J_g(q)$ has absolute value at most $2\sqrt D$, uniformly in $q$, including zero. The same estimate holds for the norm of the difference of the square-root kernels in the representing space. The square-root estimate (1) of ROUNDING therefore holds for $\mathcal X$ with $2\sqrt D$ added on the right, by the triangle inequality on the two components. This extension uses no Boolean rounding identity for $G$.

## 2. Positive edge tolerance

For integers $d\ge2$ put $n=d^2$, $m=\lceil\sqrt d\rceil$. Allow any schedule $p_d$ with
$$
  0\le p_d<1,\qquad p_d\ge e^{-(\ln d)^{3/2}}\ \text{eventually},
                  \qquad d p_d\to0 .
$$
Let $U_d^\mathcal X(\rho)$ maximize $\mathcal X(g)/d$ over the following graph and amplitude test, and define $U_d^\mathcal Z(\rho)$ using $\mathcal Z$ instead.

* Choose a spanning $d$-regular set $A$ of cube edges with complement $B$.
* Use $g$ of mean zero with values in $[-1,1]\cap m^{-1}\mathbb Z$ and unsaturated fraction $\Pr(|g|<1)\le p_d$.
* At every vertex the sum of $|g(x)+g(y)|$ on incident $A$ edges and $|g(x)-g(y)|$ on incident $B$ edges is at most $\rho d$. Require also $|g(x)-g(y)|\le\rho$ on $B$ and $\big||g(x)|-|g(y)|\big|\le\rho$ on all edges.

These are the constraints in [LIMITS §1](../leveled/LIMITS.md) with a possibly larger exceptional allowance. The classes contain the $d$-bit parity example. For **every fixed** $0<\rho<2$ and also for $\rho_d=20m\ln d/d$,
$$
      \lim_d U_d^\mathcal X(\rho)=X_*,\qquad
      \lim_d U_d^\mathcal Z(\rho)=W,                               \tag{2}
$$
where $W$ is from CUTOFF. The same two limits hold with $\rho_d$ in place of $\rho$.

For the upper bounds choose any completion $b$ to a sign. Each changing $B$ edge has an unsaturated endpoint. An unordered changing edge contributes $2/2^n$ to influence, giving $I(b)\le d+2(n-d)p_d$. Apply [ROUNDING (4)](ROUNDING.md) and §1 above. For finite $X_*$ the bound on the normalized root is $\sqrt{X_*(1+2(d-1)p_d)}+o(1)$ uniformly for $0\le\rho<2$ and all feasible $g$. The case $W$ is identical. If either supremum is infinite its upper comparison is automatic.

For each **fixed** finite nonconstant sign $f$, use [TAPER §1](../leveled/TAPER.md). For every sufficiently large $d$ there is a feasible $g_d$ at $\rho_d$ obtained by multiplying a product sign $b_d$ by an amplitude in $[0,1]$ that is one outside the allowed exceptional set. The sign is the product of an independent fair bit and $a_d=\lfloor(d-4m\ln d-1)/I(f)\rfloor$ disjoint copies of $f$, with unused bits. The upper tail for the exceptional set, edge bounds for zero amplitudes and completion to a regular graph are as in TAPER. They are eventually valid separately for each seed. For signs $Y$ adds across disjoint products, and so does $\mathcal X$ by the raw entropy formula, since the label probabilities factor and the corrections are additive. Both prices vanish on the independent fair bit. Thus $\mathcal X(b_d)/d\to\mathcal X(f)/I(f)$, and the same holds for $\mathcal Z$. Transfer to $g_d$ by (4) and §1, take the lower limit in $d$, then the supremum over $f$. The same construction works eventually for every fixed positive $\rho$. This proves (2).

In fact for the signed cutoff $Z^\epsilon$ of CUTOFF, the extension
$$
    \widetilde Z_g^\epsilon=\frac1Q\int_\epsilon^Q Y_g(q)\,dq
                              -(1-\epsilon/Q)Y_g(\epsilon)
$$
has limiting normalized maximum $W$ at the same edge tolerances for **every** sequence $\epsilon_d\to0$ in $[0,Q]$. This includes the sequence identically zero. Indeed $\widetilde Z_g^\epsilon\le\mathcal Z(g)$ uniformly by nonnegativity. For the reverse use the same products $b_d$. On these, $Y_{b_d}(q)/d=(a_d/d)Y_f(q)$ is uniformly bounded in $q$ for the fixed seed. Hence (4) of ROUNDING gives convergence of the normalized values themselves uniformly over $q$ in this comparison. The fixed-seed value $Y_f(\epsilon_d)$ tends to zero. These facts give the desired lower comparison. For a general real table the extension at $\epsilon=0$ subtracts $Y_g(0)$, which can be positive.

## 3. Exact edge relations and strict difference

At $\rho=0$ the magnitude is constant by connectedness and equals one by $p_d<1$. There are exactly $d$ changing edges at every vertex. The cube Laplacian therefore has $g$ as an eigenfunction with eigenvalue $2d$, so the Walsh support is on level $d$. Every hard restriction has degree at most $d$. A sign of degree at most $d$ has coefficients in $2^{1-d}\mathbb Z$ because $(1-g)/2$ has an integer multilinear expansion in bits by successive differences, of degree at most $d$. Substitute each bit by $(1-\chi_i)/2$. Thus entropy of every restriction is at most $2(d-1)\ln2$. By (1) and $Q=2/3$,
$$
             U_d^\mathcal X(0)\le3(1-1/d)\ln2 .
$$
The inputs in the maximum are finite at fixed $d$, so the limit at $\rho\downarrow0$ for that $d$ equals its zero value. In contrast $X_*>3\ln2$ by (1) and $C\ge 6\ln2$. The latter lower bound has the following short proof. In [BONUS (2)](../variance/BONUS.md) in bits use $b=6$. For $1/2\le q<1$ the improvement is nonnegative because $-q\log_2 q\ge 1-q$ by concavity on $[1/2,1]$. Begin with a dictator. Repeatedly use two copies and the indicated larger-class product. The ratio of variance to influence is multiplied at each step by $(1+q)/2$, with the successive larger probabilities under $q\mapsto\max(q^2,1-q^2)$ all in $[1/2,3/4]$. Thus the variance contribution divided by influence tends to zero, while the augmented ratio starts at six and never decreases. Adding the nonnegative empty-label entropy proves the lower bound. The strict numerical comparison follows from $3\ln2>1/3+1/5+2\ln(3/2)$, for example by $\ln2>2/3$ and $\ln(3/2)<1/2$.

Combining with (2) gives
$$
 \boxed{\displaystyle
 \sup_{d\ge2}\lim_{\rho\downarrow0} U_d^\mathcal X(\rho)
    \le3\ln2<X_*=\lim_{\rho\downarrow0}\lim_{d\to\infty}U_d^\mathcal X(\rho)
               =\lim_{\rho\downarrow0}\sup_{d\ge2}U_d^\mathcal X(\rho) .}
$$
For the final equality use the uniform upper tail just proved and discreteness of every fixed finite prefix. For $\mathcal Z$ alone the zero-tolerance upper bound $3\ln2$ still applies but no strict separation from $W$ is inferred here. This amplitude result and [CUTOFF (1)](CUTOFF.md) refer to different parameters. Neither bounds $C$ by a finite number.
