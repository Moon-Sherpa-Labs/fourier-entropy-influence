# Optimizing a shifted Gaussian threshold

**Result.** Use [DUAL](DUAL.md) and [PROJECTION](PROJECTION.md), in nats. Let $A$ be the unrestricted unit-vector chord supremum and $C$ the Boolean supremum. There is a constant $\kappa$ satisfying
$$
 \begin{split}
 1.2851927207&<\kappa<1.2851927208,\\
 C&\le A\le\kappa C,\qquad
 A_n\le\kappa\max_{f\ {\rm sign\ on}\ n,\ I(f)>0}P_3(f)/I(f)
                       \le\kappa(C_n+3).                         \tag{1}
 \end{split}
$$
In particular a Boolean bound $C$ would imply the matrix criterion of DUAL (5) with $B=\kappa^2 C^2/4$. These are **relative** bounds. The value of $C$ is still unknown here and the global statements allow infinity.

The constant $\kappa$ is exact for the following step of the method. Round by one Gaussian threshold and use just the squared linear Gaussian coefficient as the entropy multiplier. Compare the expected influence edge by edge with chord length. Allow any distribution of the threshold independent of the Gaussian and shared across all vertices. The smallest possible worst edge factor is $\kappa$. This does not prove optimality among all rounding rules, for a field-dependent ratio of full entropies, or for the actual relation between the FEI suprema.

## 1. The two coefficients

Take standard Gaussian $G$ in the output space and the sign
$F_t(x)=2\mathbf1_{\langle G,v_x\rangle>t}-1$. By symmetry take $t\ge0$, and put $\beta=t^2$. By integration along a unit vector,
$$
 \mathbb E[G F_t(x)]=\sqrt{2/\pi}\,e^{-\beta/2}v_x,\qquad
                    \alpha_\beta=(2/\pi)e^{-\beta}.
$$
The scalar lemma (3) of PROJECTION thus gives
$$
      \mathbb E P_3(F_t)\ge
       \alpha_\beta P_{1+\ln(1/\alpha_\beta)}(p)\ge\alpha_\beta H(p).
                                                                    \tag{2}
$$
In particular, a nonzero threshold introduces no uncontrolled empty-label cost. The inequality uses the Walsh coefficient of the whole rounded sign before taking squares.

For two endpoint vectors making angle $\theta$, the disagreement probability is
$$
 d_\beta(\theta)=\frac1\pi\int_0^\theta
                 \exp\!\left(-\frac{\beta}{2\cos^2(s/2)}\right)ds .
$$
Indeed in their plane the direction is uniform and the Gaussian radius has tail $e^{-r^2/2}$. One may add an unused perpendicular dimension if necessary. Conditional on radius $r\ge t$ the two positive arcs have length $2\arccos(t/r)\le\pi$ each. Their symmetric difference has length $2\min(\theta,2\arccos(t/r))$. At smaller radii both are empty. Integrate the tail of this minimum. The value of an integrand at an endpoint is immaterial.

Both $\mathbb E I(F_t)$ and $V(v)$ use the same factor $2/N$ on each undirected edge, with costs $d_\beta(\theta)$ and $\sin(\theta/2)$. Write $u=\tan(\theta/2)$ and
$$
 R_\beta(u)=\frac{d_\beta(\theta)}{\alpha_\beta\sin(\theta/2)}
   =\frac{\sqrt{1+u^2}}{u}\int_0^u
                  \frac{\exp(\beta(1-y^2)/2)}{1+y^2}\,dy.         \tag{3}
$$
Use the endpoint limits, in particular $R_\beta(0)=e^{\beta/2}$. For the unshifted rule the maximum is $\pi/2$. If a given shift gives a uniform upper bound on (3), multiply it by $\alpha_\beta V$, use (2), then cancel $\alpha_\beta$ to get the dimensionwise comparison in (1). Passing to all dimensions uses [BONUS](../variance/BONUS.md) after conversion to nats, which gives $\sup P_3/I=C$ for signs.

## 2. A saddle point

Let $z>0$ be the unique solution of the first equation below. With that $z$ let $u_*>0$ be the unique solution of the second.
$$
   \int_0^1 e^{z(1-s^2)}ds=2,\qquad
   \int_0^1\frac{e^{z(1-s^2)}}{1+u_*^2s^2}\,ds=1 .               \tag{4}
$$
The first integral increases continuously from one to infinity. The second decreases continuously from two to zero as $u_*$ grows. Set
$$
        \beta_*=\frac{2z}{u_*^2},\qquad
        \kappa=\sqrt{1+u_*^2}\exp[-z(1-1/u_*^2)] .
$$
Then for all $\beta\ge0$ and $0\le u\le\infty$,
$$
                 R_{\beta_*}(u)\le
            R_{\beta_*}(u_*)=\kappa\le R_\beta(u_*).              \tag{5}
$$
For the second inequality, write $J$ for the integral in (3). Its derivative in $\beta$ is $J-\frac12\int_0^u e^{\beta(1-y^2)/2}dy$. At $(\beta_*,u_*)$ the two integrals without the factor $1/2$ are $u_* e^{\beta_*/2-z}$ and twice that value, by (4). Thus the derivative vanishes. The second derivative is strictly positive at finite positive $u$ by integrating the square of $(1-y^2)/2$ against the positive integrand. This proves the right inequality and the value at the saddle.

To prove the first inequality write $D_\beta(u)=\sqrt{1+u^2}e^{\beta(1-u^2)/2}$. The ratio (3) is the weighted average of $D_\beta(y)$ over $[0,u]$ with weight $(1+y^2)^{-3/2}$, and
$$
 R'_\beta(u)=\frac{D_\beta(u)-R_\beta(u)}{u(1+u^2)}
$$
where the prime is in $u$. At the stated point $D_{\beta_*}(u_*)=R_{\beta_*}(u_*)$. For $\beta\ge1$ the function $D_\beta$ decreases strictly on the positive axis, so such equality is impossible. For $0<\beta<1$ it increases strictly up to $\sqrt{1/\beta-1}$ and then decreases strictly. A positive equality must lie in the decreasing part. There the sign of $D_\beta-R_\beta$ can change only once, from positive to negative, since at every zero its derivative is strictly negative. This proves maximality on the full closed angle interval.

For a random finite shift, the relevant edge factor is $\mathbb E d_\beta(\theta)/(\mathbb E\alpha_\beta\,\sin(\theta/2))$, a weighted average of (3) with weights proportional to $\alpha_\beta$. At $u_*$ this is at least $\kappa$, with strictness unless $\beta=\beta_*$ almost surely. A single edge realizes this angle. This proves the claimed scope of the minimax assertion.

## 3. Rational certificate for the numerical enclosure

[The checker](shift_certificate.py) uses exact fractions. It encloses (4) by expanding $e^{z(1-s^2)}$ through order 21. The integral multipliers for each term are
$$
 g_j=\int_0^1(1-s^2)^jds,\qquad
 h_j=\int_0^1\frac{(1-s^2)^j}{1+u^2s^2}ds .
$$
Integration by parts and polynomial division give
$$
 g_0=1,\quad g_{j+1}=\frac{2j+2}{2j+3}g_j,\quad
 h_0=\arctan(u)/u,\quad h_{j+1}=h_j+(h_j-g_j)/u^2 .
$$
Use $\arctan u=2(\arctan(1/2)+\arctan(1/3))-\arctan(1/u)$ for $u>0$, by the addition law and the range of the angles. The script only uses $2<u<3$. For each small arctangent the 32-term series ends on a negative term so it gives a lower bound, and adding the next term gives an upper bound. The recursion preserves interval direction for $h_j$ with exact $g_j$. For $0<z<1$ the remaining positive exponential tail is at most $2z^{22}/22!$, also when multiplied inside the integral by a factor at most one.

At the lower and upper endpoints for $z$ the first integral is respectively below and above two. In the second integral the joint lower endpoints for $z,u$ give a value above one and the joint upper endpoints give a value below one. Monotonicity then encloses the true $u_*$ even though the actual $z$ lies between its endpoints. The last exponential in the denominator of $\kappa$ is enclosed by the same positive series at the bounds for $z(1-1/u_*^2)$. All square-root comparisons use positive squares. See [the exact record](shift.txt), including $0.4875681104<\sqrt{\beta_*}<0.4875681105$. These finite evaluations certify numerical constants in the written argument, separately from the [symmetric threshold certificates](../curvature/AUDIT.md).
