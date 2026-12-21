# An edge-flow test for the universal bound

This is a reduction and comparison of constants. The uniform hypothesis in §3 remains unproved. Use the fair cube, natural logarithms, $\chi_S=\prod_{i\in S} x_i$, $\widehat f(S)=\mathbb E f\chi_S$, and $D_i f(x)=(f(x)-f(x^{(i)}))/2$ with $x^{(i)}$ obtained by negating coordinate $i$. Put
$$
 J(g)=\sum_i\mathbb E |D_i g|,\qquad
 C=\sup_{n,f}\frac{H(f)}{I(f)},\qquad H(f)=\sum_S p_S\ln(1/p_S),
 \quad p_S=\widehat f(S)^2 ,
$$
where the supremum uses nonconstant signs. Thus $J(f)=I(f)$ for signs. In [the undirected graph convention](../extremal/NORMALIZATION.md), $J(g)$ equals $2^{-n}$ times the sum of $|g(x)-g(y)|$ over unordered edges. An internal edge has zero cost for signs and each changing edge contributes $2/2^n$. Zero terms in entropy expressions contribute zero.

## 1. Extending the entropy inequality to bounded real functions

For $\|g\|_\infty\le1$ define
$$
        P(g)=\sum_{S\ne\emptyset}\phi(\widehat g(S)),\qquad
        \phi(z)=z^2\ln(e^3/z^2),\quad \phi(0)=0 .
$$
Let $B$ be the best constant in $P(g)\le B J(g)$ on all such real functions. Then
$$
              C\le B\le C+3,\qquad
         B=\sup_{f\text{ nonconstant sign}}\frac{P(f)}{I(f)}.       \tag{1}
$$
Indeed $\phi''(z)=-4\ln|z|$ at $0<|z|\le1$ and $\phi'$ is continuous at zero, proving convexity on the required interval. If $s$ is uniform in $[-1,1]$, set $f_s(x)=1$ for $g(x)\ge s$ and $-1$ otherwise. Then $g=\mathbb E_s f_s$ and $\mathbb E_s I(f_s)=J(g)$ by counting an interval of thresholds on each edge. Jensen proves the equality of suprema, with constants contributing zero on both sides. For a sign, $\eta(p_\emptyset)=p_\emptyset\ln(1/p_\emptyset)\le1-p_\emptyset\le I$ and $P(f)=H(f)-\eta(p_\emptyset)+3(1-p_\emptyset)$. This gives (1). Including the constant frequency in $P$ would fail on constant functions.

## 2. Duality with bounded edge flows

An edge flow consists of real functions $u_i(x)$ with $u_i(x^{(i)})=-u_i(x)$, one for each direction. Its divergence is $\sum_i u_i(x)$ and its capacity is $\max_i\|u_i\|_\infty$, taken as zero in dimension zero. Thus the value at one endpoint is the outward flow and the opposite endpoint sees the negative. For any real $b$, any $\lambda\ge0$ define
$$
 R_\lambda(b)=\min_{u:\ \mathrm{capacity}\le\lambda}
                         \mathbb E\left|b-\sum_i u_i\right| .
$$
For $\mathbb E b=0$,
$$
 \boxed{\displaystyle R_\lambda(b)=
     \max_{\|g\|_\infty\le1}\{\mathbb E bg-\lambda J(g)\}
     =\max_{f\ {\rm sign}}\{\mathbb E bf-\lambda I(f)\}
     =2\max_A\left\{\mathbb E b\mathbf1_A
                          -\frac{\lambda |\partial A|}{2^n}\right\}.} \tag{2}
$$
The first two equalities also hold without centering. The last uses $f=2\mathbf1_A-1$ and includes the empty and full sets. Constants pose no difficulty.

For the first equality let $K$ be the compact convex set of divergences at capacity $\lambda$. Its support function at $g$ equals $\lambda J(g)$ because each edge can be oriented according to its endpoint difference. Hence the maximized expression is at most the distance to $K$ in mean absolute norm. Conversely, for any $0<r<R_\lambda(b)$, the compact convex set consisting of $K$ plus the closed mean absolute ball of radius $r$ omits $b$. Use the vector from its nearest Euclidean point to $b$ as a separating functional, valid by differentiating squared distance on segments from that point. Normalize this functional to have supremum norm one, using expectation as the pairing. The support function of the ball is then $r$. This gives a lower bound $r$ for the maximum. Pass to the limit, or use $g=0$ if the distance is zero. The second equality follows by the threshold identity in §1 applied to the linear term and the edge term. This argument proves existence and does not require an algorithm for constructing the flow.

## 3. A flat Fourier test with fixed tolerated error

Fix $0<\delta<1$. For $t>0$ test all dimensions and all real functions satisfying
$$
          \mathbb E b=0,\qquad \|b\|_2\le1,\qquad
                   \|\widehat b\|_\infty\le e^{-t}.                 \tag{3}
$$
They need not be signs. The following condition is equivalent to a finite universal FEI bound. There exist finite $K,t_0\ge0$ such that for every $t\ge t_0$, $t>0$,
$$
                 R_{K/t}(b)\le\delta
                         \qquad\text{for all $b$ satisfying (3).}   \tag{4}
$$
In fact
$$
 \begin{aligned}
    \text{(4)}\quad &\Longrightarrow\quad C\le 2K/(1-\delta),\\
    C<\infty\quad &\Longrightarrow\quad
      R_{K/t}(b)\le e^{-t/2}+\frac{C}{4K}\quad(K>0,\ t>0).
 \end{aligned}                                                      \tag{5}
$$
Consequently, taking $K$ arbitrarily close to $C/(4\delta)$ from above suffices when $C$ is known.

For necessity take a nonconstant sign $f$ in (2). For $|\widehat f(S)|> e^{-t/2}$ the $\ell^1$ norm of these coefficients is at most $e^{t/2}$ by their squared sum. Their pairing with $b$ is at most $e^{-t/2}$. For the remaining coefficients the squared sum is at most $H(f)/t$. Apply Cauchy–Schwarz and optimize
$\sqrt{C I(f)/t}-K I(f)/t\le C/(4K)$.
Constants have zero pairing. This proves the second line of (5).

For sufficiency, fix any sign of positive influence and entropy $H>0$. Take the product $F_m$ on $m$ disjoint copies. Each Walsh coefficient is the corresponding product. For fixed $0<a<H$, retain in $F_m$ only nonempty labels with
$$
                -\ln(\widehat F_m(S)^2)\ge m(H-a).
$$
Call the projection $b_m$ and take $t=m(H-a)/2$. This is (3). The total retained mass tends to one by the weak law applied to the finite variance random variable $\ln(1/p_S)$ under $p$. Omitting the empty label loses at most $p_\emptyset^m\to0$. Thus $\mathbb E F_m b_m=\|b_m\|_2^2\to1$. By (2), (4) and $I(F_m)=m I(f)$,
$$
             1-o(1)\le\delta+\frac{2K I(f)}{H-a}.
$$
Take the limit and then $a\downarrow0$. At $H=0$ or $I(f)=0$ the desired inequality is immediate. This proves (5). There is no requirement of uniform concentration over all $f$ before choosing $m$.

## 4. Additional restrictions on the tests

For the first line of (5), fix any $0<\epsilon<1$ and $0<\gamma<1$. It suffices to test (4) for $b$ with
$$
 \||b|-1\|_2\le\epsilon,\qquad
 \mathrm{supp}\widehat b\subseteq
 \{S:(1-\gamma)D\le |S|\le(1+\gamma)D\}
$$
for some $D\to\infty$ along the tested sequences. This means that a uniform bound on the limsup for all sequences with $t,D\to\infty$ is enough. Indeed restrict the projection also to this band around $D=mI(f)$ and apply the weak law to degree, losing $o(1)$ in squared mass. Then $\||b_m|-1\|_2\le\|b_m-F_m\|_2=o(1)$. We can even restrict to sequences where the relative width and this distance tend to zero, by allowing degree deviations $m^{2/3}$ and applying Chebyshev. If $t/D$ is already bounded by a fixed $K_0$, (5)'s construction gives $H\le2K_0 I$ upon taking $a\downarrow0$ when the same bound holds for all small $a$. Thus only $t/D$ above a fixed threshold needs new work.

A separate relaxation is possible for $b$'s *in physical space*. In place of (3) one can impose $\|b\|_\infty\le1$ if (4) is available with an added error controlled by the squared mass of coefficients above $e^{-t}$. This follows by using $F_m$ itself. Imposing both a strict supremum-norm bound and an exact coefficient cutoff on the preceding projections is not justified by the $L^2$ estimate. No such simultaneous truncation is used here.
