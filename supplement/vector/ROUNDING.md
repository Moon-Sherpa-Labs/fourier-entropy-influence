# Fourier entropy after Gaussian rounding on independent copies

**Main result.** There is a vector version of the Boolean Fourier entropy-influence problem with exactly the same optimal constant, including the possibility of infinity. It has a single spectral law at each odd tensor power of the vectors, with explicit positive weights. A simpler version that uses only the first power has optimal constant within a factor $\pi/2$ of the Boolean one. Neither assertion supplies a finite universal bound. This is a proof draft for review without any priority claim.

## 1. Definitions and statement

Let $v(x)$ be unit vectors in a finite-dimensional real Euclidean space, one for each $x\in\{0,1\}^n$. All input averages are uniform. For a Boolean sign $f$ write $\widehat f(S)=\mathbb E_x f(x)\chi_S(x)$, $p_f(S)=\widehat f(S)^2$, $H(f)=-\sum_S p_f(S)\log_2 p_f(S)$ and $I(f)=\sum_S |S|p_f(S)=\sum_i\Pr[f(x)\ne f(x+e_i)]$. Use $0\log 0=0$ and let $h_2$ denote binary entropy. Use the characters $\chi_S(x)=(-1)^{S\cdot x}$. Let $K(x,y)=\langle v(x),v(y)\rangle$. For integers $l\ge1$ define
$$
 q_l(S)=\left\|\mathbb E_x\chi_S(x) v(x)^{\otimes l}\right\|^2
 =\mathbb E_{x,y}\chi_S(x+y) K(x,y)^l .
$$
Here $x+y$ uses addition modulo two, and the two points in the last expectation are independent. Parseval makes each $q_l$ a probability law. Set
$$
 J(v)=\frac1\pi\sum_{i=1}^n\mathbb E_x\arccos K(x,x+e_i),\qquad
 V(v)=\frac12\sum_i\mathbb E_x\|v(x)-v(x+e_i)\|.
$$
For a scalar sign $v=f$ these two costs equal $I(f)$ and every odd power gives $q_l(S)=\widehat f(S)^2$. In general $J\le V\le(\pi/2)J$ by the bounds on $\sin(\theta/2)$ for $0\le\theta\le\pi$. By Parseval,
$$
 I_l:=\sum_S |S|q_l(S)=\frac12\sum_i\mathbb E_x(1-K(x,x+e_i)^l).
$$
Write
$$
 c_{2j+1}=\frac2\pi\frac{\binom{2j}j}{4^j(2j+1)},\qquad c_{2j}=0.
$$
These are the coefficients of $(2/\pi)\arcsin t$, obtained by integrating the binomial series for $(1-t^2)^{-1/2}$. They sum to one by monotone convergence as $t$ increases to one. Absolute convergence includes both endpoints. In particular $J=\sum_l c_l I_l$. All entropies are in bits.

By connectedness the costs $J,V,I_1$ vanish exactly for constant fields, including the case of dimension zero. The zero-cost cases have zero entropy and are omitted from all ratios. Let $C_*$ be the supremum of $H(f)/I(f)$ over all finite nonconstant signs, the target of the [Friedgut–Kalai problem](https://teorth.github.io/optimizationproblems/constants/71a.html). Then
$$
 \boxed{\displaystyle C_*=\sup_{n,v:J>0}\frac{\sum_{l\ {\rm odd}}c_l H(q_l)}{J(v)}.} \tag{1}
$$
Consequently, writing $C_J$ and $C_V$ for the corresponding suprema of $H(q_1)/J$ and $H(q_1)/V$,
$$
 C_*\le C_V\le C_J\le(\pi/2)C_* . \tag{2}
$$
The last step in (2) keeps only the first term of the positive series in (1). Any upper bound on $C_V$ or $C_J$ would thus be a valid Boolean constant directly.

**Post-audit note.** The [angular comparison](../reconciliation/TRACE.md) gives $C_J\ge(9/8)C_*$ using $\theta=2\pi/3$ and only the first power. The factor comes from $\sin^2(\theta/2)/(\theta/\pi)$. The [common-angle result](../reconciliation/ANGLES.md) gives its precise scope. Equation (1) uses the weighted numerator.

## 2. The asymptotic rounding formula

For $m$ independent input blocks $X=(x_1,\ldots,x_m)$, define the unit tensor $U_X=\bigotimes_{d=1}^m v(x_d)$. Draw a single standard Gaussian vector $G$ in this tensor space. It is shared across all inputs. Define the random Boolean sign
$$
 f_G(X)=\operatorname{sgn}\langle G,U_X\rangle.
$$
Gaussian ties have probability zero. Then
$$
 \boxed{\displaystyle
 \mathbb E_G I(f_G)=mJ(v),\qquad
 \lim_{m\to\infty}\frac{\mathbb E_G H(f_G)}m=\sum_{l\ {\rm odd}}c_l H(q_l).} \tag{3}
$$
The first identity follows because a uniform random hyperplane separates two unit vectors at angle $\theta$ with probability $\theta/\pi$. This follows by projecting its normal to their plane, where the polar angle is uniform. The parallel and antiparallel endpoints are immediate. Changing one input bit affects the inner product in just one tensor factor.

To see why the entropy step requires a proof, put $a_T=\widehat f_G(T)$ for a tuple of labels $T$. The same angle computation and the series above give
$$
 \mathbb E_G a_T^2=\sum_l c_l q_l^{\otimes m}(T).
 \tag{4}
$$
This alone bounds the expected entropy from **above**. The entropy of a mixture can exceed the mean entropy. The proof below controls that gap in units of $m$.

For the upper bound, by concavity and (4), truncate the mixture at an integer $L$, treating the entire remaining tail as one component. The entropy of the mixture is bounded by the entropy of the choice of component plus its mean entropy. The first is at most $\log_2(L+1)$ and the second at most
$$
 m\sum_{l\le L} c_l H(q_l)+mn\sum_{l>L} c_l.
$$
Divide by $m$, let $m$ grow first, then $L$. This proves the upper bound in (3).

## 3. A fourth moment estimate

Use normalized real Hermite polynomials $P_l$ defined by
$$
 e^{tz-t^2/2}=\sum_{l=0}^\infty P_l(z)\frac{t^l}{\sqrt{l!}}.
$$
For jointly Gaussian standard normals $Z,W$ of correlation $r$, multiplying two generating functions and taking expectations gives
$\mathbb E P_l(Z)P_k(W)=\mathbf1_{l=k}r^l$. Conditional expectation of a single generating function gives $\mathbb E[P_l(W)\mid Z]=r^l P_l(Z)$, including $r=\pm1$ by continuity or direct substitution. Write $\beta_l=\mathbb E[\operatorname{sgn}(Z)P_l(Z)]$. Even terms vanish. For $l=2j+1$, the expectation of the generating function times the sign equals $2\Phi(t)-1$ by shifting the standard normal density, where $\Phi$ is its cumulative distribution function. Integrating the power series of $\sqrt{2/\pi}\exp(-t^2/2)$ yields
$$
 \beta_l=\sqrt{2/\pi}\,\frac{(-1)^j\sqrt{(2j+1)!}}{2^j j!(2j+1)},\qquad \beta_l^2=c_l .
$$
We need a dimension-free fourth moment fact for fixed $l$. If $Y=\sum_x b_x P_l(\langle G,u_x\rangle)$ for real coefficients and unit vectors, then
$$
 \mathbb E Y^4\le 9^l(\mathbb E Y^2)^2. \tag{5}
$$
Here is a direct proof. Put $A=\sum_x b_x u_x^{\otimes l}$, so $\mathbb E Y^2=\|A\|^2$. The expectation of the product of four generating functions is
$\exp(\sum_{r<s}t_rt_s\langle u_r,u_s\rangle)$. To take degree $l$ at all four vertices, the multiplicities of the opposite pairs $(12,34),(13,24),(14,23)$ must agree within each pair, with values $a,b,c$ summing to $l$. These equalities follow by adding and subtracting the four degree constraints. After summing with the coefficients of $Y$, the corresponding term is a contraction of four copies of $A$ with multiplier $\binom l{a,b,c}^2$.

For clarity, contracting copies 1 and 2 along $a$ indices first yields the array $D_{ij}=\sum_k A_{ki}A_{kj}$, where $k$ runs over $a$ indices and $i,j$ each run over $l-a$. Symmetry of the tensor permits this order. Its squared norm is at most $\|A\|^4$ by Cauchy-Schwarz in $k$. Copies 3 and 4 give the same array. The remaining $b,c$ connections pair their free indices by a permutation, whose scalar product is bounded in absolute value by $\|D\|^2$. Summing the squared multinomial coefficients costs at most $(3^l)^2$, proving (5).

## 4. Lower bound on the average entropy

Let
$$
 b_{T,l}=\beta_l\,\mathbb E_X\chi_T(X)P_l(\langle G,U_X\rangle).
$$
For fixed $T$, orthogonality, conditional expectation and (5) imply
$$
 \mathbb E_G a_T b_{T,l}=\mathbb E_G b_{T,l}^2=c_l q_l^{\otimes m}(T),\qquad
 \mathbb E_G b_{T,l}b_{T,k}=0\quad(l\ne k),\qquad
 \mathbb E_G b_{T,l}^4\le9^l c_l^2 q_l^{\otimes m}(T)^2.
$$
The first equality uses $\mathbb E[\operatorname{sgn}(Z)P_l(W)]=\beta_l r^l$, so no completeness assertion for a polynomial expansion is needed.

Fix $t\in(0,n)$ and an odd $l$ with $H(q_l)>t$. Put $\delta=(H(q_l)-t)/2$. Let $\mathcal A$ consist of all $T$ with $q_l^{\otimes m}(T)\le 2^{-m(t+\delta)}$. Its probability under that product law tends to one by the weak law of large numbers applied to the sum of the negative log probabilities on the positive support. For each $G$ let $\mathcal B(G)=\{T:a_T^2>2^{-mt}\}$. By Parseval it has at most $2^{mt}$ elements. For the part inside $\mathcal A$,
$$
 \mathbb E_G\sum_{T\in\mathcal B(G)\cap\mathcal A} b_{T,l}^2
 \le\left(2^{mt}\sum_{T\in\mathcal A}\mathbb E_G b_{T,l}^4\right)^{1/2}
 \le 3^l c_l\,2^{-m\delta/2}.
$$
The contribution outside $\mathcal A$ is at most $c_l q_l^{\otimes m}(\mathcal A^c)=o(1)$. This estimate allows the large-coefficient set to depend on the same Gaussian vector.

Take any nonempty finite collection $D$ of such odd powers, put $c=\sum_{l\in D}c_l$ and $b_T=\sum_{l\in D}b_{T,l}$. By the preceding estimate $\mathbb E\sum_{\mathcal B} b_T^2=o(1)$. Also
$\mathbb E\sum_T b_T^2=\mathbb E\sum_T a_T b_T=c$.
Cauchy-Schwarz on the Gaussian and frequency variables together gives
$$
 c-o(1)\le \mathbb E\sum_{T\notin\mathcal B}a_T b_T
 \le\left(c\,\mathbb E\sum_{T\notin\mathcal B}a_T^2\right)^{1/2}.
$$
Thus the liminf of the expected mass at squared magnitude at most $2^{-mt}$ is at least $c$ for any such finite collection, hence at least $\sum_{H(q_l)>t}c_l$.

If there are no qualifying powers the lower bound is zero. Zero coefficients carry zero mass. Integrate this nonnegative mass in $t$ from 0 to $n$. For each $G$ the integral is at most $H(f_G)/m$ by the layer-cake identity, since the full integral extends to infinity. Fatou's lemma yields the lower bound $\sum_l c_l H(q_l)$ and proves (3).

## 5. Consequences and limitations

If a finite Boolean constant $C$ works, apply it to every $f_G$, average, divide by $m$ and use (3) to obtain $\sum_l c_l H(q_l)\le C J(v)$. Conversely one-dimensional sign vectors give the Boolean inequality exactly. This proves (1) and (2) without assuming in advance that $C_*$ is finite.

For every fixed nonconstant vector field and $\epsilon>0$ some finite sign has ratio at least $(\sum_l c_l H(q_l))/J-\epsilon$. Indeed for sufficiently large $m$ the expected difference of its entropy and this target times its influence is positive. Constant signs have zero difference. This argument alone supplies no uniform bound on the required number of copies. See [a subsequent finite-size estimate](FINITE.md).

In particular for a partition of the cube into at least two nonempty parts, written as cells $A_j$, put $v(x)=e_j$ on cell $j$ for an orthonormal family. Every $q_l$ is then $q(S)=\sum_j\widehat{\mathbf1_{A_j}}(S)^2$, and $J$ is half the sum over coordinates of the probabilities of changing cells. Thus the partition ratio $H(q)/J$ is at most $C_*$. Conversely a binary partition arising from a sign $f$ has $q=(\delta_\varnothing+\widehat f^{\,2})/2$ and $J=I(f)/2$. Concavity gives $H(q)\ge H(f)/2$. Therefore **the partition supremum is also exactly $C_*$**.

The weights in (1) matter. One cannot replace $J$ by the quadratic cost $I_1$ in (2) for all unit vectors. On one bit take two unit vectors of inner product $1-2p$. Then $q_1=(1-p,p)$, $I_1=p$ and $h_2(p)/p$ diverges. The angular and chord costs charge order $\sqrt p$ rather than $p$ in this example.
