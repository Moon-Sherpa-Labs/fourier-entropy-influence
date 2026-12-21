# How much control degree has to cost

Use the notation, positive-part sum and cost $g$ of [JOINT](JOINT.md). Here $k\ge1$. For $0\le t\le1$ let
$$
  \psi(t)=\ln2-h(1/2+\sqrt{t(1-t)}),
       \qquad h(u)=-u\ln u-(1-u)\ln(1-u).
$$
We prove the following sharp statement **up to arbitrary multiplicative slack**. For every $\epsilon>0$ some finite $B_\epsilon$, independent of both dimensions and of the sign, satisfies
$$
 \sum_{S,A}p_{S,A}
 \big[\ln(1/q_A(S))-g(S)-(1+\epsilon)k\psi(|A|/k)\big]_+
                                     \le B_\epsilon I_x.          \tag{1}
$$
Conversely, if a continuous nonnegative $\phi$ can replace $(1+\epsilon)\psi$ with any finite constant on the right, then $\phi(t)\ge\psi(t)$ everywhere. This necessity already holds for data sections that are constants or dictators. In particular the **infimum** coefficient of $|A|$ in such a bound is 2 nats since $\psi(t)\le2\min(t,1-t)$ and $\psi'(0+)=2$. Attainment at coefficient 2 or at the precise curve is not settled here.

## 1. A moment estimate at small positive order

For a polynomial $h_0$ in $k$ signs of degree at most $m\le k/2$, and $0<\delta<1$, choose $q>2$ sufficiently close to 2 depending only on $\delta$. With $\theta=1-2/q$,
$$
     \ln(\|h_0\|_q/\|h_0\|_2)
           \le (\theta/2)(1+\delta) k\psi(m/k)                     \tag{2}
$$
for nonzero $h_0$. For one bit, all real functions of squared norm one have values, up to signs and order, of the form $\sqrt{1-v}\pm\sqrt v$ for their squared nonconstant coefficient $v$. The squared values are $1\pm z$ where $z=2\sqrt{v(1-v)}$. Write
$$
 T(s,z)=\ln\frac{(1+z)^{1+s}+(1-z)^{1+s}}2,\qquad s=q/2-1.
$$
Then $2\ln\|h_0\|_q/\theta=T(s,z)/s$ on one bit. We have $T(0,z)=0$ and $T_s(0,z)=\psi(v)\ge z^2/2$, the last bound by the series of $\operatorname{atanh}$. For $0\le s\le1$ the second derivative is the variance of $\ln(1\pm z)$ with weights proportional to $(1\pm z)^{1+s}$, omitting the zero term. It is at most $C z^2$ for an absolute $C$. For $z\le1/2$ use $|\ln(1\pm z)|\le2z$. For $z\ge1/2$ use the boundedness of $u^{1+s}(\ln u)^2$ on $[0,2]$ uniformly for $0\le s\le1$ and the lower bound one for the sum of the weights. Thus $T(s,z)/s\le(1+\delta)\psi(v)$ uniformly for positive $s$ sufficiently small.

Put $b=m/k$. The function $\psi$ is concave on $[0,1]$, symmetric about $1/2$ and increasing on $[0,1/2]$. To see the concavity, write $z=2\sqrt{t(1-t)}$ for $0<t<1/2$. Its derivative formula is
$$
 \psi'(t)=2\sqrt{1-z^2}\,\operatorname{atanh}(z)/z .
$$
The derivative with respect to $z$ of the right side is
$2(z-\operatorname{atanh}(z))/(z^2\sqrt{1-z^2})\le0$.
The slope decreases from 2 to 0. Reflect about $1/2$.

Let $T_r$ be the one-bit operator multiplying the nonconstant coefficient by $e^{-r}$ and preserving the constant, with $r=(\theta/2)(1+\delta)\psi'(b)\ge0$ using the right derivative at zero. For a normalized output with nonconstant squared coefficient $v$, the corresponding input has norm $\sqrt{1-v+v e^{2r}}\ge e^{r v}$. The one-bit bound and the tangent at $b$ give
$$
     \ln\|T_r\|_{2\to q}
       \le\max_{0\le v\le1} \big\{(\theta/2)(1+\delta)\psi(v)-rv\big\}
       =(\theta/2)(1+\delta)\psi(b)-rb .
$$
The product operator has norm at most the product of the norms. For two factors apply the first bound pointwise in the second output variable, exchange the outer $L^q$ and inner $L^2$ by Minkowski with exponent $q/2$, then apply the second bound pointwise in the first input variable. Iterate. The inverse product on degree at most $m$ increases the $L^2$ norm by at most $e^{rm}$ by Parseval. The two terms involving $rbk$ cancel, proving (2).

## 2. Transfer of the positive part

Use $0<\delta<\min(\epsilon,1)$ and the parameter $\theta$ of §1. For a fixed nonempty $S$ with $p_S>0$ take $r(y)=b_S(y)/\sqrt{p_S}$ as in JOINT and put $D=\ln r(y)^2$. For $t>0$ let $P_t$ project onto the frequencies with $(1+\epsilon)k\psi(a/k)<t$. These degrees are in two end intervals. Split the subspace at $k/2$. Multiplying the high part by full parity reverses degree and preserves all input norms. Apply (2) to each part, then add their norms by the triangle inequality and Cauchy–Schwarz. This gives
$$
 \|u\|_q\le\sqrt2\exp\!\left(\frac{\theta(1+\delta)t}{2(1+\epsilon)}\right)\|u\|_2
                 \quad(P_t u=u).
$$
The estimate includes an empty part and possible equality of a degree to $k/2$, assigned once. By Hölder and $\Pr(D>t)\le e^{-t}$, for
$\gamma=\theta(\epsilon-\delta)/[2(1+\epsilon)]>0$,
$$
            \|P_t(r\mathbf1_{D>t})\|_2\le\sqrt2 e^{-\gamma t}.
$$
Use exactly the norm comparison and integration in [JOINT §1](JOINT.md). This gives (1) with $B_\epsilon=20+1+1/e+2\sqrt2/\gamma$. It is also valid with any fixed cost $g$ on the nonempty data labels at the price of replacing $20 I_x$ by the expected section loss. No positivity of individual Fourier cross terms is used.

## 3. Necessity from a family of Boolean signs

Fix $0<\rho<1/2$, take $j=\lfloor\rho k\rfloor$, and use the weight-$j$ sphere on $k$ controls. Its probability is $b=2^{-k}\binom kj$. Put
$$
             n=\lfloor 1/(k^2 b)\rfloor,\qquad
             c=\ln2-h(\rho)>0 .
$$
We have $(\ln n)/k\to c$ by the binomial bound
$e^{k h(j/k)}/(k+1)\le\binom kj\le e^{k h(j/k)}$, obtained by evaluating a binomial law of parameter $j/k$ at its mode. Work only at sufficiently large $k$ so $n\ge1$.

Translate this sphere by $n$ control words, forming $B_i$. Make them disjoint by giving each control input to the first set that contains it, with new cells $C_i$. There is a choice with
$$
      \sum_i \Pr(B_i\setminus C_i)\le\binom n2 b^2 .
$$
Indeed each loss is bounded by the sum of the earlier intersections and independent uniform translations give expected intersection $b^2$ for a pair. Fix such a choice. Define a Boolean sign by
$$
 F(y,x)=
   \begin{cases}
       x_i,&y\in C_i,\\
       1,&y\notin\bigcup_i C_i .
   \end{cases}
$$
Then $V=I_x=\sum_i\Pr(C_i)\sim nb\sim k^{-2}$. Each nonempty data frequency is a singleton, so $g=0$ there. Its joint weights are $p_{\{i\},A}=\widehat{\mathbf1}_{C_i}(A)^2$. Their sum over $i,A$ is $V$.

The reference squared weights $\widehat{\mathbf1}_{B_i}(A)^2$ coincide for all $i$ at any given $A$ since translation changes only signs. After dividing respectively by $V$ and $nb$, the actual and reference laws on $(i,A)$ have total variation tending to zero. In fact the squared distance between the unnormalized amplitude arrays is at most $\binom n2b^2=o(nb)$ by Parseval. Normalization therefore gives unit vectors of distance $o(1)$ and their squared entries have $L^1$ distance at most twice this by Cauchy–Schwarz.

Under the actual law restricted and normalized to nonempty data labels,
$$
                \frac1k\ln(1/q_A(\{i\}))\ \ge\ c-o(1)
                     \quad\text{in probability}.                  \tag{3}
$$
Precisely, for every $\xi>0$ the probability of falling below $c-\xi$ tends to zero. For each $A$ there are at most $e^{k(c-\xi)}$ such indices, since the $q_A$ sum to one. Rows of zero actual mass may be assigned any probability law. Under the reference law the conditional index is uniform on $n$ choices, so this probability tends to zero there. Total variation transfers the estimate. The possible empty data outcome can only decrease the conditional weights assigned to the singletons.

Under the reference law,
$$
   |A|/k\quad\Longrightarrow\quad
                  1/2-\sqrt{\rho(1-\rho)}\cos U,\qquad
         U\text{ uniform on }[0,\pi].                              \tag{4}
$$
For a proof, let $P$ flip one control bit chosen uniformly. Its eigenvalue is $1-2|A|/k$. The moments of this eigenvalue under the reference law are the diagonal entries of powers of $P$ at weight $j$ in the orthonormal basis of normalized sphere indicators. This follows by Parseval and translation invariance. As in [the symmetric walk](../radial/WALK.md), the only nonzero entries link consecutive weights $s,s+1$ and equal $\sqrt{(s+1)(k-s)}/k$. Along any fixed-length returning path from $j$ these converge to $\sqrt{\rho(1-\rho)}$. Odd moments vanish and moment $2m$ tends to $\binom{2m}m[\rho(1-\rho)]^m$. These are the moments of $2\sqrt{\rho(1-\rho)}\cos U$ by expansion of $(e^{iU}+e^{-iU})^{2m}$. Polynomial approximation on the compact interval gives convergence for continuous tests and hence (4). Total variation gives the same limit for the actual nonempty law.

If $\phi$ is strictly less than $c$ anywhere on the closed interval
$$
   [1/2-\sqrt{\rho(1-\rho)},\ 1/2+\sqrt{\rho(1-\rho)}],
$$
continuity gives a subinterval of positive limiting probability on which $\phi<c-2\xi$ for some $\xi>0$. Equations (3) and (4) then give a loss at least a positive constant times $kV$ on the left of (1) with $\phi$ in place of $(1+\epsilon)\psi$. This contradicts any fixed multiple of $I_x=V$. At each endpoint $t$ of the displayed interval, $\sqrt{t(1-t)}=1/2-\rho$, hence $c=\psi(t)$. Varying $\rho$ and using continuity supplies the claimed necessity on the entire unit interval.

## 4. Why these are not Boolean counterexamples to FEI

There are no adjacent points within a cell, since a translated sphere has fixed parity. For a step in a control direction from a cell the data sign changes with probability $1/2$ over $x$, including a step to another cell. Thus $I_y\ge kV/2$. The nonempty-data spectrum has at most $n2^k$ choices. The empty-data section in the input variables is the complement indicator of the union, with constant Fourier mass $(1-V)^2$. Thus the full nonconstant mass is $2V-V^2$, and
$$
        H(F)\le h(2V-V^2)+(2V-V^2)\ln((n+1)2^k)=O(kV).
$$
Consequently the full ratio stays bounded. What is forced is the control charge when the allowed remainder uses **only** the data influence. In particular a row estimate that discarded that charge, even with all data sections individually of entropy zero, would fail.
