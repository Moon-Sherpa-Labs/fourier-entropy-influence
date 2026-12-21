# A sharp asymptotic and an obstruction to derivative induction

This note concerns **unbounded integer-valued functions** on the fair cube, using the expectation-normalized Walsh transform. All logs are natural. Let $p_S=\widehat z(S)^2$, $d=|S|$,
$$
 W=\sum d p_S,\qquad
 T=\sum_S\eta(p_S),\qquad T_+=\sum_{d>0}\eta(p_S),\qquad
                  \eta(s)=-s\ln s,\quad\eta(0)=0.
$$
The subscript on $T_+$ denotes nonempty labels. There is no normalization of $p$ to unit mass. If $\mu=\mathbb E z^2>0$, then $T=\mu H(p/\mu)-\mu\ln\mu$. For $z$ a sign this is the original entropy and $W=I$. Consider all nonconstant integer tables of dimension $n$, with unrestricted range. We obtain
$$
 \boxed{\displaystyle
          \sup_z\frac{T(z)}{W(z)}
       =\ln n-\ln\ln n+2+o(1),\qquad
          \sup_z\frac{T_+(z)}{W(z)}
       =\ln n-\ln\ln n+2+o(1).}                                   \tag{1}
$$
Even nonnegative integer tables give the same asymptotic. This disproves the proposed extension of FEI to all integer tables with these costs. It leaves the original sign inequality undecided. Every sign has $|z|=1$ whereas the lower construction uses growing height, nonconstant magnitudes and small total squared mass.

## 1. Two elementary estimates

Let $a$ be the mean of an integer table, and $k$ a nearest integer to $a$. The mean square of $z-k$ is at most $2W$ since $(a-k)^2\le\mathbb E(z-a)^2\le W$ by pointwise integrality and Parseval. Also
$$
                       \eta(a^2)\le 2\operatorname{Var}z\le2W.                            \tag{2}
$$
For $|a|\ge1$ the left side is nonpositive. Otherwise $\operatorname{Var} z\ge|a|(1-|a|)$ by $z^2\ge |z|$, and $-2a^2\ln|a|\le 2|a|(1-|a|)$ by $\ln x\le x-1$.

For a subcollection of nonempty labels of mass $b>0$ and energy $w$, use the probability distribution on that subcollection proportional to $p_S$. Its mean degree is $w/b$. Subadditivity, concavity of binary entropy, and $h(t)\le t\ln(e/t)$ give
$$
                \sum_{\rm subcollection}\eta(p_S)
                  \le w\ln(en b/w)-b\ln b.                         \tag{3}
$$
Empty subcollections contribute zero. This proof permits $b>1$.

## 2. Select the expensive labels and truncate the inputs

Fix $0<\epsilon<1/8$, $L=\ln n$. All estimates below are for sufficiently large $n$ at fixed $\epsilon$. Put
$$
 \Gamma=\{S:d>0,\ p_S>0,\ \ln(1/p_S)\ge(1-\epsilon)Ld\},
 \qquad w=\sum_\Gamma d p_S,\qquad b=\sum_\Gamma p_S,\qquad a_0=w/W.
$$
Write $M=\lfloor n^{(1-3\epsilon)/2}\rfloor$. Subtract a nearest integer to the mean as above and clip the result to $[-M,M]$ to get $u$. Write $h=z-k-u$. Both parts are integer, both clipping and the residual are increasing and 1-Lipschitz, and on each edge the two increments have nonnegative product. Thus
$$
 W(h)\le W,\quad W(u)\le\sum_{d>0}d\,\widehat u(S)\widehat z(S),
             \qquad \Pr(h\ne0)\le2W/M^2 .                         \tag{4}
$$
Put $r_S=\widehat u(S)^2$. Consider the portion $E$ of $\Gamma$ with $d\le n^{\epsilon/4}$ and $r_S\le n^{\epsilon/2}p_S$. On $E$ with positive $r_S$,
$$
 \ln(1/r_S)-2d\ln d-(d-1)\ln M^2\ge\epsilon Ld.
$$
Indeed the deductions from $(1-\epsilon)Ld$ are at most $\epsilon L/2$, $\epsilon Ld/2$ and $(1-3\epsilon)Ld$. By [the selected bound](RANGE.md),
$\sum_E d r_S\le16W(u)/(\epsilon L)$.
On $\Gamma\setminus E$, either the degree is large or the original probabilities are small compared to $r_S$. In particular
$$
 b\le \left(\sqrt{\mathbb E h^2}+\sqrt{16W(u)/(\epsilon L)}\right)^2
                         +2n^{-\epsilon/4} W .                     \tag{5}
$$
Here the triangle inequality is on the coefficients on $E$, where the constant shift disappears.

For use in (4) the contribution of $\Gamma$ to the energy inner product has absolute value at most
$$
        4\sqrt{W(u) W/(\epsilon L)}+
        n^{-\epsilon/4} W(u)+
        \sqrt{W(u)\sum_{\Gamma:\ d>n^{\epsilon/4}}d p_S}.
$$
In particular, if $w/W\to1$ and the last sum divided by $W$ tends to zero then $W(u)=o(W)$ by (4) and Cauchy–Schwarz outside $\Gamma$.

## 3. A support bound and a first estimate

The two-point log-Sobolev inequality in [BLOCKS](../sampling/BLOCKS.md) and Jensen on the support give, with $c=\mathbb E h^2$,
$$
         c\,\ln(M^2/(2W))\le
         c\,\ln(1/\Pr(h\ne0))\le\operatorname{Ent}(h^2)
                     \le 2W(h)\le2W.                              \tag{6}
$$
Use zero terms when $h=0$. Negative logarithms in the first expression are allowed. The loss from (5) will be harmless once we localize the possible near optimizers.

Consider any sequence on which either ratio in (1) is at least $L-\ln L$ for all large $n$. Sequences below that value need no upper-bound argument. Put $v=\sum_{d>0}p_S=\operatorname{Var}z$. Since $z-k$ is supported on mass at most $2W$, the same inequality as (6) gives
$$
                 (v/W)\ln_+(1/W)\le2+\ln2 .
$$
For $2W<1$ use $\mathbb E(z-k)^2\ge v$ in the positive support bound. For $2W\ge1$ use $v\le W$. For any subcollection with $b=xW$, $w=yW$, $0<x\le y\le1$, (3) therefore gives
$$
   \frac1W\sum\eta(p_S)
       \le y(L+1+\ln(x/y))-x\ln x-x\ln W
       \le y(L+1+\ln(x/y))+1/e+2+\ln2 .                            \tag{7}
$$
Applying (7) to all nonempty labels and using $\eta((\mathbb E z)^2)\le2v$ yields $v/W\ge c_0/L$ with an absolute $c_0>0$. Consequently $\ln W\ge-O(L)$.

Apply (7) separately to $\Gamma$ and to labels of degree above $n^{\epsilon/4}$. For the first application use the defining upper bound $(1-\epsilon)L$ per unit energy outside $\Gamma$. For the second separate high and low degrees, applying (7) on both groups and using $\ln(x/y)\le-\epsilon L/4$ on high degrees. The empty contribution is at most $2W$. Comparison with the stipulated lower ratio gives
$$
   1-a_0=O_\epsilon(\ln L/L),\qquad
   W^{-1}\sum_{d>n^{\epsilon/4}} d p_S=O_\epsilon(\ln L/L).
$$
We conclude $W(u)=o(W)$ from §2.

## 4. Optimizing the effective degree

Set $x=b/W$. If $\ln W\le(1-4\epsilon)L$, (6) implies $c=O_\epsilon(W/L)$. By (5), $x\le c/W+o(1/L)$. Since $\ln W\ge-O(L)$, we obtain
$$
             x\big[(1-4\epsilon)L-\ln W\big]\le2+o(1).
$$
Indeed the bracket is nonnegative and at most $\ln(M^2/(2W))$ for large $n$. If $\ln W>(1-4\epsilon)L$ the same inequality is automatic. In the first case $v/W\le x+1-a_0=o(1)$, while in the second $W\to\infty$. Thus the empty-label contribution divided by energy is at most $o(1)$ in both cases.

Return to (3) on $\Gamma$, use the defining price outside and absorb $-x\ln x\le\epsilon L x+e^{-1-\epsilon L}$. For either ratio the result is bounded above by
$$
  a_0(L+1+\ln(x/a_0))+(1-a_0)(1-\epsilon)L
                    -(1-5\epsilon)Lx+2+o(1).
$$
The terms depending on $x$ are maximized at $x=a_0/[(1-5\epsilon)L]$. This gives
$$
          a_0[L-\ln L-\ln(1-5\epsilon)]
             +(1-a_0)(1-\epsilon)L+2+o(1).
$$
The bracket is larger than $(1-\epsilon)L$ for large $n$. Take an upper limit at fixed $\epsilon$ and then let $\epsilon$ decrease to zero. This proves the upper bound for (1), uniformly in the choice of integer table. For each fixed $n$ the supremum is finite by (7).

## 5. Constructing a matching integer table

The construction uses a tilted product of real functions and clips **before** rounding. For large $n$ let
$$
       d_0=\ln n,\quad p=d_0/n,\quad \tau=d_0^{3/4},\qquad
       v_0=e^{-d_0+\tau},\qquad A=\sqrt n\,e^{\tau/8}.
$$
For independent fair signs $x_i$ define
$$
 U(x)=\prod_i(\sqrt{1-p}+x_i\sqrt p),\quad
 B(x)=\sqrt{v_0}\,U(x),\quad
 z(x)=\left\lfloor(B(x)-A)_++1/2\right\rfloor .
$$
The product is positive for $p<1/2$. Its norm squared is one and its squared Walsh law is the law of an independent $p$-subset in each coordinate. Thus $W(B)=v_0d_0$.

Under the input law of density $U^2$ relative to uniform, the coordinates are independent with probabilities $(1\pm t)/2$ for the corresponding signs, $t=2\sqrt{p(1-p)}$. The log of $U^2$ is the sum of the variables $\ln(1+t x_i)$. Its mean is
$$
 n[(1+t)\ln(1+t)+(1-t)\ln(1-t)]/2
                         =2d_0+O(d_0^2/n)
$$
by the power series. Each summand has range length $\ln((1+t)/(1-t))\le4t$ for large $n$. Consequently under this law
$$
             \Pr(\ln B^2<d_0+\tau/2)\le e^{-c_1\sqrt{d_0}}
$$
for some absolute $c_1>0$. For completeness the centered log moment generating function of a variable of range length $b$ is at most $s^2 b^2/8$ at real $s$, since its second derivative is the variance under tilting, at most $b^2/4$, and the value and first derivative vanish at zero. Multiply the bounds and optimize the exponential Markov estimate at deviation at least $\tau/3$ with $n(4t)^2\le64d_0$.

Let $B'=(B-A)_+$. Then $\|B-B'\|_2^2/v_0$ is the expectation, under this same law, of $\min(1,A^2/B^2)$. Off the bad event this is at most $e^{-\tau/4}$. Also $W(B')\le W(B)$ by contraction on every edge. For the rounding error $r=z-B'$,
$$
       \mathbb E r^2\le\Pr(B>A)/4\le v_0/(4 A^2),\qquad
       W(r)\le n\mathbb E r^2\le v_0 e^{-\tau/4}/4 .
$$
Thus for some $c_2>0$ and all large $n$,
$$
     \|z-B\|_2^2/v_0\le e^{-c_2\sqrt{d_0}},\qquad
     W(z)\le(\sqrt{W(B')}+\sqrt{W(r)})^2\le v_0(d_0+o(1)).
$$
The extra factor $e^{\tau/8}$ in the cutoff makes the rounding error in the energy bound small enough for the constant term of (1). Simply rounding everywhere with a pointwise half-unit estimate would give an unusable $n/4$ energy error.

## 6. Entropy after approximation

Let $q_S=\widehat U(S)^2$. By Parseval the $q$-probability that $|\widehat z(S)-\widehat B(S)|>\delta|\widehat B(S)|$ is at most $\delta^2$ for $\delta=e^{-c_2\sqrt{d_0}/4}$. The variable $Y=\ln(1/(v_0 q_S))$ under $q$ has mean $n h(p)-\ln v_0$ and second moment $O(d_0^4)$. Indeed it is affine in a binomial variable of mean $d_0$ and variance at most $d_0$, with slope $\ln((1-p)/p)=O(d_0)$ and intercept $O(d_0)$. By Cauchy–Schwarz discarding the exceptional set and the empty label, of $q$-mass at most $\delta^2+(1-p)^n$, loses $o(1)$ of that expectation.

For large $n$, $\|z\|_2^2\sim v_0\to0$, so all the entropy summands are nonnegative. On each retained label the summand is at least
$v_0 q_S(1-\delta)^2[Y-2\ln(1+\delta)]$.
Hence both $T$ and $T_+$ are at least
$$
                   v_0[n h(p)-\ln v_0-o(1)] .
$$
This implies nonconstancy. Since $n h(p)=d_0[\ln(n/d_0)+1]+o(1)$ and $-\ln v_0=d_0-\tau$, division by the upper bound on $W(z)$ proves the lower bound in (1). The table depends only on weight. It is very far from being a sign in the original range normalization.
