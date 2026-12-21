# A single added symmetric transition can have arbitrarily large incremental ratio

Use nats, $N=2^n$ and $n$ a positive multiple of 16. Put
$$
 f(x)=1-2\mathbf1_{\{|x|\equiv4\pmod 8\}},\qquad
 g(x)=f(x)-2\mathbf1_{\{x=0\}},\qquad b(x)=1-2\mathbf1_{\{x=0\}} .
$$
Both $f$ and $g=fb$ are symmetric signs. Since $f$ is $+1$ at weights zero and one, the only added cut is at zero, and $I(g)-I(f)=I(b)=2n/N$.

**Theorem.** Along these dimensions the ratios
$$
             \frac{H(g)-H(f)}{I(g)-I(f)}
$$
are unbounded above and below. In fact there are subsequences with exponential growth of each sign. Since $H(b)=O(n/N)$, a bound $H(g)\le H(f)+C H(b)$ also fails for every fixed finite $C$. This concerns the change at a single step of a proposed induction. The two signs already obey the symmetric FEI bound. The [fourteen-bit example](TRANSITIONS.md) is a different obstruction comparing a product with **all** its individual thresholds.

## 1. Linearization at a sign

Write $A_d=\widehat f(S)$ for $|S|=d$, and $F(t)=t\ln|t|$ with $F(0)=0$. Set $S_n=\sum_{d=0}^n\binom nd F(A_d)$. Then
$$
                     H(g)-H(f)=\frac{8}{N}S_n+O(n/N).             \tag{1}
$$
In fact the amplitude shift for every label is $-2/N$. For $\phi(t)=-t^2\ln t^2$ the derivative is $-4F(t)-2t$ also at zero. On any interval of length $h\le1/2$ in $[-1,1]$, the integral of $|\phi''|$ is $O(h(1+|\ln h|))$ because $\phi''=-4\ln|t|-6$ off zero, and the log singularity is integrable. The largest integral of $-\ln|t|$ is on the centered interval. Thus the Taylor remainder for each label is $O(h^2(1+|\ln h|))$ by integration, even if zero lies inside. Sum over the $N$ labels with $h=2/N$ and use $\sum_S\widehat f(S)=f(0)=1$. This proves (1). The same argument at the constant sign gives the stated estimate on $H(b)$.

## 2. Fourier coefficients and the crossing of two magnitudes

Define
$$
 a=\cos(\pi/8),\quad c=\sin(\pi/8),\quad \rho=a/c=1+\sqrt2,\quad
 \beta=2^{-n/2},\qquad p=\frac{\ln(\sqrt2 a)}{\ln\rho}
                         =\tfrac12-\frac{\ln2}{4\ln\rho}.
$$
In particular $3/10<p<1/2$, since $\rho^4=17+12\sqrt2>32$. Thus
$$
                       1<R:=(1-p)/p<7/3<\rho .                   \tag{2}
$$
Also $p$ is irrational. Otherwise positive powers of $2$ and $\rho$ would agree, impossible after multiplying by their conjugates under $\sqrt2\mapsto-\sqrt2$.

Set $y_d=\rho^{pn-d}=a^{n-d}c^d/\beta$ and $z_d=y_{n-d}$. For odd $d$ the coefficient vanishes, and for even $d$ it is
$$
         A_d=\tfrac34\mathbf1_{d=0}-\tfrac14\mathbf1_{d=n}
                        +\tfrac{\beta}{2}(-1)^{d/2}(y_d+z_d-1).   \tag{3}
$$
To check, expand the residue indicator as $\frac18\sum_{k=0}^7 (-1)^k e^{i\pi k |x|/4}$. For mode $k$ the coefficient at $d$ is
$$
 e^{i\pi kn/8}(-i)^d\cos(\pi k/8)^{n-d}\sin(\pi k/8)^d .
$$
The first factor equals one. The pairs $k,8-k$ cancel at odd degrees and double at even degrees. Modes zero and four give the two exceptional terms.

The contributions of the two exceptional adjustments to $S_n$ are $O(1)$ since their multiplicities are one and $F$ is bounded on bounded intervals. In applying $F$ to the last term of (3), the contribution from $\ln(\beta/2)$ is $O(n)$ since the signed sum of those last terms over labels is $1-3/4+1/4=1/2$. One may also subtract $F(y_d)+F(z_d)$ inside the scaled sum at cost $O(n)$. Indeed
$$
   \sum_{d\ {\rm even}}\binom nd(-1)^{d/2}\beta y_d
         =\Re(a+ic)^n,\quad
   \sum_{d\ {\rm even}}\binom nd(-1)^{d/2}d\beta y_d
         =\Re[nic(a+ic)^{n-1}].
$$
These are bounded by one and $n$, respectively, and $\ln y_d=(pn-d)\ln\rho$. The $z_d$ term is its reflection since $4\mid n$. Consequently
$$
  S_n=\frac\beta2\sum_{d\ {\rm even}}
         \binom nd(-1)^{d/2}\big[F(y_d+z_d-1)-F(y_d)-F(z_d)\big]
           +O(n).                                                  \tag{4}
$$
## 3. A convergent sum for the leading term

Let $D$ be an even integer with $s_n=pn-D$ in $[-1,1]$, and take any subsequence on which $s_n\to s$ and $(-1)^{D/2}=\sigma$ is constant. Write $r(y)=F(y-1)-F(y)$. We claim
$$
  \frac{S_n}{\beta\binom nD}\longrightarrow \sigma\,A(s),\qquad
  A(s)=\sum_{\ell\in 2\mathbb Z}(-1)^{\ell/2} R^\ell
                                  r(\rho^{s-\ell}).                \tag{5}
$$
Here $\beta\binom nD$ grows exponentially. For large $n$, $n/4\le D\le n/2$. At success probability $1/4$ the binomial mass at the mode $n/4$ is at least $1/(n+1)$ by consecutive ratios. Therefore $\beta\binom nD\ge (4/3)^{3n/4}/(n+1)$.

Use the symmetry of (4) about $n/2$ and sum only over $d\le n/2$, doubling the terms except at the center. The factor $1/2$ disappears, with half weight at the center. For each fixed even $\ell=d-D$ the ratio $\binom n{D+\ell}/\binom nD$ tends to $R^\ell$ by the product of successive ratios. Also $y_d\to\rho^{s-\ell}$ and $z_d\to0$. The term in brackets tends to $r(\rho^{s-\ell})$ by continuity.

For domination, at these degrees $0<z_d\le1$ and $z_d\le y_d$. The absolute bracket is at most
$$
                        C(1+|\ell|)\min(1,y_d)
$$
with an absolute $C$. For $y_d\ge2$ use the mean value theorem between $y_d+z_d-1$ and $y_d$, and boundedness of $F(z_d)$. When $y_d\le1/4$, the first argument lies in $[-1,-1/2]$ and $F(-1)=0$. Bound $|F(z_d)|\le y_d|\ln y_d|$ there. Intermediate $y_d$ lie in a compact interval away from zero. In all cases $|\ln y_d|\le(1+|\ell|)\ln\rho$.

Choose fixed $1<R_-<R<R_+<\rho$. For large $n$ the binomial ratio above is bounded by $R_+^\ell$ for positive $\ell$ and $R_-^\ell$ for negative $\ell$ by monotonicity of successive ratios. Thus the two tails have summable bounds, using $y_d\le\rho^{1-\ell}$ for the positive side. This also bounds the center contribution that has half weight. Extend absent terms by zero and apply dominated convergence to obtain (5).

## 4. Why the limit cannot vanish identically

For $|s|\le1/2$ all terms with $\ell\ne0$ in (5) have a continuously differentiable sum. Indeed $r'(y)=\ln|1-1/y|$ off $y=1$. For $y\ge2$, $|y r'(y)|\le2$. For $0<y\le1/2$, $|y r'(y)|\le y|\ln y|$. The differentiated tails therefore converge uniformly by (2). The term $\ell=0$ is different. The derivative of $r(\rho^s)$ tends to $-\infty$ on approach to zero because $\ln|1-\rho^{-s}|$ does. Thus $A$ cannot be identically zero near zero. Fix a nonzero $s$ with $|s|<1/2$ and $A(s)\ne0$.

As $n$ runs through multiples of 16, $pn$ is dense modulo four, with every tail dense, by irrationality of $4p$. For completeness the pigeonhole principle gives a positive multiple of $4p$ within any $\epsilon$ of an integer but with nonzero distance. Its first successive multiples until one full turn form an $\epsilon$-net on the circle in one orientation or the other. Translating that net gives the same property in every tail. Thus there are subsequences approaching the chosen offset with $D$ divisible by four and with $D$ congruent to two modulo four. Their signs $\sigma$ in (5) are opposite. Equations (1) and (5) now give the conclusion since dividing (1) by $2n/N$ gives $4S_n/n+O(1)$.

## 5. Checks and limitations

[The program](increment_checks.py) uses coefficients of $(1+t)^{n-d}(1-t)^d$ modulo $t^8-1$ at residue four to obtain the integer amplitudes independently of (3). It compares the trigonometric formula numerically, checks both mass and influence by integers, and encloses the entropy change with a positive log series at precision $2^{n+40}$ as in [AUDIT](AUDIT.md). The [record](increment.txt) gives both signs among the first twenty positive multiples of 16. It prints $N(H(g)-H(f))/n$ in millionths, which is twice the incremental ratio. The [earlier failed endpoint assertion](increment-failure.txt) and earlier code are preserved. The difference of the endpoint amplitudes in (3) reverses sign at $d=n$.

The analytic proof uses no numerical lower estimate on the limit function and no assumption that the available subsequences have positive density. It excludes an incremental estimate even for a nested pair of negative sets with disjoint old and new changing edges. It leaves intact the common comparison for an entire profile in [TRANSITIONS](TRANSITIONS.md).
