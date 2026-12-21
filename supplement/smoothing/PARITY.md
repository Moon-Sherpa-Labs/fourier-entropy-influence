# A sharp degree threshold in mean absolute error for biased parity

**Written argument for review.** Let $0<p<1/2$ be fixed, $q=1-p$, $K\sim{\rm Binomial}(m,p)$ and
$$
 e_{m,d}=\inf_{\deg P\le d}\mathbb E|(-1)^K-P(K)|.
$$
The polynomials are real and have no imposed range constraint. Put $\lambda_p=3p-2p^2$. For integers $0\le d_m\le m$ we have
$$
 \boxed{\begin{aligned}
 \limsup d_m/m<\lambda_p &\quad\Longrightarrow\quad e_{m,d_m}\to1,\\
 \liminf d_m/m>\lambda_p &\quad\Longrightarrow\quad e_{m,d_m}\to0 .
 \end{aligned}} \tag{1}
$$
There is no assertion here at equality. The squared-error threshold is $4p(1-p)$ by expansion in products of centered normalized input bits. Indeed the Fourier weight by degree is then binomial with parameters $m,4p(1-p)$, and the orthogonal projection through degree $d$ is symmetric. The two thresholds differ for $0<p<1/2$.

The [application to Fourier approximation](RARE.md) uses (1) to separate two possible entropy rates. The derivation below uses elementary polynomial and Fourier estimates and makes no claim of priority.

## 1. Turning mean absolute error into a coefficient norm

Put $a=p/q$, $\gamma=(1+a)/(1-a)=1/(1-2p)$. Define $B(z)=(qz+p)^m$ and
$$
 R(z)=\mathbb E[(-1)^K P(K) z^{m-K}].
$$
The sum of the absolute values of the coefficients of $R-B$ is the approximation error. As $P$ ranges over degree at most $d$, $R$ ranges over exactly the polynomials of degree at most $m$ divisible by $(z-a)^{m-d}$. Indeed for $P(k)=\binom{k}{j}$ the result is $\binom mj(-p)^j(qz-p)^{m-j}$. These $d+1$ basis images have distinct degrees and span the stated space.

In particular this approximation differs from a uniform norm estimate on the circle. We will use both norms and account explicitly for the conversion.

## 2. Necessary degree

Suppose, along a subsequence, the error is at most $1-\eta$ for some fixed $\eta>0$. Write $t=m-d$, and pass to a further subsequence with $t/m\to\tau$. The coefficient norm of $R$ is at most two. Define
$$
       A(z)=\frac{z-a}{1-az}.
$$
Since $R/A^t$ is a polynomial and $|A|=1$ on the unit circle, the maximum modulus principle gives
$$
                       |R(z)|\le2|A(z)|^t\qquad(|z|\le1).
$$
For fixed $c>0$ and $|v|\le V<\infty$, Taylor expansion at one gives uniformly
$$
 |A(e^{-(c+iv)/m})|^t\to e^{-\tau\gamma c}.
$$
We show that $\tau\gamma\le q$. Apply the linear functional
$$
   \mathcal L_m Q=\frac1{2V}\int_{-V}^V
                e^{iqv}Q(e^{-(c+iv)/m})\,dv
$$
to $B,R$ and their difference. For the monomial $z^j$ the result is
$e^{-cj/m}\operatorname{sinc}(V(q-j/m))$, with $\operatorname{sinc}(x)=\sin(x)/x$ and value one at zero. Thus $\mathcal L_m B\to e^{-cq}$ by concentration of a binomial with parameter $q$. Also
$$
 |\mathcal L_m(R-B)|\le(1-\eta)\max_{0\le u\le1}
                e^{-cu}|\operatorname{sinc}(V(q-u))|.
$$
At fixed $c$ the maximum tends to $e^{-cq}$ as $V\to\infty$. Use continuity near $q$ and the bound $1/(V|q-u|)$ away from $q$. Letting $m\to\infty$ and then $V\to\infty$ yields
$$
                         \eta e^{-cq}\le 2 e^{-\tau\gamma c}.
$$
This is true for every $c>0$, which forces $\tau\gamma\le q$. Therefore $d/m$ has subsequential limit at least $1-q/\gamma=3p-2p^2$. This proves the first half of (1), since the zero polynomial has error one.

## 3. A polynomial approximation to the disk factor

Fix positive integers $t,l$ tending to infinity with $l/t$ in a fixed compact subinterval of $(\gamma-1,\infty)$. We construct a real polynomial $U$ of degree at most $t+l$, divisible by $(z-a)^t$, with
$$
                   \sup_{|z|=1}|U(z)-A(z)^t|=O(1/l). \tag{2}
$$
Choose a fixed $\rho$ with $a<\rho<1$ sufficiently close to one that $2a/(\rho-a)<l/t$ by a uniform positive margin. This is possible since $2a/(1-a)=\gamma-1$. Put $\beta=a/\rho$. Use the probability density on $[0,2\pi]$
$$
 w(\theta)=\frac1{2\pi}\left[1+\frac tl-\frac tl
               \frac{1-\beta^2}{1-2\beta\cos\theta+\beta^2}\right].
$$
The fraction is the Poisson kernel, whose Fourier coefficients $\beta^{|j|}$ follow from the geometric series. The maximum of the fraction is $(1+\beta)/(1-\beta)$. Thus $w$ integrates to one and is bounded away from zero uniformly. It has uniformly bounded derivatives. For $j\ge1$,
$$
         \int_0^{2\pi} e^{ij\theta} w(\theta)\,d\theta=-(t/l)\beta^j .
$$
Let $\theta(u)$ denote its quantile function on $[0,1]$, and $\theta_s=\theta((s-1/2)/l)$, $1\le s\le l$. Set
$$
          U(z)=(z-a)^t\prod_{s=1}^l (1-\rho e^{i\theta_s}z).
$$
The quantiles pair by reflection in $2\pi$, so $U$ has real coefficients. Use the analytic logarithm $\log(1-u)=-\sum_{j\ge1}u^j/j$ for $|u|<1$. For $|z|\le1$ its integrated series gives
$$
 l\int_0^1\log(1-\rho e^{i\theta(u)}z)\,du
     = -t\log(1-az).
$$
The integrand has uniformly bounded second derivative in $u$ because $w$ is bounded below, $w'$ is bounded and $1-\rho>0$. The composite midpoint rule differs from this integral by $O(l^{-2})$ before multiplication by $l$, by Taylor expansion on each interval. Hence the logarithm of the product of the $l$ linear factors differs from $-t\log(1-az)$ by $O(1/l)$. Exponentiation and the unit modulus of $A$ on the circle prove (2). This controls all angles, including a possible secondary peak.

## 4. Sufficient degree

Choose a fixed $\tau\in(0,q/\gamma)$ with $1-\tau<\liminf d_m/m$, and put
$$
 t=\lfloor m\tau\rfloor,\qquad j_0=\lfloor\gamma t\rfloor,\qquad
 l=\lceil(\gamma-1)t+pm/3\rceil .
$$
Then $t\ge m-d_m$ eventually, $l/t$ meets the hypothesis of §3 and $j_0/m\to\gamma\tau<q$. Put $b_j=[z^j]B(z)$ and use
$$
 T(z)=\sum_{\substack{0\le j\le m\\ |j-mq|\le m^{2/3}}} b_j z^{j-j_0}.
$$
This is a polynomial for large $m$. On the circle $T(z)$ differs from $z^{-j_0}B(z)$ by at most $2e^{-2m^{1/3}}$, using the binomial exponential bound. For example, the log moment generating function of a centered Bernoulli has second derivative at most $1/4$, giving that bound by exponential Markov. Take $R=UT$. The degree is at most
$$
          t+l+mq+m^{2/3}-j_0\le m(q+p/3)+m^{2/3}+2\le m
$$
eventually, with the required divisibility.

Use the $L^2$ norm on the unit circle with its normalized measure. Replacing $U$ by $A^t$ costs $O(1/m)$ in that norm, since $|T|\le1$. Replacing $T$ by $z^{-j_0}B$ costs at most the displayed exponential error. For the remaining difference, the phase of $A(e^{i\theta})$ near zero is $\gamma\theta+O(\theta^3)$, since its local argument is odd with derivative $\gamma$. Thus for $|\theta|\le\pi$,
$$
 |A(e^{i\theta})^t e^{-ij_0\theta}-1|
       \le C_p(|\theta|+m|\theta|^3),\qquad
 |B(e^{i\theta})|\le e^{-c_p m\theta^2}
$$
for constants $C_p,c_p>0$. The first bound extends away from zero by increasing $C_p$. The second follows from $|q e^{i\theta}+p|^2=1-4pq\sin^2(\theta/2)$. The squared norm of this difference times $B$ is $O(m^{-3/2})$, by substituting $\sqrt m\,\theta$ in the integral. Consequently
$$
 \|R-B\|_{L^2(\text{circle})}=O(m^{-3/4}),\qquad
 \sum_{j=0}^m|[z^j](R-B)|\le\sqrt{m+1}\|R-B\|_{L^2(\text{circle})}=o(1).
$$
The last inequality uses Parseval and Cauchy-Schwarz. Section 1 now gives the desired real polynomial in $K$, proving (1).

The constants in the approximation depend on the fixed bias and on the strict gap above threshold. No simultaneous limit in $m$ and $p$ was used.
