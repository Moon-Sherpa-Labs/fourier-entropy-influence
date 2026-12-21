# A necessary cube-root error for real control functions

For $Q=2a$ or $Q=k\psi(a/k)$ in [TRANSFER](TRANSFER.md), define
$$
     E_Q(t)=\sup_{k,r:\,\mathbb E r^2=1}
          \big\{\mathbb E_u(t-Q)_+-\mathbb E_w(t-D)_+\big\}.
$$
Then $E_Q(t)=\Theta(t^{1/3})$ as $t\to\infty$. In fact the lower estimate holds for nonnegative real functions with $D\ge t$ on their support. In this construction arbitrary amplitudes are permitted. The conclusion is about the intermediate comparison for real functions. The Boolean question with a budget proportional to data influence is a separate one.

## 1. Concentrate the input law

Write $t=2d$, $\lambda=d^{1/3}$. Hold $d>0$ fixed first and use $k$ independent uniform signs. Set
$$
 X=k^{-1/2}\sum_i y_i,\quad z=\sqrt{\lambda}(X-2\sqrt d),\quad
 B(X)=e^{\sqrt d X-d}\,\mathbf1_{0\le z\le1},\qquad
 q_k=\mathbb E B(X)^2,\quad r=B/\sqrt{q_k}.
$$
We use sufficiently large $k$ so the band contains at least one lattice point. The inequality $\cosh x\le e^{x^2/2}$ gives $q_k\le1$. Thus $D=2d+2\lambda z-\ln q_k\ge t$ on its support. Smoothness of this cutoff is unnecessary, since we are testing the lower tail of the spectrum.

For fixed $s>0$ set $\rho=e^{-s/\lambda}$ and take independent pairs of fair signs with within-pair correlation $\rho$, yielding sums $X,Y$. Under the squared spectral law let $a$ be degree. Then
$$
 M_{k,d}(s)=\mathbb E_u e^{-s(a-d)/\lambda}
       =e^{sd/\lambda}\mathbb E[B(X)B(Y)]/q_k .                    \tag{1}
$$
This follows directly by expanding both factors and taking expectation. A common label contributes $\rho^a$ and distinct labels give zero. In particular the identity includes every cancellation inside each squared coefficient.

## 2. Evaluate the two successive limits

For fixed $s,d$, as $k\to\infty$ the pair converges to standard normals of correlation $\rho$, and the expectations in (1) converge. For completeness, the characteristic function at $(u,v)$ is
$$
 [1-(u^2+2\rho uv+v^2)/(2k)+O_{u,v}(k^{-3/2})]^k,
$$
by the pair moments and Taylor. Its limit is the characteristic function of the stated Gaussian. Here is a direct justification for the needed tests. For a continuous function of compact support, first convolve it with a Gaussian of variance $\delta^2$ in each coordinate. The Fourier integral for the Gaussian, obtained from the ordinary Gaussian integral, expresses its expected convolution as an integral against the characteristic function with integrable majorant a constant times $e^{-\delta^2(u^2+v^2)/2}$. Dominated convergence applies. Let $\delta\downarrow0$ by uniform continuity. Squeeze the bounded exponential on the closed rectangle between continuous cutoffs with arbitrarily small Gaussian integral difference since the limiting law has a density. The one-variable denominator follows by the same argument. There is no uniform-in-$d$ approximation being used.

For the Gaussian denominator complete the square. With $X=2\sqrt d+z/\sqrt\lambda$ it becomes
$$
       \frac1{\sqrt{2\pi\lambda}}\int_0^1 e^{-z^2/(2\lambda)}\,dz.
$$
For the numerator in (1) change $Y$ similarly, using $w$ as its rescaled coordinate. The bivariate Gaussian exponent is
$-(X+Y)^2/(4(1+\rho))-(X-Y)^2/(4(1-\rho))$. The transformed numerator is
$$
 \frac{\exp\{sd/\lambda-2d\tanh(s/(2\lambda))\}}
             {2\pi\lambda\sqrt{1-\rho^2}}
 \int_{[0,1]^2}\exp\left\{
 -\lambda\tanh(s/(2\lambda))(z+w)
 -\frac{(z+w)^2}{4\lambda(1+\rho)}
 -\frac{(z-w)^2}{4\lambda(1-\rho)}
 \right\}\,dz\,dw .
$$
Now let $d\to\infty$. The exterior exponent tends to $s^3/12$ by $\tanh x=x-x^3/3+O(x^5)$ and $d=\lambda^3$. The remaining exponents converge uniformly on the square. Dividing by the denominator gives
$$
 \lim_{d\to\infty}\lim_{k\to\infty} M_{k,d}(s)
   = M(s)=\frac{e^{s^3/12}}{\sqrt{4\pi s}}
      \int_{[0,1]^2}e^{-s(z+w)/2-(z-w)^2/(4s)}\,dz\,dw .            \tag{2}
$$
In particular $M(5)>8$, since it is at least $e^{125/12-5-1/20}/\sqrt{20\pi}$. Also $0<M(10)<\infty$.

## 3. Recover a probability and a loss

For each sufficiently large $d$ choose $k$ large enough that $M_{k,d}(5)>6$ and $M_{k,d}(10)<2M(10)$, simultaneously. For $Z=e^{-5(a-d)/\lambda}$, Cauchy–Schwarz gives
$$
 6<\mathbb E Z\le e+\sqrt{2M(10)\Pr(a<d-\lambda/5)}.
$$
The probability has a strictly positive lower bound independent of $d$. Consequently
$$
 \mathbb E_u(2d-Q)_+\ge \mathbb E_u(2d-2a)_+
       \ge (2\lambda/5)\frac{(6-e)^2}{2 M(10)}.
$$
Here $P(a)\le2a$ by concavity. This proves the lower bound for all sufficiently large real $t$, with the upper from (2) of TRANSFER. The choice of $k$ can be arbitrarily large at each $d$. This proof deliberately makes no prediction of the first dimension at which an asymptotic estimate is accurate.

## 4. The growth as slack decreases

Consider the best uniform remainder for the same real comparison with $(1+\epsilon)Q$ in place of $Q$. For $0<\epsilon<1$ it is $\Theta(\epsilon^{-1/2})$ as $\epsilon\downarrow0$. In (1) of TRANSFER choose $R=\max(2,\sqrt{1+1/(3\epsilon)})$ so that $\beta\le1+\epsilon$. Conversely take $d=(1/(10\epsilon))^{3/2}$. On the event above we have $2d-(1+\epsilon)Q\ge 2\lambda/5-2\epsilon d=\lambda/5$. This proves the necessary order. An argument using only this comparison uniformly on real functions must pay a growing constant. The lower bound here does not show that the best constant in [the Boolean inequality](../lattice/PRICE.md) grows with this order.
