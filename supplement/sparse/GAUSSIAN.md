# An exact angular energy formula without random time offsets

Let $P(z)=\sum_{s\subseteq[n]} a_s\prod_{i\in s}z_i$ be any complex multilinear polynomial with $\sum |a_s|^2=1$. Write $p_s=|a_s|^2$, $H=-\sum p_s\ln p_s$, $\mu_i=\Pr_{p}(i\in S)$ and $I=\sum_i\mu_i$. For FEI, the coefficients are Walsh coefficients of a sign on independent fair inputs. Here all logarithms are natural.

Let $\theta_i$ be independent uniform phases on $[0,2\pi)$ and $N_i$ independent standard real Gaussians, independent also of the phases. For times $t_i\ge0$ put
$$
         l_i=\sqrt{t_i}N_i-t_i/2,\qquad
         Z_i=\exp(l_i/2+\mathrm i\theta_i).
$$
In particular $\mathbb E|Z_i|^2=1$ and $\mathbb E Z_i=0$. Define the energy
$$
 \begin{split}
   A_i(\boldsymbol t)&=\mathbb E\left|\partial_{\theta_i}|P(Z)|\right|^2,\\
   \mathcal T(P)&=\mathbb E_\theta\big[|P(e^{\mathrm i\theta})|^2
                                    \ln|P(e^{\mathrm i\theta})|^2\big].
 \end{split}
$$
At a zero use the almost-everywhere angular derivative, taking it zero on a circle identically zero. The inner absolute value is essential.

**Theorem.** On any piecewise smooth nondecreasing path from all times zero to all times infinite,
$$
      \boxed{\quad \sum_i\int A_i(\boldsymbol t)\,dt_i=H+\mathcal T(P),
                \qquad 0\le \mathcal T(P)\le I .\quad}             \tag{1}
$$
For the common path this means a single integral over $0\le t<\infty$ of the sum of the energies. In particular a uniform bound on that integral divided by $I$ for sign polynomials would prove FEI. The correction is a nonnegative **initial** term. The proof works for any polynomial as specified, so the identity itself cannot establish the bound.

## 1. Two one-circle calculations

At fixed values of the remaining variables and all radii, write $P=a+b e^{\mathrm i\theta_i}$, $x=|a|^2$, $y=|b|^2$. Then
$$
 \begin{split}
    \mathbb E_{\theta_i}|P|^2\ln |P|^2
        &=K(x,y)=(x+y)\ln\max(x,y)+2\min(x,y),\\
    \mathbb E_{\theta_i}\left|\partial_{\theta_i}|P|\right|^2
        &=\tfrac12\min(x,y).                                     \tag{2}
 \end{split}
$$
Take $K(0,0)=0$. For $0<y<x$ adjust the angle and put $r=\sqrt{y/x}$. The log is $\ln x+2\Re\ln(1+r e^{\mathrm i\theta_i})$. After multiplication by $x+y+2\sqrt{xy}\cos\theta_i$, only the first power in the convergent log series contributes besides the constant. This gives $2y$. The squared derivative is $y\sin^2\theta_i/(1+2r\cos\theta_i+r^2)$. The reciprocal denominator has Fourier series $(1+2\sum_{k\ge1}(-r)^k\cos k\theta_i)/(1-r^2)$ by geometric summation. Integration gives $y/2$. Interchange $x,y$ for the reverse order. At equality the entropy integrand extends continuously including zeros, and the squared derivative is bounded by $y$ by the Lipschitz property of the norm, so limits apply. With one zero input both identities are direct.

For $\mathcal T$ apply entropy tensorization to the independent phases. Explicitly split entropy into the mean conditional entropy in one coordinate and the entropy of the conditional mean in the others, iterating with convexity of relative entropy. At any fixed other phases the one-circle entropy relative to the mean $x+y$ is
$$
      (x+y)u\!\left(\frac{y}{x+y}\right),
 \quad u(z)=2m(z)+\ln(1-m(z)),\quad m(z)=\min(z,1-z).
$$
Zero total mass contributes zero. Since $u$ is concave, $0\le u(z)\le m(z)$, Jensen with weights $x+y$ and orthogonality give
$$
                  \mathcal T(P)\le \sum_i u(\mu_i)\le I .         \tag{3}
$$
In fact $u$ has derivative zero at $1/2$ and second derivative $-1/\max(z,1-z)^2$ on the interval, including its continuous value at the midpoint.

## 2. A nonnegative derivative

Put
$$
       G_{\rm c}(\boldsymbol t)
        =\tfrac12\sum_i t_i\mu_i-\mathbb E |P(Z)|^2\ln |P(Z)|^2 .
$$
For $y>0$, the function $K(x,y)$ is twice continuously differentiable in $y$ including at $y=x>0$, with
$y^2 K_{yy}=(y-x)_+$. Under $y=y_0\exp(\sqrt{t_i}N_i-t_i/2)$ the derivative in $t_i$ of its mean is $\tfrac12\mathbb E[y^2 K_{yy}]$. For $t_i>0$ differentiate under the Gaussian integral and use integration by parts on the term in $N_i$. The first-derivative terms cancel. For fixed $x$ and $y_0>0$ the needed derivatives have at most exponential growth times a polynomial in the log radius on compact positive time intervals, so the boundary terms vanish. If $y_0=0$ there is no change. The derivative lies between zero and $y_0/2$, which also permits averaging the other coordinates. Continuity of the expectations at zero follows by domination on bounded time boxes by finite sums of exponentials of absolute Gaussian variables, using $|v\ln v|\le1+v^2$ for $v\ge0$. The derivative formula extends to a right derivative at zero by continuity of the positive part. Since $\mathbb E y=\mu_i$, (2) now gives
$$
                   \partial_i G_{\rm c}
           =\tfrac12\mathbb E [y-(y-x)_+]=A_i .                  \tag{4}
$$
## 3. The endpoint calculation

Observe $S\sim p$ through $Y_i=\sqrt{t_i}\,\mathbf1_{i\in S}+N_i$, with fresh independent noises. Relative to the standard Gaussian product law $Q$ the output has density
$$
       L(Y)=\sum_s p_s\exp\left(\sum_{j\in s}l_j(Y)\right),
               \qquad l_j(Y)=\sqrt{t_j}Y_j-t_j/2.
$$
The mean conditional log likelihood relative to $Q$ is $\sum_i t_i\mu_i/2$. Thus the information $W_{\rm c}=\mathsf I(S;Y)$ is this number minus $\mathbb E_Q L\ln L$. The posterior probabilities are
$p_s(Y)=p_s\exp(\sum_{j\in s}l_j(Y))/L(Y)$. For fixed $Y$ the phase average of the squared polynomial with these original radii is $L(Y)$. Normalize by $\sqrt{L(Y)}$ and denote the resulting unit polynomial on the phases by $P_Y$. It has coefficient probabilities $p_s(Y)$, retaining the phases of $a_s$. It follows that
$$
                 W_{\rm c}-G_{\rm c}=\mathbb E_Y\mathcal T(P_Y)
                  \le \sum_i\mathbb E_Y u(\pi_i(Y)),               \tag{5}
$$
where $\pi_i=\Pr(i\in S\mid Y)$. The expectation on the right uses the actual output law.

As all times diverge one can decode each bit by comparing $Y_i$ to $\sqrt{t_i}/2$, with error tending to zero. The expected conditional errors $\mathbb E\,m(\pi_i)$ are no larger. Hence $\mathbb E u(\pi_i)\to0$. Also $H(S\mid Y)\le\sum_i h(\mathbb E m(\pi_i))\to0$ by binary entropy concavity in each fixed dimension. Thus $G_{\rm c}\to H$. At zero $G_{\rm c}=-\mathcal T(P)$. This proves (1). All statements include signs with a single nonzero coefficient, for which both sides in (1) are zero.

[The deficit identity](DEFICIT.md) compares this integral with the uncertainty of the Gaussian observer, including interference and dependencies of the posterior bits.
