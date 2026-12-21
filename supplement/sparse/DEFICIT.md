# What the angular formula loses under spectral averaging

Continue with [GAUSSIAN](GAUSSIAN.md). Conditional on $Y$ let $\pi_j=\Pr(j\in S\mid Y)$, $v_j=\pi_j(1-\pi_j)$, $m_j=\min(\pi_j,1-\pi_j)$ and $c_{ij}=\operatorname{Cov}(\mathbf1_{i\in S},\mathbf1_{j\in S}\mid Y)$. Here $c_{ii}=v_i$. Given $Y$ write $P_Y=a+b e^{\mathrm i\theta_i}$ with the other phases uniform, and $x=|a|^2$, $y=|b|^2$. These are **normalized** values for the posterior polynomial. Their phase means are $1-\pi_i,\pi_i$.

Define the two nonnegative terms
$$
 \begin{split}
   L_i(Y)&=m_i-\mathbb E_{\theta_{-i}}\min(x,y),\\
   B_i(Y)&=\sum_{j\ne i}\frac{c_{ij}^2}{\max(\pi_j,1-\pi_j)^2}.
 \end{split}
$$
The first follows from concavity of the minimum. More explicitly, when $\pi_i\le1/2$ it is $\mathbb E_{\theta_{-i}}(y-x)_+$, and when $\pi_i\ge1/2$ it is $\mathbb E_{\theta_{-i}}(x-y)_+$. At equality the formulas agree.

**Identity.** Along any increasing path as in GAUSSIAN,
$$
 \boxed{\quad
     \tfrac12\sum_i\int\mathbb E_Y [L_i(Y)+B_i(Y)]\,dt_i
                       =\sum_i u(\mu_i)-\mathcal T(P)\le I .
      \quad}                                                       \tag{1}
$$
Thus changing the phases of the coefficients can affect these angular rates by at most a bounded total amount relative to influence, even for paths chosen after seeing the coefficients. The input law $p$ and the chosen path must be the same when comparing two phase choices.

## 1. The posterior differential

One can increase time $t_i$ by $\delta>0$ by also observing $R=\sqrt\delta\,\mathbf1_{i\in S}+N$ with independent standard Gaussian noise. For the two observations of bit $i$, their log likelihood ratios add. The normalized linear combination in direction $(\sqrt{t_i},\sqrt\delta)$ gives the observation at time $t_i+\delta$, with the orthogonal combination a noise independent of the hidden variables and the other observations.

Condition on the old observation. The updated mean $\pi_j'$ equals
$$
 \pi_j'=\pi_j+\frac{c_{ij}}{v_i}(\pi_i'-\pi_i)
 \quad(v_i>0),\qquad
 \pi_i'=\frac{\pi_i e^\ell}{1-\pi_i+\pi_i e^\ell},\quad
             \ell=\sqrt\delta R-\delta/2 .
$$
Indeed conditionally on bit $i$, bit $j$ has a mean affine in that bit, and the extra observation gives no further information about it. If $v_i=0$ nothing changes. The slope $c_{ij}/v_i$ is a difference of two conditional probabilities and has magnitude at most one.

The logistic function has first derivative $v_i$ at the starting log odds and uniformly bounded second derivative. Thus $\pi_i'-\pi_i=v_i\sqrt\delta N+O(\delta(1+N^2))$ uniformly for $\delta\le1$, and each increment has conditional mean zero. Consequently for a twice continuously differentiable function $b$ on $[0,1]$,
$$
         \partial_i \mathbb E b(\pi_j)
                     =\tfrac12\mathbb E b''(\pi_j)c_{ij}^2 .      \tag{2}
$$
For Taylor's remainder after the quadratic term, divide by $\delta$ and use uniform continuity of $b''$ and domination by a fixed polynomial in $N$ with finite expectation. This proves a right derivative. The right sides are continuous by the finite posterior formulas and bounded convergence, giving the ordinary derivatives at positive times and the integrated formula on the closed time intervals.

Also $\partial_i W_{\rm c}=\frac12\mathbb E v_i$. To verify directly, condition on the old observation. The extra information equals $\delta\pi_i/2$ minus the expected log likelihood of the two-component output relative to standard Gaussian noise. This latter expectation is over the actual $R$ of
$\ln(1-\pi_i+\pi_i e^\ell)$. Its expansion is $\pi_i\ell+v_i\ell^2/2+O(|\ell|^3)$ uniformly since the third derivative is bounded. With $\mathbb E\ell=\delta(\pi_i-1/2)$ and $\mathbb E\ell^2=\delta+O(\delta^2)$, this gives $\delta\pi_i^2/2+O(\delta^{3/2})$. Subtract and integrate. This calculation avoids applying (2) directly to binary entropy at singular endpoints.

## 2. The decreasing quantity

By (5) of GAUSSIAN the nonnegative quantity
$$
       \mathcal B(\boldsymbol t)
       =\sum_j\mathbb E u(\pi_j)-W_{\rm c}+G_{\rm c}
       =\mathbb E_Y\Big[\sum_j u(\pi_j)-\mathcal T(P_Y)\Big]
$$
starts at the right side of (1) and tends to zero. By (2) and $u''(z)=-1/\max(z,1-z)^2$, the negative derivative of the sum in direction $i$ is $\frac12\mathbb E[m_i^2+B_i(Y)]$. By change of measure and (2) of GAUSSIAN, $2\partial_i G_{\rm c}=2A_i=\mathbb E_Y[m_i-L_i(Y)]$. Since $v_i+m_i^2=m_i$,
$$
              -2\partial_i\mathcal B=\mathbb E_Y[B_i+L_i] .
$$
This proves (1). It also shows
$$
 \tfrac12\sum_i\int\mathbb E_Y[m_i^2+B_i]\,dt_i=\sum_i u(\mu_i),
 \quad
 \sum_i\int\left|A_i-\tfrac12\mathbb E_Y v_i\right|dt_i
                        \le 2\sum_i u(\mu_i)-\mathcal T(P)\le 2I .
$$
These bounds include sites with deterministic posterior. In comparing different coefficient phases with the same $p$, use $A_i=\mathbb E[m_i-L_i]/2$ in each law. The integrated absolute differences are bounded by $2I$.

The missing term is the integral of the **first** powers of the small posterior errors. The above estimates control the squares, cross-covariances and errors of replacing two coherent amplitudes by their marginal norms. None controls the duration of a very small posterior inclusion probability under the marked law uniformly for signs.
