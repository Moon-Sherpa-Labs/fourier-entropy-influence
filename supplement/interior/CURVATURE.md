# A logarithmic derivative test and a matrix constraint at a record

Use [BOUNDARY](BOUNDARY.md). Let $K=K_n>\max\{K_{n-1},1+\ln4+1/e\}$. Choose any attaining sign and product bias $x$ in that theorem. Put $\mathcal F=G-KI$, evaluated with this sign and variable bias, so $\mathcal F(x)=0$ is a global maximum, including against constant sections.

## 1. Support and the marked ratio

The set of positive labels at $x$ is downward closed. In fact if $b_T=0$ and $b_{T+i}\ne0$, moving $x_i$ by $t$ changes that term of $G$ by
$$
        u_T b_{T+i}^2 t^2\ln(1/t^2)+O(t^2).
$$
Sum the increments at $t$ and $-t$. All such singular terms have positive leading coefficient, every other term has symmetric increment $O(t^2)$ or is identically zero, and $I$ is smooth. This contradicts maximality. Removing coordinates successively gives the assertion. In particular $b_\emptyset\ne0$ and every essential site has $b_{\{i\}}\ne0$. Any zero $b_T$ at $x$ has all its multilinear Taylor coefficients zero, so it vanishes identically as a function of bias. All remaining functions are smooth near $x$.

For a fixed $i$ sample $T$ omitting $i$ with probability
$$
      \nu_i(T)=u_T b_{T+i}^2/\pi_i.
$$
This is the law of the other sites of a label conditioned to include $i$. Define $R=b_T/b_{T+i}$ there. This is the **signed** ratio, which need not be positive. It never vanishes on this law. Write $v_i=u_i\pi_i$. Then
$$
        \mathbb E_i R=x_i,\qquad
        \mathbb E_i R^2\le (1-v_i)/\pi_i.                        \tag{1}
$$
The first equality is the inner product of the mean of $f$ over bit $i$ with its derivative, divided by $\pi_i$. On a changing pair the mean equals $x_i$ times the derivative, otherwise the derivative is zero. The second bound omits terms with $b_{T+i}=0$.

## 2. First and second derivatives

Write $Z_S=\ln(1/b_S^2)$ on positive labels and $A_S=Z_S-K|S|$. Then
$$
 \boxed{\begin{aligned}
    0&=\mathbb E_i[R(A_T-1)-x_i A_{T+i}],\\
    c_i&=3+\mathbb E_i\ln R^2-K\ge0,\qquad
          \pi_i\le\frac1{e^{K-3+c_i}+u_i} .
 \end{aligned}}                                                    \tag{2}
$$
For the variation $x_i\mapsto x_i+t$, $b_T$ changes to $b_T+t b_{T+i}$ and $u_i$ to $u_i-2x_it-t^2$. For $\phi_k(w)=\phi(w)-K k w^2$, its derivatives at a nonzero argument are $2w(\ln(1/w^2)-Kk-1)$ and $2(\ln(1/w^2)-Kk-3)$. Differentiating the two terms at $T,T+i$ gives the first identity and
$\partial_{ii}\mathcal F=-2\pi_i c_i$. Jensen and (1) prove the bound on the **unweighted** pivotal probability under the other biased bits, even if $u_i$ is very small.

For all $t\ne0$ with $|x_i+t|\le1$ we also have
$$
       K\le3+\mathbb E_i
           \int_0^1 2(1-s)\ln|R+st|^2\,ds .                      \tag{3}
$$
Indeed the expression on the right minus $K$ equals
$-\mathcal F(x+t e_i)/(\pi_i t^2)$ by integrating the second derivative and using the first derivative zero. A crossing of a coefficient through zero has an integrable logarithmic singularity and continuous first derivative. Endpoints follow by the same calculation. This is a necessary bound in **both** directions, not just an infinitesimal test.

There is an additional matrix restriction. Let $H$ be half the Hessian of $\mathcal F$. Its diagonal is $-\pi_i c_i$. For $i\ne j$, put $t_i=x_i/u_i$, $z_{i,S}=b_{S+i}/b_S$ if $i\notin S$. Then
$$
   H_{ij}=\sum_{S:p_S>0}p_S
      \begin{cases}
       (A_S-3)z_{i,S}z_{j,S}+(A_S-1)b_{S+i+j}/b_S &i,j\notin S,\\
       -2t_i(A_S-1) z_{j,S} & i\in S,\ j\notin S,\\
       -2t_j(A_S-1) z_{i,S} & j\in S,\ i\notin S,\\
       2t_i t_j A_S & i,j\in S .
      \end{cases}                                                \tag{4}
$$
Indeed a derivative on an included site differentiates only $u_S$ with multiplier $-2t_i$. Each missing site differentiates the polynomial amplitude. This proves the four cases. Hence the matrix with entries $-\sqrt{u_i u_j}H_{ij}$ is positive semidefinite.

## 3. Total trace

For the label $S\sim p$ let $\theta_i=\Pr(i\in S\mid S\setminus\{i\})$, using the full unconditional law in the conditional probability. Put
$$
      \mathcal D=H(p)-\sum_i H(S_i\mid S_{-i}),\qquad
      \mathcal B=\sum_i\mathbb E[-\ln(1-\theta_i)] .
$$
Here $S_i$ denotes membership. Downward closure prevents $\theta_i=1$ on any positive conditioning event. Then
$$
   \boxed{\displaystyle
       \sum_i v_i c_i=3 I-\mathcal D-\mathcal B,\qquad
                     0\le\mathcal D\le2I .}                       \tag{5}
$$
Indeed $R^2=u_i(1-\theta_i)/\theta_i$ on the marked law. For each pair,
$\theta\ln((1-\theta)/\theta)=h(\theta)+\ln(1-\theta)$ with continuous value at zero. Sum and use $G=H(p)+\sum_i v_i\ln u_i=K I$. Finally $\mathcal B\ge I$ by $-\ln(1-t)\ge t$, and $\mathcal D\ge0$ by the chain rule. In particular the matrix in §2 has trace at most $2I$. Without the first-order and matrix equations, low dual total correlation alone was already a necessary condition in [the fair test](../upper/RELAXATION.md).

It would suffice to bound $\mathbb E_{\rm mark}\ln R^2$ from above uniformly on these interior maxima. Here the mark chooses $i$ with probability $v_i/I$, then uses $\nu_i$. By (2) and (5), the average lies between $K-3$ and $K-1$. This relation identifies the size of the missing estimate. A uniform bound for all product-biased signs with no maximality hypothesis is not established here.

## 4. Strict one-variable curvature and probability deficits

The secant test in fact makes $c_i$ strictly positive. Put $t=\min(1-|x_i|,\min_{\nu_i(T)>0}|R(T)|)>0$. Average (3) at $t,-t$. Subtract $3+\mathbb E_i\ln R^2$ from both sides. Since $\ln(1-z)\le-z$ and $\int_0^1 2(1-s)s^2\,ds=1/6$,
$$
   c_i\ge-\mathbb E_i\int_0^1 2(1-s)\ln(1-s^2t^2/R^2)\,ds
           \ge \frac{t^2}6\mathbb E_i R^{-2}>0 .
$$
The possible endpoint logarithm is integrable. Thus a flat second derivative in a single essential bias is impossible. No uniform lower bound on $t$ is claimed.

Define $\nu_i^0(T)=p_T/(1-v_i)$ for labels omitting $i$, and put $U=\sum_i u_i$, $\alpha_i=v_i/I$, $\gamma_i=u_i/U$. Support closure ensures $\nu_i\ll\nu_i^0$ and $v_i<1$. The exact slack in the Jensen estimate used in (2) is
$$
       D_i={\rm KL}(\nu_i\Vert\nu_i^0)
              =\ln((1-v_i)/\pi_i)-\mathbb E_i\ln R^2 .
$$
This is the definition of divergence after dividing the two probabilities. Consequently
$$
 K=3+\ln(U/I)-{\rm KL}(\alpha\Vert\gamma)
             -\sum_i\alpha_i [D_i+c_i-\ln(1-v_i)] .
$$
Indeed $\pi_i=v_i/u_i$ and the weighted sum of $\ln(1/\pi_i)$ is $\ln(U/I)-{\rm KL}(\alpha\Vert\gamma)$. Every subtracted term is nonnegative. The dimension-dependent term can grow, so the identity is not a uniform estimate. Also $|b_{\{i\}}|\le\pi_i$ as a mean of the signed derivative. By (2) the mass on singletons is at most $e^{3-K}I$, hence $I\ge 2(1-p_\emptyset)/(1+e^{3-K})$ by degree counting.
