# A rate comparison with a bounded total error

Use [INTEGRAL](INTEGRAL.md), $H,I$ in nats and flip units respectively. For a nonnegative vector of observation times $\boldsymbol t$, let $W(\boldsymbol t)$ denote the information revealed about the Walsh label by keeping every occupied site and each unoccupied site $i$ independently with probability $e^{-t_i}$. This is [the earlier shrinking-set channel](../channels/NOISE.md) with a separate time per coordinate. Put $V_i=\partial_i W$, $V(t)=\sum_i V_i(t\mathbf1)$. Take independent exponential variables $U_j$ of mean four. Define the smoothed function
$$
                 G_*(\boldsymbol t)=\mathbb E_U G(\boldsymbol t+U).
$$
**Theorem.** For every sign, every coordinate and every nonnegative vector of times,
$$
            0\le \partial_i G_*(\boldsymbol t)\le V_i(\boldsymbol t).
                                                                    \tag{1}
$$
In particular for increasing paths from zero to infinity in every coordinate, the total error is bounded independently of the path,
$$
      \sum_i\int (V_i-\partial_i G_*)\,dt_i
                     =G_*(0)\le4I .                                \tag{2}
$$
The integral is over any piecewise smooth such path. One may sum the absolute errors of integrated rates on disjoint intervals or keep only selected coordinates, with the same bound. For the common time path write $R_*(t)=\sum_i\partial_i G_*(t\mathbf1)$. Thus $H=G_*(0)+\int_0^\infty R_*(t)\,dt$. Neither (1) nor (2) bounds this latter integral.

## 1. Averaging a scalar function

Write $L=\ln 2$ and define, with continuous values at zero,
$$
 J(r)=r\ln(1+1/r)=\int_0^1\frac{r}{r+x}\,dx,\qquad
 F(r)=\tfrac14\int_0^1 w^{-3/4}\Phi(\sqrt{rw})\,dw .
$$
The integral for $F$ averages over $w=e^{-U_i}$. We need
$$
           0\le F(r)\le J(r),\qquad
           F(r)\le \tfrac45\min(1,r)+\tfrac15 J(r).               \tag{3}
$$
For $0<r\le1$ the scalar bound in INTEGRAL gives
$$
     F(r)\le r\left(\tfrac{14}{25}+\tfrac15\ln(1/r)\right),
       \qquad J(r)\ge r\left(L+\tfrac12\ln(1/r)\right).
$$
For the first use $\mathbb E w=1/5$, $\mathbb E[w\ln(1/w)]=4/25$. The second follows from the arithmetic-geometric mean inequality. Together these prove $F\le J$. For the other claim use also the direct lower bound $J(r)/r=\ln(1+1/r)\ge\ln(1/r)$. This gives
$$
    \tfrac45 r+\tfrac15 J(r)-F(r)\ge (\tfrac45-\tfrac{14}{25})r
             =\tfrac6{25}r>0 .
$$
The arithmetic-geometric mean estimate by itself is insufficient for this last step. See [the retained omission](FAILURES.md).

For $r\ge1$ the positive series in INTEGRAL gives
$\Phi(\sqrt r)-1\le(2L-1)/r$. Split the integral at $w=1/r$ to obtain
$$
   1-F(r)\ge r^{-1/4}
        \left(1-\tfrac{14}{25}-(2L-1)/3\right)
                   \ge \tfrac{31}{100}r^{-1/4}.                   \tag{4}
$$
Here $0.693<L<0.694$ follows for example by summing through degree seven in the positive series for $2\operatorname{atanh}(1/3)$ and bounding the rest geometrically. Also
$$
 D(r):=r J'(r)=\int_0^1\frac{rx}{(r+x)^2}\,dx
                         =J(r)-\frac{r}{1+r}\ge (1-J(r))/2
                  \qquad (r\ge1).
$$
Integrating the logarithmic derivative gives $1-J(r)\le (1-L)r^{-1/2}$. This proves the first comparison and hence the second on $r\ge1$.

## 2. Two different averages

For the moment fix the other times $\boldsymbol s_{-i}$. At those times sample the independent mask $D_{-i}$ of INTEGRAL. Given that mask $y$, put $A=A_i(Z_{-i})$, $B=B_i(Z_{-i})$ and $\alpha=\mathbb E_X A^2,\ \beta=\mathbb E_X B^2$. Here $X$ is still the vector of fair signs. Set $q=e^{-t_i}$ and use the perspectives
$$
  r=q A^2/B^2,\qquad \bar r=q\alpha/\beta .
$$
Ignore zero denominators in terms multiplied by $B^2$ or $\beta$. In particular $B^2F(r)$ and $B^2J(r)$ are zero at $B=0$ even if $A\ne0$.

The derivative of $G$ averaged in the **single** time offset $U_i$ is
$\mathbb E_y\mathbb E_X B^2 F(r)$ by INTEGRAL. The ordinary information derivative at time $t_i$ with the given other times is $\mathbb E_y\beta J(\bar r)$. Indeed $y$ has output probability $\Pr(D_{-i}=y)(\alpha+\beta)$ and conditional occupancy probability $\beta/(\alpha+\beta)$ by Parseval. Apply the single-site derivative in [NOISE §1](../channels/NOISE.md). Therefore
$$
 \mathbb E_X B^2F(r)\le\mathbb E_X B^2J(r)\le\beta J(\bar r).
                                                                    \tag{5}
$$
For the second step, $J$ is increasing and concave. Under weights $B^2/\beta$ the mean of $r$ is at most $\bar r$, allowing zeros of $B$.

Finally take $s_j=t_j+U_j$ for $j\ne i$. Increasing any other time can only decrease $V_i$. Indeed at the later times the other outputs are more informative, since one can reinsert independent extras to recover the earlier output channel. Including the same observation on site $i$, the conditional mean of its posterior at the finer observation, given the coarser one, is the coarser posterior. Jensen for $\eta(1-\pi_i)$ proves the assertion, including a deterministic channel at time zero. This proves (1). Derivatives may be averaged because they are bounded by $2\mu_i$ for $G$ and $\mu_i$ for $W$.

Since $G(0)=0$ and $0\le G\le W\le\sum_i t_i\mu_i$ by INTEGRAL, $0\le G_*(0)\le4I$. At infinity both functions have limit $H$ by bounded convergence. Integrate (1) to get (2). In fact on every time vector the difference $G_*-W$ lies in $[0,4I]$, decreasing along every increasing path. This last statement concerns the **averaged shifted** $G$. The unshifted $G$ lies below $W$.

## 3. Why a shift matters

At a fixed history one cannot replace $F$ by $\Phi(\sqrt r)$ in (3). For example $\Phi(1)=2\ln2$ and $J(1)=\ln2$. Even a comparison of the full rates fails. On a square with one exceptional point at $(+1,+1)$ the coefficients in mask order are $(1,-1,-1,-1)/2$. Take common time $t=\ln4$. For either tested site the other $Z$ takes $0,2,-2$ with probabilities $3/4,1/8,1/8$, and $A=(1-Z)/2,\ B=-(1+Z)/2$. Thus the summed rate for $G$ is
$$
       \tfrac38\Phi(1/2)+\tfrac9{16}\Phi(1/6)+\tfrac1{16}\Phi(3/2)
                    =\frac{7\ln7+10\ln5}{64}.
$$
The spectral bits are independent and fair, giving $V=J(1/4)=(\ln5)/4$. The former is strictly larger since $7^7>5^6$. The [numerical test](real_checks.py) also differentiates the finite mask sum directly.
