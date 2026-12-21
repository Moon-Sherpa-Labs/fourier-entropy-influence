# Matching lower estimate using a symmetric grid table

Continue with [FIBERS](FIBERS.md). Let $N=\ln n$, $L=\ln2$ and put
$$
   d_0=N^2/(2L),\qquad p=d_0/n,\qquad w_0=N^{3/4},\quad
   m=1+\left\lceil(N/2+4w_0)/L\right\rceil .
$$
All asymptotic statements concern sufficiently large $n$, in particular $p<1/4$. Use uniform input signs $x_i$. Let
$$
   U(x)=\prod_{i=1}^n(\sqrt{1-p}+x_i\sqrt p),\qquad
   v(x)=\ln U(x)^2,\qquad
   a=e^{-d_0-w_0}.
$$
Here $U(x)$ is an amplitude, distinct from the fixed set of sites in FIBERS. Define the twice continuously differentiable cutoff $\phi(t)=(1-t^2)_+^3$ and
$$
    B(x)=a U(x)\phi\big((v(x)-2d_0)/w_0\big).
$$
Round to nearest grid point of $\delta\mathbb Z$ with $\delta=2^{1-m}$, calling the resulting table $g$. Use the same rounding at each occurrence of the same value. It is nonnegative, symmetric, and at most one since $B\le e^{-w_0/2}$. The construction needs **both** the lower and upper cutoffs. A product with no upper cutoff can be much larger than one. An error estimate of order $n\delta^2$ with no factor for rarity of the band would also be insufficient.

## 1. Mass in the band

Under density $U^2$ the inputs are independent with mean $\rho=2\sqrt{p(1-p)}$. We have $\mathbb E U^2=1$ under uniform inputs and
$$
 v(x)=\tfrac n2\ln(1-\rho^2)+\operatorname{atanh}(\rho)\sum_i x_i .
$$
The mean of $v$ under the new law is $2d_0+O(np^2)=2d_0+o(1)$ by the log series. Under this law, both the band $|v-2d_0|\le w_0$ and the narrower band with half this width have probabilities comparable to $w_0/\sqrt{d_0}$. The same upper estimate holds on doubling the width.

Here are details for the binomial comparison. The number of positive signs has parameter $r=(1+\rho)/2\in[1/3,2/3]$ eventually. Its mean is $nr$ and variance at most $n/4$. At least $3/4$ of the mass lies within $\sqrt n$ of $nr$, giving a point of probability at least a constant times $1/\sqrt n$ there. For any adjacent integer positions within $2\sqrt n$ of $nr$, the ratio $(n-j)r/((j+1)(1-r))$ is $1+O(1/\sqrt n)$, uniformly bounded away from zero for large $n$. Multiplying over that window shows all its masses are comparable. Summing at least $\sqrt n$ of them gives the matching upper bound. The bands considered here have $\Theta(w_0/\sqrt p)$ integer positions, all within this window since $w_0=o(\sqrt{d_0})$. This proves the claim.

With $q_0=\mathbb E B^2$ we conclude
$$
  q_0\asymp a^2 w_0/\sqrt{d_0},\qquad
  \mathbb E[U^2\mathbf1_{|v-2d_0|\le2w_0}]=O(q_0/a^2).
                                                                    \tag{1}
$$
The lower bound uses a fixed positive lower bound on $\phi$ on the half-width band.

## 2. Concentration of Fourier degree before rounding

Let $\mathcal N$ multiply each Walsh coefficient by its degree. On the input side it is $\sum_i (\mathrm{Id}-\mathrm{flip}_i)/2$. We prove
$$
                  \|(\mathcal N-d_0)B\|_2=o(d_0\sqrt{q_0}).         \tag{2}
$$
Write $z=\sum x_i$. On the doubled band the displayed formula for $v$ gives
$$
            \sqrt p\,z=2d_0+O(w_0+np^2).
$$
Indeed the first term in $v$ is $-2d_0+O(np^2)$ and the coefficient of $z$ is $2\sqrt p(1+O(p))$. Also
$$
 \frac{\mathcal N U}{U}
 =\sum_i\frac{x_i\sqrt p}{\sqrt{1-p}+x_i\sqrt p}
 =\frac{\sqrt{p(1-p)}\,z-np}{1-2p}
 =d_0+O(w_0+np^2).
$$
For the cutoff, put $\lambda=\operatorname{atanh}(\rho)$ and $t=(v-2d_0)/w_0$. A flip changes $t$ by $-2\lambda x_i/w_0$. The extra term in $\mathcal N B/(aU)$ beyond $\phi(t)\mathcal N U/U$ is
$$
  \tfrac12\sum_i \frac{U(x^{(i)})}{U(x)}
                   [\phi(t)-\phi(t-2\lambda x_i/w_0)] .
$$
Taylor's formula with bounded second derivative bounds this by $O(d_0/w_0+d_0/w_0^2)$ in absolute value on the doubled band. Indeed the ratio is $1+O(\sqrt p)$ uniformly, so the linear sum has size at most $O((\sqrt p/w_0)(|z|+n\sqrt p))$, and the summed remainders are $O(np/w_0^2)$. Outside the doubled band all terms vanish for large $n$. These bounds divided by $d_0$ tend to zero. Use (1) to obtain (2).

Let $K$ denote degree under the normalized squared Walsh law of $B$. By Parseval, $\mathbb E(K/d_0-1)^2=o(1)$. In particular $d_B=\mathbb E K\sim d_0$. We need an estimate with the **actual mean** multiplying $\ln n$. Merely replacing it by $d_0(1+o(1))$ in that product could spoil the constant in (1) of FIBERS.

## 3. Keeping the entropy after rounding

First,
$$
       \mathbb E\ln\binom nK\ge d_B(N-\ln d_0+1)-o(d_0).             \tag{3}
$$
For $0\le k\le n/2$, the falling-factorial product and the integral bound on $\ln(k!)$ give
$$
           \ln\binom nk\ge k(N-\ln k+1)
                      -O(\ln(k+1)+k^2/n),
$$
with the usual zero convention. For $k>n/2$ the same inequality holds with a sufficiently large constant by nonnegativity and $N-\ln k\le\ln2$. The expected error is $o(d_0)$ by (2) and Jensen. Moreover $\mathbb E[K\ln(K/d_0)]=o(d_0)$, using $x-1\le x\ln x\le x(x-1)$ with $x=K/d_0$. This yields (3).

For the rounding error $e=g-B$ we have $|e|\le\delta/2$ on the band, zero outside. On the band $aU\ge e^{-3w_0/2}$. Since $\delta\le n^{-1/2}e^{-4w_0}$, (1) yields
$$
         \mathbb E e^2=O(q_0 n^{-1} e^{-5w_0}),\qquad
         W(e)=O(q_0 e^{-5w_0}),                                   \tag{4}
$$
where $W$ uses the ordinary degree multiplier. Thus $q=\mathbb E g^2\sim q_0$, $b=\ln(1/q)=2d_0+o(d_0)$ and $d=W(g)/q=d_B+o(1/N)$. The error in the unnormalized shell sum with multiplier $\ln\binom nk$ is at most
$$
             N[2\sqrt{W(B)W(e)}+W(e)]=o(q_0 d_0)
$$
by Cauchy–Schwarz since $\ln\binom nk\le kN$. The relative change in the normalizing mass is $O(n^{-1/2} e^{-5w_0/2})$. Symmetry of $g$ makes the law uniform within each occupied shell, so (3) and (4) give
$$
            H(\gamma)\ge d(N-\ln d_0+1)-o(d_0).
$$
No entropy-continuity estimate with a factor $n$ is needed.

Consequently
$$
 \frac{T_U}{W_U}\ge\frac{d}{d+m}
           [N-\ln d_0+3-o(1)]
       =N-2\ln N+\ln(2L)+2-o(1).
$$
In the last step $mN/d\to1$, so the division costs one unit at constant order. This proves the matching lower estimate. The [Boolean realization](REALIZATION.md) uses the same nonnegative table.
