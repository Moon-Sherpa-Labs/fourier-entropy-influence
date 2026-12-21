# Tests and estimates at parameter one half

Use the [moment notation](MOMENTS.md), with nonempty Fourier labels and $I=\sum |S|p_S$. There are three different questions at $\theta=1/2$. This note proves a bound on each fixed level, disproves the version weighted by the full degree, and leaves open a bound over all levels with no weight.

## 1. A fixed-level estimate

For every integer $d\ge1$, a finite $C_d$ exists such that
$$
              \sum_{|S|=d} p_S^{\,1-1/(2d)}\le C_d I .              \tag{1}
$$
The growth of the supplied $C_d$ is exponential. We have no summable estimate in $d$ from this argument. At $d=1$ use $|\widehat f(\{i\})|\le I_i$ to get $C_1=1$, sharp on a dictator.

We first need a bound for arbitrary groups of rare coordinates. Fix $d\ge2$, $\tau>0$ and an arbitrary collection $\mathcal A$ of level-$d$ labels, each containing a coordinate $i$ with $\mu_i=I_i\le\tau$. Let $q=\sum_{\mathcal A}p_S$. Define
$$
         B_d=15^{8(d-1)}+2(d-1)3^{d-1}15^{4(d-1)} .
$$
Then
$$
                  q\le4 B_d^{1/5}(\tau I)^{4/5}.                  \tag{2}
$$
Here and below the case $q=0$ is immediate. Assign each label in $\mathcal A$ to just one such $i$. On sign inputs put
$$
 g_i=\sum_{S\text{ assigned to }i}\widehat f(S)\chi_{S\setminus\{i\}},
 \qquad c_i=\|g_i\|_2,\qquad
 \sum_i c_i^2=q .
$$
Each $g_i$ ignores $i$. For $T\ge1$ clip $g_i$ pointwise to $[-Tc_i,Tc_i]$, writing the clipped part as $h_i$ and the residual as $r_i=g_i-h_i$. Skip zero $c_i$. The signed derivative $D_i f$ on the other bits has mean absolute value $\mu_i$. Thus
$$
 \begin{aligned}
 q&=\langle f,\sum_i \chi_i g_i\rangle\\
  &\le T\sum_{i:c_i>0}\mu_i c_i
             +\left\|\sum_i\chi_i r_i\right\|_2
   \le T\sqrt{\tau I q}+\left\|\sum_i\chi_i r_i\right\|_2 .
 \end{aligned}                                                     \tag{3}
$$
The last step uses $\sum_{i:c_i>0}\mu_i^2\le\tau I$.

**The residual.** For any functions $r_i$ ignoring their own bits, Cauchy–Schwarz at each frequency gives
$$
 \left\|\sum_i\chi_i r_i\right\|_2^2
 \le\sum_S |S|\sum_{i\in S}\widehat r_i(S\setminus\{i\})^2
 =\sum_i\left(\|r_i\|_2^2+\sum_j\|D_j r_i\|_2^2\right).
$$
The degree of $r_i$ can be large. To estimate its energy use the Lipschitz property of the scalar residual map and its vanishing on the clipping interval. Let $U_i=\{|g_i|>Tc_i\}$. We use
$$
             \|w\|_{2k}^2\le\sum_S (2k-1)^{|S|}\widehat w(S)^2
$$
for integer $k\ge1$. For a proof expand $(a+\chi_i b)^{2k}$, integrate out $i$, and apply Hölder to each mixed term. The result is at most $(\|a\|_{2k}^2+(2k-1)\|b\|_{2k}^2)^k$ since
$\binom{2k}{2j}/\binom{k}{j}=\prod_{\ell=0}^{j-1}(2k-2\ell-1)/(2\ell+1)\le(2k-1)^j$. Induct on the number of bits, starting at constants.

Consequently $\Pr(U_i)\le15^{8(d-1)}T^{-16}$ and
$\|r_i\|_2^2\le15^{8(d-1)}c_i^2 T^{-14}$ by bounding $g_i^2$ on $U_i$ with its sixteenth power divided by $(Tc_i)^{14}$. A half-difference of $r_i$ is zero unless at least one endpoint is in $U_i$. Its magnitude is at most that of the corresponding half-difference of $g_i$. Hence
$$
   \|D_j r_i\|_2^2
   \le \|D_j g_i\|_4^2\sqrt{2\Pr(U_i)}
   \le 2\cdot3^{d-1}15^{4(d-1)}T^{-8}\|D_j g_i\|_2^2 .
$$
Summing uses $\sum_j\|D_j g_i\|_2^2=(d-1)c_i^2$ by homogeneity. Thus the norm in (3) is at most $\sqrt{B_d q}/T^4$. When $\tau I<B_d$, take $T=(B_d/(\tau I))^{1/10}$ and divide by $\sqrt q$ to prove (2). Otherwise (2) holds since $q\le1$.

**Converting (2) to (1).** Suppose $I>0$, fix $w\ge1$, and consider the mass of level-$d$ labels with $p_S^{-1/(2d)}\ge I w$. Use threshold $\tau=w^{-4/3}/I$. Those meeting a coordinate with influence at most $\tau$ contribute at most $4 B_d^{1/5}w^{-16/15}$ by (2). All other labels use only the at most $I/\tau$ remaining coordinates. Each has mass at most $(I w)^{-2d}$, so their sum is at most $w^{-2d/3}\le w^{-4/3}$. Integrate these two bounds from $w=1$ to infinity and use probability at most one below $w=1$. This yields
$$
                      C_d=4+60 B_d^{1/5}
$$
in (1). Using only eighth moments in the same calculation would give the exponent $2/3$ in (2). At $d=2$ the two required decay powers could then both reach one, which is insufficient for this integral. This is why the proof uses a higher moment.

## 2. Failure with a full degree weight at the same parameter

Let $f$ be majority on $N=2k+1$ bits. As calculated in [MOMENTS](MOMENTS.md), $I=N u_k$ with $u_j=\binom{2j}j/4^j$, and the level $d=2j+1$ has mass
$W_d=(N/d)u_k u_j u_{k-j}$ uniformly divided among $\binom Nd$ labels. At $\theta=1/2$ the weighted sum on that level is
$$
       d W_d\left(\binom Nd/W_d\right)^{1/(2d)}
          \ge d W_d\sqrt{N/d} .
$$
This uses $W_d\le1$ and $\binom Nd\ge(N/d)^d$ by multiplying the individual ratios $(N-i)/(d-i)$ for $0\le i<d$. Dividing by $I$, the lower bound equals $u_j u_{k-j}\sqrt{N/(2j+1)}$. For $1\le j\le k/2$ it is at least $1/(6j)$ by $u_j\ge1/(2\sqrt j)$, $2j+1\le3j$ and $N\ge2k$. The sum therefore diverges at least logarithmically, while the ordinary FEI ratio of these majorities is bounded as shown in MOMENTS.

Consequently the full degree weight cannot be obtained at $\theta=1/2$. For smaller $\theta$ this calculation does not establish a divergence. The unweighted endpoint is also unaffected by this counterexample.

## 3. A failed stronger estimate using a single derivative

An attempted route was to choose a uniformly random member of a nonempty spectral label and bound the residual entropy on its derivative separately by its mass. The proposed estimate for each signed derivative $u$ was
$$
    \sum_T\frac{\widehat u(T)^2}{|T|+1}\ln(1/\widehat u(T)^2)
                             \le K\|u\|_2^2 .
$$
Terms with zero coefficient are omitted. It fails even with $\|u\|_2=1$. Take $g(z,x)=z f(x)$ on sign inputs, with $f$ the majority above, and take the derivative in $z$. Now $u=f$, and the singleton terms alone contribute $(N u_k^2/2)\ln(1/u_k^2)$, which diverges. This addresses the single-derivative hypothesis only. The influence of the other directions of $g$ grows with $k$ and cannot be ignored.
