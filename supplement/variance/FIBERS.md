# The cost of one conditioned Fourier law

The [variance comparison](BONUS.md) identifies a natural sharp denominator for conditioning on a fixed set of Fourier bits. It is the minimum possible full input cost in the remaining directions. [The oscillating examples](WAVES.md) show why substituting just the first moment inside that conditioned law fails, even for an event of constant probability.

## 1. Definition and best extension

A sign $F(y,x)$ has $k$ control bits $y$ and $n$ data bits $x$, all fair and independent. For an exact control label $A\subseteq[k]$, put
$$
 u(x)=\mathbb E_y F(y,x)\chi_A(y),\quad
 \mu=\mathbb E u^2,\quad w=\frac{\sum_T |T|\widehat u(T)^2}{\mu},
 \quad p^u_T=\widehat u(T)^2/\mu .
$$
Use $w,p^u$ only when $\mu>0$. The Fourier coefficient at $(A,T)$ is precisely $\widehat u(T)$. Thus $\mu$ is the probability of the event $S_y=A$ under the Boolean Fourier law and $w$ is its conditional mean data degree. The conditional full mean degree is $w+|A|$. For $A=[k]$ this $u$ is the signed $k$-face derivative used in [earlier work](../upper/DERIVATIVES.md), here applied to the actual sign. For a proper subset the averaging also fixes the omitted control frequencies to zero.

Write $I_x(F)$ for the sum of data flip probabilities. For every such $u$,
$$
          W(u):=\mu w=\tfrac14\sum_i\mathbb E(u(x)-u(x^{(i)}))^2
                \le J(u)\le I_x(F).                                \tag{1}
$$
At $\mu=0$ set $W=0$. The first step uses $|\Delta u|\le2$, the second the triangle inequality in the average over controls. More precisely the nonnegative edge contributions to $J-W$ are $|\Delta u|(2-|\Delta u|)/4$ in the ordered input average. For the other difference let $r_+,r_-$ be the fractions of controls with $(F(y,x)-F(y,x^{(i)}))\chi_A(y)/2$ equal to $+1,-1$ respectively. The edge contribution to $I_x-J$ is $2\min(r_+,r_-)$.

Every table $u$ taking values in $\{-1,-1+2^{1-k},\ldots,1\}$ is attainable for any $A$ and these are exactly the possible values. Put $N=2^k$, $m(x)=N(1+u(x))/2$, regard $y$ as an integer from zero to $N-1$, and define
$$
       G(y,x)=2\mathbf1_{\{y<m(x)\}}-1,\qquad F=\chi_A(y)G.
$$
Now $\mathbb E_y F\chi_A=u$. For any two data vertices the threshold sections are nested, so exactly $|m(x)-m(x')|$ controls disagree. Hence $I_x(F)=J(u)$ and this is the minimum over all extensions of the given table. This includes $k=0$ with the grid $\{-1,1\}$.

Consequently for $c=1/\ln 2$ and $b_2$ in BONUS,
$$
       \mu H(p^u)+(b_2-c)V(u)\le P_{b_2}(u)
                   \le C_*J(u)\le C_*I_x(F)                        \tag{2}
$$
when $C_*$ is finite. Both ratios with numerator $\mu H(p^u)$ and either denominator $J$ or $I_x$ have supremum $C_*$, allowing infinity. Indeed take $F=\chi_A f$ for any data sign $f$. For the upper direction use (2). At zero cost $u$ is constant and its entropy term is zero. This conclusion is for one event. Summing (2) over $A$ with the same budget for each one would lose a factor up to $2^k$.

## 2. The rest of the control spectrum of the minimum-cost extension

The threshold construction has a further uniform property. Index the control positions starting with the **most** significant at index 1. Flipping position $j$ changes a threshold only on pairs straddling that threshold, each pair at separation $2^{k-j}$. At most $2^{k-j}$ pairs straddle it, giving
$$
   I_{y_j}(G)\le2^{1-j},\qquad
   I_y(G)\le2,\qquad |I_y(F)-|A||\le2 .                            \tag{3}
$$
Multiplication by $\chi_A$ translates the control frequencies, leaving the data labels unchanged. Thus it preserves entropy and complements the membership probabilities on $A$. The Fourier control marginal has entropy at most
$$
 B_0=1+\sum_{j\ge2}2^{1-j}(j-1+c)=3+c ,
$$
using subadditivity, monotonicity of binary entropy through $1/2$ and $h_2(t)\le t(\log_2(1/t)+c)$. The same holds for $F$. The first control term can be omitted if there are no controls.

Let $g_y(x)=G(y,x)$ and let $S_x$ be the data Fourier label. The exact mean of the laws of $g_y$ is the data marginal of $G$ by Parseval on $y$. Therefore $H(S_x)\ge\mathbb E_y H(g_y)$. For an upper comparison, in the joint law of $y,T$ of masses $2^{-k}\widehat g_y(T)^2$, the mutual information is
$$
       \sum_T \mathbb E_y b_T(y)^2\log_2
                       \frac{b_T(y)^2}{\mathbb E_y b_T(y)^2},
                 \qquad b_T(y)=\widehat g_y(T).
$$
Ignore zero weights. The two-point logarithmic Sobolev calculation in [THINNING §2](../smoothing/THINNING.md) bounds this by $2c\sum_T W_y(b_T)=2c I_y(G)\le4c$ using Parseval on the data. Combining with (3) gives
$$
 \boxed{\quad
   \mathbb E_y H(g_y)\le H(F)
       \le\mathbb E_y H(g_y)+3+5c.\quad}                           \tag{4}
$$
If $C_*$ is finite, the upper bound improves to
$$
          H(F)\le C_*J(u)-(b_2-c)\mathbb E_y V(g_y)+3+5c
$$
by the sign comparison. The additive error in (4) does not depend on the precision $k$ or the dimension. Equation (4) itself does not assume FEI. It uses the ordered threshold construction and need not hold on a general extension. For example one may take $F(y,x)$ independent of $x$ with arbitrarily large control entropy, by multiplying independent copies of a two-bit point flip. All data sections then have entropy zero.

## 3. Why summing one-event estimates can waste the entire bound

Let $k\ge1$, $N=2^k$, and use $N$ data signs $x_z$. Set $F(y,x)=x_y$. It has $I_x(F)=1$. For every control label $A$,
$$
           u_A(x)=N^{-1}\sum_z\chi_A(z)x_z,\quad
           J(u_A)=1,\quad W(u_A)=\mu_A=1/N,\quad
           H(p^{u_A})=k .
$$
Here $\Delta_i u_A$ has magnitude $2/N$ on every oriented edge in its direction. All $N$ inequalities $J(u_A)\le I_x(F)$ are equalities simultaneously. The summed entropy $\sum_A\mu_A H(p^{u_A})=k$ cannot be covered by a fixed multiple of $I_x$ alone. Each control flip changes which independent data sign is read, so $I_y=k/2$. The full Fourier law is uniform on $N^2$ labels of the form $(A,\{z\})$, giving $H(F)=2k$ and $H(F)/I(F)=2k/(1+k/2)<4$. The mechanism in [WAVES](WAVES.md) instead makes a single conditional entropy large per unit of its own quadratic energy.
