# An exact comparison using imaginary powers and Boolean level sets

All entropies in this folder use natural logs. Let $C$ denote the optimal ratio $H(f)/I(f)$ of Boolean signs over all finite fair cubes, possibly infinite. Walsh coefficients are expectation normalized. For nonnegative $g$ on $n$ bits with $\mathbb E g^2=1$, set
$$
 \psi_t(x)=g(x)e^{it\ln g(x)},\quad
 p_t(S)=|\widehat{\psi_t}(S)|^2,\quad
 B=\mathbb E[g^2\ln g^2],\quad
 J=\frac14\sum_i\mathbb E|g(x)^2-g(x+e_i)^2|.
$$
Zero entries stay zero. Let $T$ have the standard Cauchy density $1/[\pi(1+t^2)]$. The following equality retains the same unknown constant:
$$
 \boxed{\displaystyle
      C=\sup_{n,g:\, J>0}\frac{\mathbb E_T H(p_T)+B}{J}.}          \tag{1}
$$
There is also a finite-product estimate with an additive error given below. None of these identities proves $C<\infty$.

## 1. A shared spectral law

For $u\ge0$ take $A_u=\{g^2>u\}$, $\mu_u=\Pr(A_u)$ and use the probability density $\mu_u\,du$ for $U$. Indeed $\int\mu_u\,du=1$. Ignore zero-probability rows. The normalized squared spectrum of the indicator is $\sigma_u(S)=\widehat{\mathbf1_{A_u}}(S)^2/\mu_u$. Then
$$
           \mathbb E_U\sigma_U(S)=\mathbb E_T p_T(S)=:P(S),
        \qquad \mathbb E_P|S|=J .                                \tag{2}
$$
For the first identity the kernel in the two spatial variables $x,y$ is
$$
 \int_0^\infty \mathbf1_{A_u}(x)\mathbf1_{A_u}(y)\,du
     =\min(g(x)^2,g(y)^2)
     =\mathbb E_T\psi_T(x)\overline{\psi_T(y)} .
$$
For positive entries the right side uses $\mathbb E e^{iTz}=e^{-|z|}$. One verification is to integrate $e^{itz}/[\pi(1+t^2)]$ on a semicircle in the upper half-plane for $z\ge0$. The circular integral tends to zero since the exponential has modulus at most one and the rational factor is $O(|t|^{-2})$. The sole enclosed pole at $i$ gives $e^{-z}$. Reflection treats $z<0$. The second equality in (2) follows from Parseval for half-differences and the identity $\int|\mathbf1_{A_u}(x)-\mathbf1_{A_u}(y)|^2\,du=|g(x)^2-g(y)^2|$.

Draw $X$ with probability $2^{-n}g^2$. Given $X$, draw $U$ uniformly from $(0,g(X)^2)$. This gives the prescribed density and makes $X$ uniform in $A_U$ conditionally. Put $b_u=-\ln\mu_u$. Comparing the spatial entropies gives
$$
                 \mathbb E_U b_U=B+\mathsf I(X;U).
$$
Write $\mathsf I$ for mutual information. Use two separate joint laws for a label $S$ with marginal $P$, given $U$ by $\sigma_U$ or given $T$ by $p_T$. There is no need to couple these two conditional experiments. Put
$$
   F(g)=\mathbb E_T H(p_T)+B,\quad
   L(g)=\mathbb E_U[H(\sigma_U)+b_U].
$$
By subtraction of the two conditional entropies,
$$
       L(g)-F(g)=\mathsf I(S;T)+\mathsf I(X;U)-\mathsf I(S;U).
                                                                  \tag{3}
$$
This signed term cannot simply be replaced by zero at one copy.

## 2. Finite products and the optimum

Let $g^{\otimes m}$ denote the product of $m$ independent copies. Use a single common phase $T$ on all copies. Both $F$ and $J$ multiply by $m$ since conditional on $T$ the spectral law is a product, and the other squared factors have mean one. In (3) each of $\mathsf I(S;U)$ and $\mathsf I(X;U)$ is at most $a\ln(m+1)$ where $a$ counts distinct positive values of $g$. Indeed $U$ need only specify which level set of the product is used and the multiplicities of the $a$ values allow at most $(m+1)^a$ positive levels. The type counts of the ordered $m$ Fourier labels are sufficient for $T$ since given these counts all orders are equally likely for every $t$ of positive likelihood. Hence $\mathsf I(S;T)\le 2^n\ln(m+1)$. This proves
$$
       -a\ln(m+1)\le L(g^{\otimes m})-mF(g)
                        \le (a+2^n)\ln(m+1).                     \tag{4}
$$
The limit is for each fixed original function. [An alternative estimate](UNCERTAINTY.md) has a lower error independent even of the number of levels.

For any nonempty set $A$ of density $\mu$, write $b=-\ln\mu$, $w$ the mean degree of $\sigma_A$. The [indicator identity](../vector/INDICATORS.md), converted to nats, gives $H(\sigma_A)+b\le C w$. It follows by turning large independent powers of the set into signs. Conversely the two sign classes form a partition whose cell entropies and energies give an upper estimate on the sign ratio. These statements include the full set with both sides zero for finite $C$. If $C$ is finite apply this comparison to the level sets of the product, whose average $w$ is $mJ$, divide (4) by $m$ and let $m$ increase. This proves $F(g)\le C J$. Conversely $g=\mathbf1_A/\sqrt\mu$ has $F(g)=H(\sigma_A)+b$, $J=w$. Such inputs give the reverse inequality even if the supremum is infinite. For $J=0$ connectedness and normalization give $g=1$, so both costs vanish.

## 3. A finite conversion

At each $m$ with $J>0$, one of the nontrivial level sets has ratio at least
$$
                \frac{F(g)}J-\frac{\min\{1,a\ln(m+1)\}}{mJ}.
$$
This follows from the stronger lower bound in [UNCERTAINTY](UNCERTAINTY.md), (4) and averaging with the actual level-set energy weights. The error is additive in the numerator before division. A proposed sequence of $g$ with unbounded ratio would give a disproof via this argument, provided the actual **phase-averaged entropy** could be proved large relative to $J$. The entropy of the averaged law gives an upper bound on the needed entropy and cannot serve on its own as a lower bound.
