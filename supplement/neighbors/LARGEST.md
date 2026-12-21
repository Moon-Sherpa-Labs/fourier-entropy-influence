# Bounding the largest deletion costs of each label

Use the [pair law](TAIL.md). Here the logarithm is **natural**, $\ln_+0=0$, and expressions with $[\ln 0-r]_+$ mean zero. Only $I>0$ needs the pair law. For each label $S$ let $J(S)$ be any subset of at most $k$ of its directions. It can be selected after looking at the entire function. For $0<\rho<1$ define
$$
        A_\rho=-\frac{(1+\rho)\ln\rho}{2(1-\rho)}.
$$
Then for every Boolean sign
$$
 \boxed{\displaystyle
   \sum_{S:p_S>0} p_S \sum_{i\in J(S)}
          \ln_+\frac{|a_{S-i}|}{|a_S|}
                \le \left(k A_\rho+\frac1{1-\rho}\right)I .}       \tag{1}
$$
In particular the largest $k$ costs are controlled with $k\ln3+3/2$ at $\rho=1/3$. Equation (1) gives a contribution to $I\mathbb E\ln_+ Z$, with **no** degree weight on the outer $p_S$. This handles all the nonzero logarithmic costs on [the address example](ADDRESS.md) with $k=1$.

## Directional estimate

Write $v_i=(f(+,x)-f(-,x))/2$ on the other bits and $\mu_i=I_i(f)$. Its Walsh coefficients are $a_{T+i}$ and its values are $0,\pm1$. For any relevant $i$ we have
$$
   \sum_T \rho^{|T|}a_{T+i}^2\le
          \|v_i\|_{1+\rho}^2=\mu_i^{2/(1+\rho)},\qquad
   \sum_T a_T^2=1-\mu_i .
$$
The first bound follows by the two-point induction in [SPLIT §2](../selection/SPLIT.md). Put $\alpha=1-\rho$. Hölder with weights $1-\alpha/2,\alpha/2$ gives
$$
 \begin{aligned}
 \mu_i\,\mathbb E\big[Z^\alpha
      \exp(-\alpha A_\rho(|S|-1))\mid i\big]
 &=\sum_T\big(\rho^{|T|}a_{T+i}^2\big)^{1-\alpha/2}
              (a_T^2)^{\alpha/2}\\
 &\le\mu_i(1-\mu_i)^{\alpha/2}.
 \end{aligned}                                                     \tag{2}
$$
Zero terms are omitted. Hence with $d=|S|$, at every relevant $i$ the probability that $\ln Z-A_\rho(d-1)>s$ is at most $\exp(-\alpha s)$ for $s\ge0$. Integrating and summing gives
$$
     \sum_{S:p_S>0}p_S\sum_{i\in S}
       [\ln Z_i(S)-A_\rho(d-1)]_+\le I/\alpha .                     \tag{3}
$$
Use (3) for the excess, then charge the baseline at most $k$ times at any nonempty label. In fact this baseline is at most $k A_\rho(I-\Pr(S\ne\emptyset))$. This proves (1) also for constant functions by empty sums.

One can replace $|T|$ in the first bound and thus $d-1$ in (2) and (3) by $|L_i T\mathbin{\triangle}C_i|$ for any fixed invertible binary linear map on the other labels and any fixed translation. An invertible linear input substitution permutes the coefficients by the inverse transpose on characters and multiplication by a character translates them. Both preserve the ternary property and the norm. The translation and map may depend on $i$ but must be fixed before sampling $T$. The baseline in (1) must then be recalculated.

## Necessary dependence on the degree

For the address example with $r$ address bits and any given data direction, $Z=2^{r/2}$ and $d-1$ is binomial with parameters $r+1,1/2$. Thus
$$
  \mathbb E[Z^\alpha e^{-\lambda(d-1)}\mid i]
       =2^{\alpha r/2}\big((1+e^{-\lambda})/2\big)^{r+1}.
$$
Any uniform estimate, conditional or averaged in $i$, requires $\lambda\ge-\ln(2^{1-\alpha/2}-1)$ since the probability of a data direction only decays as $1/(r+2)$. This lower bound is not claimed sharp. In (2) we have $\lambda=\alpha A_\rho$.

For the universal question define $R_k(f)$ as the left side of (1) with the **largest** $k$ costs omitted and all remaining costs included. A uniform bound for $R_k/I$ for any fixed $k$ would suffice by [TAIL (2)](TAIL.md) and (1). It is also necessary by TAIL (1). Using (3) naively on every term still pays up to $A_\rho\sum_S p_S d(d-1)$, which need not be $O(I)$. The bound does not by itself control the sum of the remaining costs.

## What tensor products rule out

In fact omitting the $k$ largest terms does **not change the all-dimension supremum** of $R_k(f)/I(f)$. Let $f$ be any fixed nonconstant sign, and $B$ the maximum $\ln_+ Z_i(S)$ on its finite support. Under a product of $m$ disjoint copies the spectrum is a product law. Deleting one bit changes just one factor, so every cost is at most $B$. The full expected sum multiplies by $m$ and the loss from the omission is at most $kB$. Divide by $mI(f)$ and send $m$ to infinity. This also works with $k=k(n)=o(n)$ in dimension $n$, or with $k=k(d)=o(d)$ depending on the observed degree. In the latter case use $\max_{d\le mn_0} k(d)=o(m)$ for fixed seed dimension $n_0$. Taking the supremum over seeds proves equality, allowing infinity.

This is a precise limitation of (1). Small total cost for a fixed number of exceptional directions can be useful on a particular family while leaving the worst remaining ratio unchanged. An argument that uses (1) only by dropping these terms needs some further input, for instance properties of an actual finite-dimensional maximizer that are destroyed by taking products.
