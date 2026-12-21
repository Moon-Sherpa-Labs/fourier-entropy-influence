# The replacement obstruction inside the previous windows

Use the [narrow window test](../spacings/PARITY.md) with selector length $a=\lceil\log_2 n\rceil$, information scale $L=2a\ln2$, width $w=L^{4/5}$ and error $\epsilon=e^{-\sqrt L}$. Its signs $f$ are balanced, have $|\widehat f([n])|=2^{-a}$, $I(f)\le L$ and satisfy both
$$
   \Pr\big(L\le-\ln p_f(S)\le L+w,\ \big||S|-I(f)\big|\le w\big)
                                    \ge1-\epsilon,\qquad
   \Pr\big(|s_f(X)-I(f)|\le w\big)\ge1-\epsilon .
$$
Here $s_f(X)$ counts sensitive sites and $S$ is sampled from $p_f(s)=\widehat f(s)^2$. Write $C=\sup H(f)/I(f)$ on nonconstant signs in all dimensions, in nats, possibly infinite. For a sign $g$ on the same cube $D_g$ is its random Fourier degree.

**Claim.** Fix $0<\rho_0\le1$ and $0<\alpha<1/10$. Set
$$
          k_0=\lfloor L/\ln L\rfloor,\qquad
          A_L=L^{\alpha/2}/(\ln L)^2 .
$$
Within the windows keep only those signs such that
$$
          \forall\,g\text{ a sign},\
          |\mathbb E fg|\ge\rho_0
           \quad\Longrightarrow\quad
                    \|D_g\|_{k_0}\ge L A_L .                     \tag{1}
$$
Then
$$
                \lim_{n\to\infty}\max_f L/I(f)=C,                \tag{2}
$$
with maximum zero on the empty set. One can also require $\lceil12D/R\rceil\ge k_0$ for $D=\lfloor I(f)+w\rfloor$ and $R=L/D$. Thus (1) applies to this latter order by monotonicity of probability norms.

## 1. Construction at each fixed seed

Fix a sign $b$ with $H_b/I_b>1$. There is such a sign, for example a two-bit sign exceptional at one input. Let
$$
       r=\lfloor L^\alpha\rfloor,\qquad
       \lambda=\lfloor L/(r\ln L)\rfloor,\qquad
       m=2^r\lambda .
$$
Use $m$ blocks of $r$ bits for the parity of point indicators $V=(-1)^Z$ of [BLOCKS](BLOCKS.md). The total influence $I_V=2r\lambda$ and entropy $H_V=(4\ln2+o(1))I_V$ are $o(L)$. Take
$$
       t=\left\lceil\frac{L+w/2-H_V}{H_b}\right\rceil
$$
copies of $b$ on disjoint inputs and a fresh parity bit $x$. On the $n-a$ nonselector bits use $F=x V\prod_{j=1}^t b_j$. Eventually there is at least one unused site since $mr=\exp(o(L))$, $t=O_b(L)$ and $\ln n\sim L/2$. Use $a$ additional selector bits and, on their all-positive word, replace $F$ by the parity of all $n-a$ nonselector bits. Call the result $f$ and put $\delta=2^{-a}$. Its balance follows on each selector word. The unused site separates the Fourier supports, giving
$$
  |\widehat f([n])|=\delta,\qquad
  I(f)=(1-\delta)(1+I_V+t I_b)+\delta n,\qquad
  I(f)/L\to I_b/H_b .
$$
The selector contribution is $a\delta$ because the two branches disagree with probability $1/2$ on the other inputs. The additive correction to $I(F)$ has magnitude at most one since $n\delta\le1$.

## 2. Verifying all three concentration requirements

With mass $(1-\delta)^2$, the label uses the product branch and no selector frequencies. Its surprise is $-2\ln(1-\delta)$ plus the sum of independent product surprises, with mean $L+w/2+O_b(1)$. Its size is one plus the sum of independent product sizes, of mean $I(F)$. Outside a fraction at most $(a+1)\delta$ of selector words the input sensitivity is also one plus the sum of independent block sensitivities. The exceptional selector event is independent of the nonselector inputs.

For the seed sums, deviations exceeding $w/8$ in any of the three statistics have probability at most $2\exp(-c_b L^{3/5})$ for some $c_b>0$ by the bounded-sum estimate on a fixed seed, with deterministic cases taken directly. For each auxiliary block the three variables are nonnegative, bounded by $2r$ for large $r$, with means $O(r2^{-r})$. For the sensitivity, all $r$ sites are sensitive at the exceptional word and one site is sensitive at each of its $r$ neighbors. The label quantities follow from the one-block probabilities in BLOCKS.

For independent nonnegative variables $X_i\le B$ with sum of means $\mu$, deviations of their sum of size $u>0$ have probability at most
$$
                  2\exp[-u^2/(4B(\mu+u))].
$$
Indeed for $|s|B\le1$ use $e^{sX_i}\le1+sX_i+s^2 X_i^2$, take expectations and bound the centered log moment generating function of the sum by $s^2 B\mu$. Take $|s|=u/(2B(\mu+u))$ and apply exponential Markov in both directions. For the auxiliary sums $B=2r$, $\mu=O(L/\ln L)$ and $u=w/8$. Thus the exponents grow at least as a positive constant times $L^{3/5-\alpha}$, a power strictly above $1/2$. Combining the finite number of deviations and selector errors proves both required probability bounds eventually for this fixed seed. The available slack covers the rounding in $t$ and the shift of the mean influence. There is no assertion of a uniform onset in $b$.

## 3. Every correlated replacement

For any $g$ in (1), $|\mathbb E Fg|\ge\rho_0-2\delta\ge\rho_0/2$ eventually, because the switch alters only one word of the selector. Use [BLOCKS (4)](BLOCKS.md) at moment order $k=r\lambda\le k_0$. Its outside sign is the product of the seed signs and $x$, independent of the rare blocks. This gives
$$
         \|D_g\|_{k_0}\ge c\, r\lambda\sqrt{r/\ln r}
         \ge c_\alpha L\,\frac{L^{\alpha/2}}{(\ln L)^{3/2}}
         \ge L A_L
$$
eventually with constants independent of $g$. Also $\lceil12D/R\rceil/L\to 12(I_b/H_b)^2>0$, so it is eventually larger than $k_0$. This proves the lower bound in (2) by taking the seed supremum **after** the dimension limit. Its upper bound follows from $H(f)\ge(1-\epsilon)L$ if $C$ is finite, and is automatic otherwise.

## 4. Effect on the proposed proof

Even at a fixed seed ratio the demanded high moment can diverge relative to $D$ uniformly over sign replacements. If $C$ were infinite, one could select seeds with ratios tending to infinity and then choose dimensions so large for each seed that $\ln A_L$ divided by its seed ratio tends to infinity. Hence the windows can have $R\to\infty$ while
$$
 \inf_{|\mathbb E fg|\ge\rho_0}
      \frac{\ln(\|D_g\|_{\lceil12D/R\rceil}/D)}{R}\to\infty .
$$
This last statement is conditional. No sequence with unbounded FEI ratio has been constructed.

The [previous correlation inequality](../grouping/CORRELATION.md) remains valid. A uniform low-moment replacement theorem on every window with an absolute norm bound already fails for bounded ratios. A claim restricted to divergent ratios would require excluding the above conditional construction and thus closing the original gap. The auxiliary blocks use a vanishing fraction of influence and entropy. A different estimate has to allow for components of this kind or avoid their contribution.
