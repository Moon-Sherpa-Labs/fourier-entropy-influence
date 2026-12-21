# A single-cell form and the remaining entropy estimate

This note separates a sufficient new estimate from the exact reductions. It gives an alternative route into the class in [REGULAR](REGULAR.md). The entropy estimate itself remains open in this work.

## 1. Exact optimal constant for individual sets

Take any nonempty proper set $A$ of the uniform $d$-bit cube and use $\mu,b,h,w,\sigma_A$ from §2 of [REGULAR](REGULAR.md). Set
$$
 \eta(x)=-x\log_2 x,\qquad
 T(A)=\sum_S\eta(\widehat{\mathbf1_A}(S)^2),\qquad
 W(A)=\sum_S |S|\widehat{\mathbf1_A}(S)^2.
$$
Use $\eta(0)=0$. Thus $T=\mu(h+b)$ and $W=\mu w=|\partial A|/2^{d+1}$, with each boundary edge counted once. Then
$$
 \boxed{\displaystyle C_*=\sup_A T(A)/W(A)=\sup_A (h+b)/w .} \tag{1}
$$
For the upper comparison, for any nonconstant partition sample a pair $(j,S)$ with masses $\widehat{\mathbf1_{A_j}}(S)^2$. Its total entropy is $\sum_j T(A_j)$, and its frequency marginal is $Q$. Thus
$$
 H(Q)=\sum_j T(A_j)-H(j\mid S),\qquad I(Q)=\sum_j W(A_j).
$$
The partition ratio is at most the largest ratio of its cells. The binary law of a sign has ratio at least the sign ratio by concavity. This proves $C_*\le\sup T/W$.

Conversely take $f_k=1-2\mathbf1_{A^k}$ and write $a=\mu^k$. Its constant coefficient is $1-2a$, its nonzero squared coefficients are four times those of $\mathbf1_{A^k}$, and $I(f_k)=4a k w$. The identity
$$
 H(f_k)=h_2(4a(1-a))+4a[kh-h_2(a)]
$$
follows from the common conditional law off zero. Since $h_2(4a(1-a))/(4ak)\to b$ and $h_2(a)/k\to0$, the ratio tends to $(h+b)/w$. This proves (1), including infinity. The approximating signs have vanishing total influence. In contrast, §4 of REGULAR gives the same ratio with exact balance and comparable coordinate influences.

For example, if $A$ is one sign class of $f$ with mass $\mu$, (1) gives
$$
 C_*\ge
 \frac{H(f)+4\mu[b+h_2(\mu)]-h_2(4\mu(1-\mu))}{I(f)}.
$$
At balance the bonus is four bits. This is only a necessary lower estimate. For balanced $f$ a stronger general comparison follows by substituting independent $f$ blocks into any nonconstant sign $g$. Nonempty labels in a block identify an active outer variable because $\widehat f(0)=0$. Therefore $H(g\circ f)=H(g)+I(g)H(f)$ and $I(g\circ f)=I(g)I(f)$. This yields a bonus $H(g)/I(g)$ in place of four. These lower estimates do not address finiteness.

## 2. Two nonnegative deficits

Let $X$ be uniform on $A$. Define
$$
 D=H(X)-\sum_i H(X_i\mid X_{-i}),\qquad
 B=H(\sigma_A)+H(X)-d.
$$
Here $D$ is the dual total correlation on the **input**. It differs from both the collision correction and the spectral dual total correlation in earlier notes. A bit conditioned on the rest is either fixed or fair, and the fixed probability is the fraction of points of $A$ with that neighbor outside, namely $2w_i$. Thus
$$
 H(X)=d-b,\qquad D=2w-b,\qquad B=h-b .
$$
The chain rule implies $D\ge0$. Since $|\widehat{\mathbf1_A}(S)|\le\mu$, every $\sigma_A(S)\le\mu$, giving $B\ge0$. We obtain the exact identity
$$
                  \frac{T(A)}{W(A)}=\frac{2(B+2b)}{D+b}. \tag{2}
$$
A subcube has $D=B=0$ and ratio 4. Indeed if $D=0$, equality in the chain rule for every order gives $I(X_i;X_{-i})=0$ for every $i$. This implies independence, and a uniform measure on a product support is uniform on a subcube.

A bound $B\le K D$ would imply $C_*\le\max(4,2K)$, but this stronger claim is unproved. On the graph of $f$ one has $B=H(f)/2$, $D=I(f)$, so the stronger claim would itself include all signs. In the opposite direction (1) gives only $B\le (C_*/2)D+(C_*/2-2)b$ when $C_*$ is finite. Discarding the last term without justification would be an error.

## 3. A narrower sufficient problem

**Equivalent restricted question.** Is $h/b$ bounded along every sequence of sets with
$$
 b\to\infty,\quad D/b\to0,\quad
          \max_{i\le d}|2d\,w_i/b-1|\to0,\qquad b/d\to0\ ? \tag{3}
$$
It even suffices to require in addition that under $\sigma_A$ both $|S|/w$ and $-\log_2\sigma_A(S)/h$ converge to one in probability.

**Proof.** A finite FEI bound implies this immediately by (1). Conversely assume $C_*=\infty$ and take signs $f_j$ with ratios at least $j^3$. Use the graph and opposite vertices of §5 in REGULAR with $\alpha=j$ and replication $l$ sufficiently large. The resulting sets have $D=l I(f_j)+2$, $b=t$, $h=t+lH(f_j)/2$. We can ensure $D/b\to0$, $b\to\infty$ and $h/b\to\infty$. Append enough free input bits that $b/d<1/j$ and $d$ is a power of two. Now use the cells $C_k$ of §3 of REGULAR, ending **before** the rounding and balancing. Their parameters are $b_k=kb$, $h_k/k\to h$, $w_k/k\to w$ and $\max_i |w_i(C_k)-w/d|\to0$ for each fixed starting set. Hence a diagonal choice yields (3), preserving the divergent entropy ratio.

For the optional concentration assertion, the marginal of all untouched frequency blocks is exactly the uniform mixture of the $d$ products, with $k-s_k$ factors each. All components have the same mean degree and entropy. For fixed original data the weak law gives concentration for degree divided by $k$ around $w$, since the omitted selector blocks contribute at most $ds_k=o(k)$. For surprise, sample first the mode $J$ and then its untouched product label $S_0$, with conditional law $p_J$ and mixture $p$. Under this sampling,
$$
        1/d\le p(S_0)/p_J(S_0),\qquad
        \mathbb E[p(S_0)/p_J(S_0)\mid J]\le1 .
$$
Thus $\log_2(p(S_0)/p_J(S_0))/k\to0$ in probability by Markov. The product surprise divided by $k$ tends to $h$. Conditional surprise of the remaining labels is nonnegative with mean at most $ds_k=o(k)$, so adding it does not change the limit. Both $w,h$ are positive. For each $j$ in the diagonal construction one may enforce probability below $1/j$ of deviation by more than $1/j$ in either normalized quantity. This proves the strengthened equivalence.

**Unresolved estimate.** The entropy bound that follows by summing the marginal entropies is $h\le d\,h_2(w/d)$, which still allows $h/b$ of order $\log(d/b)$ in (3). The concentration just proved does not remove that factor. The relation to actual uniform sets, rather than a probability distribution on frequency labels alone, must do further work.


## 4. Why a convex mixture cannot substitute for a single set

**Counterexample to a relaxation.** Let $r\ge4$ be even and $d=r^2$. Pick a uniform $r$-set of coordinates $R$. The event that all bits in $R$ agree has density $2^{1-r}$, with every bit fair conditioned on the event. Its normalized indicator spectrum is uniform on the even subsets of $R$. Average these probability laws over $R$, writing $q$ for the result and $b=r-1$.

The averaged law has $q(0)=2^{-b}$, $\max q=2^{-b}$ and a nonnegative Walsh transform because every component does. Its energy is $w=r/2$, its inclusion probabilities are all $1/(2r)$, and $2w-b=1$. It meets the numerical conditions in (3) with strictly positive relative deficit tending to zero. Labels with positive probability have size at most $r$. If $K=|S|$ under $q$, then $K$ is binomial with parameters $r,1/2$ conditioned to be even. Its mean is $r/2$ and variance $r/4$ by pairwise independence. At each label of even size $k\le r$,
$$
 -\log_2 q(S)= b+\log_2\frac{\binom d k}{\binom r k}.
$$
The ratio of binomial coefficients is at least $(d/r)^k$ by its product form, and at most $(d/r)^k e^r$ by $\binom d k\le(ed/k)^k$ and $k\ln(er/k)\le r$, including $k=0$ by continuity. Therefore
$$
 H(q)=b+(r/2)\log_2 r+O(r).
$$
Both concentration requirements hold by Chebyshev, yet $H(q)/b$ diverges. Thus even convex mixtures of valid laws of this same density and energy cannot be admitted indiscriminately.

**Why it is impossible for a single set.** For any $\{0,1\}$-valued function of exact real polynomial degree at most $r$, each Fourier coefficient is in $2^{-r}\mathbb Z$. Indeed the multilinear polynomial in input bits has integer coefficients by inclusion-exclusion on the values at subsets. Passing between bits and characters preserves degree and expressing each input bit as $(1-\chi_i)/2$ gives the denominator bound. A genuine indicator with law $q$ would have degree at most $r$ and density $2^{-b}$. Thus every positive mass would be at least $2^{b-2r}$ and its entropy at most $2r-b=r+1$. This contradicts the displayed lower bound for $r\ge4$. The rejection applies to the averaged law itself. The individual components have entropy exactly $b$.

## 5. A remaining quantitative target

For genuine sets of density $2^{-b}$ and degree at most $K b$, this argument gives $h\le(2K-1)b$ immediately. Condition (3) allows a tiny spectral tail at arbitrarily large degree. Discarding that tail generally loses the integer coefficient property.

A proposed sufficient assertion, since [disproved](LOW-DEGREE.md), was the existence of constants $K<\infty$ and $\delta>0$ such that along every sequence in (3) with the two concentration requirements, infinitely many sets $A$ admit a nonempty event $E$ of degree $\le K b$ with
$$
                 \frac{\Pr(A\cap E)^2}{\Pr(A)\Pr(E)}\ \ge\ \delta.
 \tag{4}
$$
Indeed $\sigma_E$ has support size at most $2^{2Kb}$ by the denominator bound and Parseval. The inner product of the normalized indicators has square at least $\delta$, so by Cauchy-Schwarz in Fourier space the same support captures at least $\delta$ mass of $\sigma_A$. On a hypothetical sequence with $h/b\to\infty$, the mass of any such support is at most $\Pr[-\log_2\sigma_A(S)<h/2]+2^{2Kb-h/2}\to0$. This would contradict (4).

**Rejected after testing.** The implication is proved. [An explicit transitive family](LOW-DEGREE.md) violates (4) while its entropy ratio stays bounded. It asks for a single Boolean event on the same cube. A real low-degree approximation obtained by cutting off a Fourier series need not be an event. The [earlier sharp-cutoff obstruction](../upper/SHARP-CUTOFF.md) is a warning about using that shortcut.
