# Product approximation in mean absolute error and the minimum entropy constant

**Research result for review.** This is an exact comparison of two unrestricted optimal constants, allowing infinity. It makes precise the obstacle in trying to remove large Fourier coefficients of many copies of a sign and then round back to a sign. No finiteness conclusion follows by itself.

The two entropy questions can be compared with the [Fourier min-entropy and influence problem](https://arxiv.org/abs/1809.09819). The approximation error considered here is in the uniform mean on independent copies. The [pointwise approximation results of Paraashar and Saurabh](https://arxiv.org/abs/2611.06451) concern a different error requirement. The arguments below are self-contained.

## 1. Two rates

For a real function on the uniform cube write $\|h\|_A=\sum_S|\widehat h(S)|$, with expectation-normalized Walsh coefficients. Fix an $n$-bit sign $f$ and put $F_m(x_1,\ldots,x_m)=\prod_{j=1}^m f(x_j)$ on $N=mn$ bits. For $p=1,2$ and $0<\epsilon<1$ define
$$
 a_{p,m}(f,\epsilon)=\min_{\|h-F_m\|_p\le\epsilon}\|h\|_A,\qquad
 r_p(f)=\lim_{\epsilon\uparrow1}\limsup_{m\to\infty}
                       \frac{2}{m}\log_2 a_{p,m}(f,\epsilon).
$$
The error approaches one **after** the product-size limit. For each fixed error the improvement over the zero approximant is a fixed positive number. Every minimum is attained by compactness. The rates exist since the inner quantities are monotone in precision, bounded above by $n$ by Parseval, and the norms are at least $1-\epsilon$. The conclusions are
$$
 H_\infty(f)\le r_1(f)\le r_2(f)=H(f),\qquad
 \boxed{\sup_f\frac{r_1(f)}{I(f)}
              =\sup_f\frac{H_\infty(f)}{I(f)}=:C_{\min}} .
 \tag{1}
$$
Here $H_\infty=-\log_2\max_S\widehat f(S)^2$ and suprema exclude constant signs. The sign realizing a lower estimate for $C_{\min}$ may have more variables than $f$. No pointwise identification of $r_1(f)$ and $H_\infty(f)$ is asserted.

**Elementary directions.** The inequality between the two rates follows from $\|u\|_1\le\|u\|_2$. For any feasible $h$, $\mathbb E h F_m\ge1-\epsilon$ and
$$
 1-\epsilon\le\|\widehat F_m\|_\infty\|h\|_A
       =2^{-m H_\infty(f)/2}\|h\|_A.
$$
For $p=2$, the squared Fourier law of $F_m$ is a product, hence for fixed $\delta>0$ almost all its mass has probabilities in $[2^{-m(H+\delta)},2^{-m(H-\delta)}]$. This is the weak law applied to surprise on the positive support. Keeping just this set of coefficients gives error $o(1)$ and norm at most $2^{m(H+\delta)/2}$. Conversely any feasible $h$ has $\|h\|_2\le1+\epsilon$, so the omitted part contributes $o(1)$ to $\mathbb E h F_m$ by Cauchy-Schwarz. On the kept set that inner product is at most $2^{-m(H-\delta)/2}\|h\|_A$. This proves the second-rate identity even with fixed $\epsilon<1$ and with either limiting direction in $m$.

## 2. A finite separation statement

Let $F$ be a sign on $N$ bits and $B>0$. Then
$$
 \min_{\|h\|_A\le B}\|F-h\|_1
 =\max_{\|u\|_\infty\le1}
      \big\{\mathbb E Fu-B\|\widehat u\|_\infty\big\}. \tag{2}
$$
Indeed $\|F-h\|_1$ is the supremum of $\mathbb E(F-h)u$ on this box. Interchange the minimum and maximum by finite-dimensional bilinear minimax. Parseval and the duality of the coefficient norms give the subtracted term. Equivalently, separating the point $F$ from the sum of the two closed norm balls proves the same identity.

The needed approximation error is close to **one** when using (2) to extract a near-Boolean witness. If the left side is larger than $1-\eta$, some $u$ satisfies $\mathbb E Fu>1-\eta$ and $\|\widehat u\|_\infty<\eta/B$. If the left side is only larger than a small $\epsilon$, (2) gives only $\mathbb E Fu>\epsilon$. That weaker conclusion is insufficient for low-cost rounding. Section 4 below addresses this distinction.

## 3. A finite rounding lemma

For real $|u|\le1$ let $g(x)$ be independent random signs with mean $u(x)$ at all points. For any fixed sign $F$ the expected fraction of differences is $\rho=(1-\mathbb E Fu)/2$. With positive probability,
$$
 \max_S|\widehat g(S)-\widehat u(S)|
              \le 2\sqrt{(N+2)/2^N},\qquad
 \Pr_x[g(x)\ne F(x)]\le 2\rho .
 \tag{3}
$$
Each coefficient is a mean of $2^N$ independent variables of range length two. The exponential bound $2\exp(-2^Nt^2/2)$ on its deviation follows from the bounded-variable moment generating function (the second derivative of its log is a tilted variance at most one). At the displayed threshold the union bound over all $2^N$ labels is below $1/2$. Markov bounds the chance of more than $2\rho$ disagreement by $1/2$. At $\rho=0$ the sign is deterministic. This proves (3), including $N=0$.

For a realization in (3) we have $I(g)\le I(F)+4N\rho$. In fact an edge can change status only if one of its endpoints differs. This avoids estimating the influence of an unbounded Fourier projection.


## 4. The nontrivial direction of (1)

Fix a nonconstant sign $f$ and $0<\lambda<r_1(f)$. For each fixed $\eta\in(0,1)$, infinitely many $m$ have
$$
             a_{1,m}(f,1-\eta)>B_m:=2^{m\lambda/2}.
$$
By compactness the left side of (2) for $F=F_m$ and $B=B_m$ is strictly larger than $1-\eta$. Combine (2) and (3). A sign $g$ exists with
$$
 I(g)\le m(I(f)+2n\eta),\qquad
 \|\widehat g\|_\infty\le \eta 2^{-m\lambda/2}
                   +2\sqrt{mn+2}\,2^{-mn/2}.
$$
Since $\lambda<n$, for large $m$ this is nonconstant and $H_\infty(g)\ge m\lambda-o(m)$. Consequently $C_{\min}\ge\lambda/(I(f)+2n\eta)$. Take $\eta\downarrow0$ with $f$ fixed, then $\lambda\uparrow r_1(f)$. Zero rate causes no issue. This proves (1) even if the supremum is infinite. In particular it would be an error to replace $\epsilon\uparrow1$ in the definition of $r_1$ by $\epsilon\downarrow0$ in this argument.

## 5. What is still missing

A comparison $H(f)\le c\,r_1(f)+c'I(f)$ for fixed finite $c,c'$ would reduce FEI to the minimum-entropy conjecture. That step has no proof here, and the latter conjecture would itself need a finite upper bound. Even an arbitrarily good mean-absolute approximation can have very large spikes. In the typical-set argument for $r_2$, the bound $\|h\|_2\le1+\epsilon$ is essential. It does not follow from an $L^1$ guarantee.

An equivalent formulation of the argument in §4 uses the threshold $\lambda$ for bounded functions $|u_m|\le1$ correlated $1-o(1)$ with $F_m$ and with $\|\widehat u_m\|_\infty\le2^{-m\lambda/2}$ along some increasing sequence of copy counts. Any $\lambda<r_1$ with $\lambda>0$ works by diagonal selection in §4. Conversely each such sequence forces $r_1\ge\lambda$ by (2) at every smaller positive threshold. Thus controlling the truth-table amplitude is a genuine constraint in this comparison.
