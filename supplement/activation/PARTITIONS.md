# Conditioning on shared inputs

These arguments use the [interpolation test](../signed/PRODUCTS.md) and [one-bit restriction estimate](../upper/RELAXATION.md) from the previous checkpoints. They give upper bounds under explicit conditions, as well as a limitation of a possible induction. No universal constant is obtained.

## 1. Exact fractional covers with nonconstant residual signs

Let $\Omega=\mathbb F_2^n$ be uniform. Let $C$ range over finitely many nonempty affine subspaces with weights $\lambda_C\ge0$ such that $\sum_C\lambda_C\mathbf1_C(x)=1$ at every point. A partition with unit weights is one case. Write $d_C=\operatorname{codim} C$, $\mu_C=2^{-d_C}$. Use $H(f_C)$ for the entropy of the sign $f$ restricted to $C$ in any affine parametrization. Two such parametrizations differ by an affine bijection, which only permutes coefficients and changes signs.

**Bound.**
$$
 \boxed{\displaystyle H(f)\le \sum_C\lambda_C\mu_C\big[H(f_C)+2d_C\big].} \tag{1}
$$
Compare the approximation and affine representation bounds in [Paraashar and Saurabh](https://arxiv.org/abs/2611.06451). Here the residual sign need not be constant and we give a direct argument for this form.

For the coefficients $a_T$ of a restricted sign, form its analytic family $G_C(z)$ with coefficients $a_T|a_T|^z$ when $a_T\ne0$ and zero otherwise. At imaginary arguments its squared norm is one. On the line $\Re z=1$ its Fourier $\ell_1$ norm is one. Extend the affine coordinates on $C$ to an affine surjection from $\Omega$ to the same parameter cube. This can be done by extending a basis of the direction space to a basis of the ambient cube. The extension preserves the Fourier norm by injecting the character labels up to signs.

Use
$$
 F(z,x)=\sum_C \lambda_C\mathbf1_C(x)\mu_C^z G_C(z,x).
$$
At zero we get $f$. On the first edge apply convexity of squared modulus with weights $\lambda_C\mathbf1_C(x)$, then average and use the conditional norm on $C$. The bound is $\sum_C\lambda_C\mu_C=1$. On the other edge use the triangle inequality, the product bound for the Fourier norm, and $\|\widehat{\mathbf1_C}\|_1=1$ from the character expansion of an affine subspace indicator. This again gives one. At zero the derivative paired with $f$ contributes $\lambda_C\mu_C(\ln\mu_C-(\ln2)H(f_C)/2)$ from each cell. The interpolation test gives (1).

**General selector.** If $C$ is any event for which the branch sign on $C$ uses variables independent of its membership, the same proof works with $d_C$ replaced by $\log_2(\|\widehat{\mathbf1_C}\|_1/\mu_C)$ and the factor $\mu_C^z$ replaced by $2^{-d_C z}$ using the new value. Indeed all that was needed was the left norm in the conditional law and the right Fourier norm in the full law. Different cells may use different sets of variables.

In [the hidden-selector example](HIDDEN.md) the entire event $U=0$ can be a single cell with spectral norm $2-2/N$ and measure $1-1/N$. The remaining cells can fix all $2r+1$ shared bits when $U=1$. Thus the selector cost in this version is $2(1-1/N)+2(2r+1)/N$. On the data blocks the expected restricted entropy is as in Section 5 of that note. This proof avoids any upper bound on the number of gates that read a shared bit.

## 2. What a coordinate subcube induction would cost

For coordinate subcubes write $D_C$ for the set of fixed coordinates. Define
$$
 L=\sum_C\lambda_C\mu_C |D_C|,\qquad
 G=\sum_C\lambda_C\mu_C \mathbb E_{x\in C}\sum_{i\in D_C}\mathbf1_{\{f(x)\ne f(x+e_i)\}}.
$$
The internal influence identity is $\sum_C\lambda_C\mu_C I(f_C)=I(f)-G$. For each free coordinate a flip stays inside $C$, so the equality follows by subtracting exactly the fixed-coordinate contributions. Thus (1) closes an induction with constant $B$ on smaller dimensions if $2L\le B G$ and all cells are proper. In particular any nonconstant sign maximizing $H/I$ among dimensions up to its own, with maximum $B$, must satisfy $B G\le2 L$ for every such cover. This follows by applying its own maximum to each restriction in (1).

## 3. A sharper gain for an affine switch

Let $y$ be the selector bits and $x$ the remaining inputs. Suppose $f(y,x)=g_1(x)$ when $y$ lies in an affine subspace $A$ of codimension $b\ge1$, and $g_0(x)$ otherwise. Write $p=2^{-b}$, $\delta=\Pr_x(g_0\ne g_1)>0$ and $m$ for the number of coordinate flips that move $A$ to a disjoint coset. Equivalently these are the unit vectors not in the direction space of $A$, so $m\ge b$. The selector influence is $I_Y=2pm\delta$. Let $c_0=2/\ln2$. Then
$$
 H(f)-(1-p)H(g_0)-pH(g_1)
 \le I_Y\left[c_0+\frac{4(b-1)+2/\ln2+2\log_2(1/\delta)}m\right].\tag{2}
$$
To verify this, for any block $Y$ denote the Fourier label by $(S_X,S_Y)$. The law of $S_X$ is the average of the restricted spectral laws by Parseval. The loss $H(f)-\mathbb E_y H(f_y)$ is the sum of $H(S_Y\mid S_X)$ and the entropy of this mixture minus the average entropy. The latter difference is at most $c_0 I_Y$. Indeed expose the selector assignments in sequence. Conditional on the previous assignments, first use the one-bit mixture bound in Section 1 of [the restriction note](../upper/RELAXATION.md) for the label of **all** remaining directions except the next one fixed. Discarding the other selector labels can only decrease mutual information. The expected next-bit influence is its original influence by averaging restrictions. The mutual information chain rule proves the bound.

It remains to bound $H(S_Y)$. Every nonzero label in the annihilator of the direction space of $A$ has marginal mass $4p^2\delta$, since its coefficient function on $x$ is $\pm p(g_1-g_0)$. There are $1/p-1$ such labels and the remaining mass is at zero. Its entropy contribution is at most $4p(1-p)\delta/\ln 2$. The others contribute $4p(1-p)\delta(2b-2+\log_2(1/\delta))$. Divide by $2pm\delta$ and use $1-p\le1$ to obtain (2).

At a ratio maximizer with maximum $B$, the left side of (2) is at least $B I_Y$. Hence
$$
 \log_2(1/\delta)\ge \tfrac12(B-c_0)m-2(b-1)-1/\ln2.
$$
In particular if $\delta\ge 2^{-K b}$ for a fixed $K\ge0$, such a maximizer has $B\le4+c_0+2K$, since $2/\ln2<4$ and $m\ge b$. This test is conditional on the indicated switch structure. An arbitrary sign can always use a single selector bit, but its disagreement probability can be arbitrarily small.

If one discards that structure and only uses $H(S_Y)\le |Y|$, (2) need not follow at this strength. For unrestricted blocks the estimate with $H(S_Y\mid S_X)$ and $c_0 I_Y$ above remains valid.

## 4. Majority obstructs every coordinate cover in the simple induction

For odd $n$ let $f$ be majority on the $n$ bits. For **every** exact fractional cover by coordinate subcubes, with $L,G$ as in Section 2, there is an absolute constant $C$ such that
$$
                       G\le C n^{-1/3} L. \tag{3}
$$
Consequently an induction relying on $2L\le B G$ with $L>0$ needs $B$ growing at least as $n^{1/3}$. This concerns the loss in that proof. It gives no lower bound of that order on the entropy-influence ratio.

### A test function of mean zero

Write $n=2a+1$, $B(t)=\mathbf1_{\{a,a+1\}}(t)$ for the central layers, and $s=(n+1)/2$. Total sensitivity at a vertex of weight $t$ is $s B(t)$. Let $w=\lfloor n^{1/3}\rfloor$ and write
$$
 B_w(t)=\frac1{2w+1}\sum_{u=-w}^w B(t-u),\qquad
 \lambda=\frac{\mathbb E B(Z_n)}{\mathbb E B_w(Z_n)},\qquad
 F(t)=s(B(t)-\lambda B_w(t)),
$$
where $Z_j$ denotes a binomial variable with parameters $j,1/2$. Thus $\mathbb EF(Z_n)=0$ and $F(t)=F(n-t)$. We work at sufficiently large $n$, increasing the absolute constant for the finitely many smaller cubes. The estimates below use only absolute constants.

For $l\ge n/2$, let $b_l(t)=\Pr(Z_l=t)$ extended by zero on all other integers. For $j=0,2,4$,
$$
 \|\Delta^j b_l\|_\infty=O(n^{-(j+1)/2}).
$$
Indeed Fourier inversion for the binomial polynomial bounds the left side by
$(2\pi)^{-1}\int_{-\pi}^{\pi} |u|^j e^{-l u^2/8}\,du$, using $|e^{iu}-1|\le |u|$ and $|\cos(u/2)|^l\le e^{-l u^2/8}$. The cosine bound follows by integrating $\tan v\ge v$ on $[0,\pi/2)$. Scaling $u$ by $\sqrt l$ proves the claim. Symmetric averaging over $[-w,w]$ changes any sequence $b$ by at most $w^2\|\Delta^2 b\|_\infty$, by summing second differences, and commutes with differences. Since $\mathbb E B(Z_n)\gtrsim n^{-1/2}$ by the central mode and Chebyshev's inequality, this gives
$$
 \lambda=1+O(w^2/n).
$$
### The estimate for each individual subcube

Let a subcube $C$ fix $k$ coordinates of which $c$ are one. Put $l=n-k$, and let $g(C)$ be the mean number of pivotal fixed coordinates in $C$. We claim
$$
             g(C)-\mathbb E F(Z_l+c)\le O(n^{-1/3}) k .\tag{4}
$$
If $k> n/2$, use $g(C)\le s\mathbb E B(Z_l+c)$ and $B_w\le2/(2w+1)$ to obtain the upper bound $O(n/w)=O(k n^{-1/3})$.

For $k\le n/2$, $g(C)\le k\mathbb E B(Z_l+c)=O(k/\sqrt n)$. Set $V(c)=\mathbb E F(Z_l+c)$. The estimates on the binomial mass function give
$$
 \|V\|_\infty=O(w^2/\sqrt n),\qquad
 \|\Delta^2 V\|_\infty=O(w^2/n^{3/2}).
$$
In fact $\mathbb E B(Z_l+c)=b_l(a-c)+b_l(a+1-c)$. Subtracting its symmetric average uses the bounds on second and fourth differences, respectively. The extra factor $\lambda-1$ uses the bounds of orders zero and two, respectively. Multiplication by $s$ gives the displayed bounds.

Also $V(0)=V(k)$ by symmetry and $\mathbb E V(Z_k)=0$ by the binomial convolution identity. If $k>0$, the first differences on $0,\ldots,k-1$ average zero and each has magnitude at most $k\|\Delta^2 V\|_\infty$. Therefore the range of $V$ on $0,\ldots,k$ is at most $k^2\|\Delta^2 V\|_\infty$. Since the weighted mean is zero,
$$
 |V(c)|\le O(1)\min(w^2/\sqrt n,k^2 w^2/n^{3/2})
          \le O(1) k w^2/n=O(k n^{-1/3}).
$$
The middle inequality uses the geometric mean. For $k=0$, $V(0)=0$ directly. This proves (4).

Finally multiply (4) by $\lambda_C\mu_C$ and sum. The conditional means of $F$ sum to its unconditional mean by the exact fractional covering identity. This proves (3). The same proof allows subcubes to overlap arbitrarily. It does not treat general affine subspaces, whose internal directions need not be individual input flips.

**Reason to keep the two methods separate.** Estimate (1) can use a direct theorem for the restricted signs, as in the hidden-selector example. Estimate (3) excludes a particular way to close an induction using only the unknown worst ratio on the children and the explicit cost of fixing coordinates. A smaller bound on the actual entropy lost when a branch is revealed could overcome that issue.
