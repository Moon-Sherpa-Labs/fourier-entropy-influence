# A sharp bound for the cost of positions inside a symmetric block

Use natural logarithms here. Put $L=\ln 2$, $h(x)=-x\ln x-(1-x)\ln(1-x)$ on $[0,1]$ with the continuous endpoint values, and let $p_S=\widehat f(S)^2$ for a sign $f$ under the uniform law on $n\ge1$ binary inputs. Walsh coefficients are uniform expectations. $I(f)=\sum_S |S|p_S$ equals the sum of the flip probabilities, as in [the normalization record](../reconciliation/TRACE.md).

For a permutation-invariant sign, that is, $f(x)$ depending only on the Hamming weight $|x|$, we prove
$$
            M(f):=\sum_S p_S\,n h(|S|/n)\le 2 I(f).                \tag{1}
$$
The factor two in nats is sharp in the limit. A more precise estimate for each threshold below gives the [full entropy bound for symmetric signs](SYMMETRIC.md). No statement here assumes symmetry just of the degree law or of the magnitudes of the Fourier coefficients.

## 1. Reduction to single transitions

Let $P$ flip one uniformly chosen input coordinate and put $\phi(z)=h((1-z)/2)$. This self-adjoint walk has eigenvalue $1-2d/n$ on a character of degree $d$. Integration of the series for $\operatorname{atanh}$ gives
$$
       \phi(z)=\sum_{j\ge1} c_j(1-z^{2j}),
       \qquad c_j=\frac1{2j(2j-1)},\quad \sum_j c_j=L,\quad |z|\le1 .
$$
The endpoint sum follows by continuity or the alternating series for $L$. In particular for a stationary walk $(X_t)$,
$$
 M(f)=n\langle f,\phi(P)f\rangle
     =2n\sum_{j\ge1}c_j\Pr(f(X_0)\ne f(X_{2j})).
$$
Write $f_r=1-2\mathbf1_{\{|x|\le r\}}$, $0\le r\le n-1$. Let $\mathcal R$ consist of the indices $r$ where consecutive values of $f$ at weights $r,r+1$ differ. If two inputs have different values of $f$, at least one such threshold separates their weights. For neighbors exactly one does. Consequently
$$
     M(f)\le\sum_{r\in\mathcal R} M(f_r),\qquad
     I(f)=\sum_{r\in\mathcal R} I_r,\qquad
     I_r=I(f_r)=\frac{n\binom{n-1}r}{2^{n-1}}.                    \tag{2}
$$
Here $I_r$ counts both endpoints of the $(n-r)\binom nr$ unordered crossing edges. Edges internal to either region contribute zero. Drawing two independent inputs in place of the two walk endpoints also gives $V(f)\le\sum_{r\in\mathcal R} V(f_r)$ for $V(f)=1-\widehat f(0)^2$, since the change probability is $V(f)/2$.

The threshold reduction is done **before** bounding the kernel of the walk. Cancellation among signed level transitions under a different kernel need not be assumed.

## 2. A single threshold and its signed derivative

The signed half-difference in any fixed coordinate of $f_r$, taking the value at bit one minus that at zero and dividing by two, is $\mathbf1_{\{|x'|=r\}}$ on the $N=n-1$ other bits. Its coefficient magnitudes are those with the chosen coordinate occupied. Denote the indicator divided by its norm by $b_r$. By symmetry, for any function $a$ on $\{1,\ldots,n\}$,
$$
 \frac{1}{I_r}\sum_S |S|p_S^{(r)}a(|S|)
                  =\sum_T \widehat b_r(T)^2 a(1+|T|),             \tag{3}
$$
where the left side omits the empty label and $p^{(r)}$ is the law for $f_r$.

On the remaining cube let $B$ flip each coordinate with weight $1/n$, so its row sum is $(n-1)/n$ and its eigenvalue on $T$ is $(n-1-2|T|)/n$. In particular $B=0$ at $n=1$. Put
$$
          F(z)=\frac{h((1-z)/2)}{(1-z)/2}
              =2\sum_{j\ge1}c_j\sum_{\ell=0}^{2j-1}z^\ell .
$$
This is increasing for $-1\le z<1$, by $(h(t)/t)'=\ln(1-t)/t^2$ and continuity at $t=1$. By (3),
$$
 \frac{M(f_r)}{I_r}=\langle b_r,F(B-\mathrm{Id}/n)b_r\rangle
                    \le\langle b_r,F(B)b_r\rangle .                \tag{4}
$$
Both matrices have the very same eigenvectors. The inequality only compares their eigenvalues, with the shift accounting for the already occupied coordinate.

## 3. Returning walks on a line

In the orthonormal basis of normalized weight indicators $b_0,\ldots,b_N$ the restriction of $B$ to permutation-invariant functions has diagonal zero. Its two entries joining levels $s$ and $s+1$ are
$$
                 w_s=\sqrt{(s+1)(N-s)}/n\le1/2,
$$
by counting neighbors and normalizing. Edges outside the path have weight zero. The norm of $B$ is below one, justifying the series in (4). Odd powers have zero diagonal. A closed walk of length $2l$ from $r$ has weight at most $4^{-l}$, and the number of possible walks is at most $\binom{2l}l$. For $l\ge1$ the first and last steps each use an edge incident with $r$. Reflect $r$ to $a=\min(r,N-r)$, so each of these two weights is at most $\sqrt{(a+1)(N-a)}/n$ when $N\ge1$. The same zero bound works at $N=0$. Hence
$$
       (B^{2l})_{rr}\le t_r \binom{2l}l/4^l,\qquad
       t_r=\frac{4(a+1)(n-a-1)}{n^2}\le1\quad(l\ge1),
$$
where the matrix element refers to the level basis.

The full comparison series, replacing all even moments by $\binom{2l}l/4^l$, is exactly 2. Indeed these are the moments of $\cos\theta$ at even orders for a uniform angle $\theta$, with odd moments zero. Integrate each finite geometric sum first. The sums $\sum_{\ell<2j} z^\ell$ are nonnegative for $-1\le z\le1$, so monotone convergence applies to the series over $j$. With $X=(1-\cos\theta)/2$ the answer is
$$
 \mathbb E\frac{h(X)}X
   =\mathbb E\frac{-\ln(1-X)}X
   =\int_0^1\mathbb E\frac1{1-tX}\,dt
   =\int_0^1\frac{dt}{\sqrt{1-t}}=2 .
$$
The first equality uses symmetry between $X$ and $1-X$, with both individual logarithms integrable at the endpoints. In the third, the tangent half-angle substitution gives $(2/\pi)\int_0^\infty[1+(1-t)y^2]^{-1}dy$ for $0\le t<1$.

The constant term of $F$ is $2L$. Thus (4) gives the stronger bound
$$
            \boxed{\quad M(f_r)/I_r\le m_r:=2L+(2-2L)t_r .\quad}   \tag{5}
$$
Combining with (2) proves (1). For sharpness take thresholds with $r/n\to1/2$. For each fixed power, the diagonal moments of $B-\mathrm{Id}/n$ converge to the line-walk moments because each nearby off-diagonal tends to $1/2$ and the diagonal tends to zero. Each truncated sum over $j$ is a lower bound on $F$ pointwise by the nonnegative geometric sums. Use it in the exact left side of (4), take the lower limit and then send the truncation to infinity. This proves $M(f_r)/I_r\to2$.

## 4. Several blocks

Partition the coordinates into blocks of sizes $n_j>0$, and suppose the sign is invariant under arbitrary permutations **within each block independently**. Write $D_j=|S\cap B_j|$ for the degree in block $B_j$. Averaging the spectral laws after fixing all other blocks uniformly gives the marginal on $B_j$ by Parseval. Thus (1) applied to those restrictions gives
$$
 \sum_j\mathbb E\,n_j h(D_j/n_j)\le2I(f).
$$
Given $(D_j)$ there are $\prod_j\binom{n_j}{D_j}$ possible labels, and the conditional law is uniform by invariance. Since $\ln\binom nd\le nh(d/n)$,
$$
     H_{\rm nat}(f)\le2I(f)+H_{\rm nat}((D_j)_j)
                 \le2I(f)+\sum_j\ln(n_j+1).                        \tag{6}
$$
Equality of the conditional probabilities is unnecessary for the upper bound. Permutation invariance of the restricted signs **is** used in (1). At singleton blocks the first term before its bound is zero and the degree vector specifies the whole Fourier sample. Such a choice does not give a uniform estimate on the remaining entropy.
