# The universal Fourier entropy-influence question

Integer approximation, a sufficient bound and its limitation for fixed block counts

Austin Archuleta · Moon Sherpa Labs · Research supplement · 21 December 2026

## 1. What would settle the conjecture

Let $f$ take values $-1,+1$ on $n$ independent uniform signs. For $S\subseteq\{1,\ldots,n\}$ let $\chi_S$ be the product of the signs indexed by $S$ and $\widehat f(S)=\mathbb{E}[f\chi_S]$. Parseval makes $p_S=\widehat f(S)^2$ a probability law. Define

$$
H(f)=\sum_{p_S>0}p_S\log_2(1/p_S),\qquad I(f)=\sum_S |S|p_S.
$$

The second quantity equals the sum, over the coordinates, of the probabilities that flipping the coordinate changes the output. This follows by expanding the half difference of the two restrictions in the Fourier basis and using Parseval.

Friedgut and Kalai ask whether $H(f)\leq C I(f)$ for one finite $C$ independent of both $n$ and $f$. Constants satisfy the inequality automatically. An unbounded sequence of ratios on nonconstant functions would disprove it. See the [problem statement](https://teorth.github.io/optimizationproblems/constants/71a.html). The companion note gives a lower bound only.

### An equivalent problem

Take $m$ disjoint blocks of $n$ bits and form $F_m=\prod_{j=1}^m f(X^{(j)})$. All norms and inner products use the uniform probability measure. Minimize over nonzero integer-valued functions $g$ on these $mn$ bits, with degree in the ordinary multilinear sense. Put

$$
A_m(f)=\min\{2^{\deg g}\|g\|_2:\ \langle F_m,g\rangle\geq\|g\|_2/2\}.
$$

The choice $g=F_m$ is feasible. An objective bound bounds the norm and hence leaves finitely many integer vectors. The minimum exists.

**Proposition 1.** For every fixed $f$ we have

$$
\max\{I(f),H(f)/2\}\ \leq\ \liminf_{m\to\infty}\frac{\log_2 A_m(f)}{m}\ \leq\ \limsup_{m\to\infty}\frac{\log_2 A_m(f)}{m}\ \leq\ I(f)+H(f)/2.
$$

Thus the conjecture is equivalent to finding a universal finite $K$ such that, for each $f$, arbitrarily large $m$ admit a feasible $g$ with $2^{\deg g}\|g\|_2\leq 2^{Km I(f)}$. Such a $K$ would give $C=2K$. In the reverse direction any $K>1+C/2$ would suffice. Constants use $g=F_m$.

**A shorter equivalent question.** Is $A_1(f)\leq 2^{K I(f)}$ for a universal finite $K$? Section 2.1 proves this equivalence. I have neither proved that bound nor found a family forcing the ratio to diverge. Sections 3-7 investigate a stronger requirement and prove a limitation of that method.

---

## 2. Proof of the approximation criterion

The method uses the tensorization of the conjecture discussed by Keller, Mossel and Schlank in [A Note on the Entropy/Influence Conjecture](https://arxiv.org/abs/1105.2651). Their paper also examines Fourier tails and quantization for bounded degree. The sums below are over uniform signs.

### Quantization

If an integer-valued $g$ has degree $d$, each $\widehat g(S)$ is an integer multiple of $2^{-d}$. Indeed, write the unique multilinear expansion in the coordinates $y_j=(1+x_j)/2$. Its coefficients are alternating sums of integer values on faces by inclusion-exclusion. Expanding back into signs gives the asserted denominators. Consequently

$$
\sum_S|\widehat g(S)|\leq 2^d\sum_S\widehat g(S)^2=2^d\|g\|_2^2.
$$

Also any feasible $g$ has $\|g\|_2\geq1/2$, since $\langle F_m,g\rangle\leq\mathbb{E}|g|\leq\mathbb{E} g^2$.

### Lower bound

A Fourier sample of $F_m$ is a tuple of independent samples from $p$. Its degree and negative log probability are sums of independent copies of $|S|$ and $-\log_2 p_S$. Both have finite variance on the support for fixed $f$. Write $H=H(f)$ and $I=I(f)$. For every $\epsilon>0$ the weak law of large numbers gives sets $\mathcal{T}_m$ with Fourier mass $1-o(1)$ on which

$$
m(I-\epsilon)\leq|S|\leq m(I+\epsilon),\qquad 2^{-m(H+\epsilon)}\leq\widehat F_m(S)^2\leq2^{-m(H-\epsilon)}.
$$

By Cauchy-Schwarz the complement contributes at most $o(1)\|g\|_2$ in absolute value to the inner product, uniformly in $g$. Feasibility therefore requires $d\geq m(I-\epsilon)$ for all large $m$. On the typical sets use quantization to obtain

$$
(1/2-o(1))\|g\|_2\leq 2^{-m(H-\epsilon)/2}\,2^d\|g\|_2^2.
$$

These two bounds, the norm floor and then $\epsilon\downarrow0$ prove the lower estimate.

### Upper bound

Set $a=2^{m(H/2+\epsilon)}$. For $S\in\mathcal{T}_m$, round $a\widehat F_m(S)$ to its nearest integer and set all other coefficients to zero. The resulting $g$ is integer-valued because the characters are signs. Its degree is at most $m(I+\epsilon)$. Since $|\mathcal{T}_m|\leq2^{m(H+\epsilon)}$, Parseval gives

$$
\|g/a-F_m\|_2^2\leq o(1)+|\mathcal{T}_m|/(4a^2)=o(1).
$$

Hence $\|g\|_2/a\to1$ and the normalized correlation tends to one. This proves the upper estimate after letting $\epsilon\downarrow0$. This construction pays for entropy in the scale $a$, which is exactly the cost we still need to control.

---

## 2.1. It suffices to handle one copy

The following removes the limiting quantifiers from the target. For a nonzero $g$, its correlation here means the inner product with the sign $f$ divided by $\|g\|_2$, without centering. The approximant itself need not be a sign.

**Corollary.** The Fourier entropy-influence conjecture is equivalent to the following assertion. There is a finite $K$ such that every sign $f$ on any finite cube has a nonzero integer-valued polynomial $g$ on the same cube satisfying

$$
\frac{\langle f,g\rangle}{\|g\|_2}\geq\frac{1}{2},\qquad \deg g+\log_2\|g\|_2\leq K I(f).
$$

### From approximations to entropy

Apply the assertion to $F_m$ itself. Since $I(F_m)=mI(f)$, this gives $A_m(f)=A_1(F_m)\leq2^{KmI(f)}$. The lower bound of Proposition 1 yields $H(f)\leq2K I(f)$.

### From entropy to approximations

The following pointwise bound holds for every sign.

$$
\log_2 A_1(f)\leq 3 I(f)+\frac{3}{2} H(f).
$$

To prove it, draw $S$ with probability $p_S$ and retain the collection $\mathcal{T}$ satisfying $|S|\leq3I$ and $-\log_2 p_S\leq3H$. Markov's inequality and the union bound give retained mass $p\geq1/3$. A random variable of mean zero among these two nonnegative quantities is zero almost surely, so this also covers zero means.

Put $a=2^{3H/2}$. On the retained sets, round $a\widehat f(S)$ toward zero to the nearest integer, and use zero elsewhere. These are the Fourier coefficients of $g$. Since $a|\widehat f(S)|\geq1$ on the retained sets, rounding preserves at least half the magnitude and the sign. Thus $g$ is nonzero and integer-valued, with degree at most $3I$ and norm at most $a$.

Write $T$ for the fraction of amplitude retained at a random $S$ conditional on $\mathcal{T}$. Its range is $[1/2,1]$. If $\mu=\mathbb{E} T$, then $T^2\leq3T/2-1/2$ and $3\mu/2-1/2\leq9\mu^2/8$ by completing the square. Therefore

$$
\frac{\langle f,g\rangle}{\|g\|_2}=\sqrt{p}\frac{\mu}{\sqrt{\mathbb{E} T^2}}\geq\sqrt{8/27}>1/2.
$$

This proves the pointwise bound. If the conjecture holds with $C$, one can take $K=3+3C/2$. The missing step is to control the cost by influence alone without assuming an entropy bound.

**Check on small inputs.** The accompanying test_approximation.py reproduces the rounding construction for all 65,536 four-bit signs using integer comparisons. It tests the formula, including retained mass, degree, norm and correlation. The proof for arbitrary dimension is the argument above.

---

## 3. A sufficient condition using a polynomial

Here is a way to construct the integer approximations without using entropy as an input. Suppose

$$
P(z,x)=\sum_{j=0}^s a_j(x)z^j,\qquad P(1,x)=f(x),
$$

where each $a_j$ is integer-valued of degree at most $j$ in $x$. Allow zero coefficients. For $R>1$ put $B_R=\max_{|z|=R}\|P(z,\cdot)\|_2$, using absolute values for complex norms.

**Proposition 2.** For every such representation and every $R>1$,

$$
H(f)\leq 2\frac{\ln B_R}{\ln R}.
$$

**Proof.** Form the product of $m$ copies of $P$ on disjoint blocks with the same $z$. Its coefficient $b_k$ of $z^k$ is integer-valued of degree at most $k$. The product has norm at most $B_R^m$ on the circle by independence. Integrating against $e^{-ik\theta}$ at $z=Re^{i\theta}$ and taking the norm gives

$$
\|b_k\|_2\leq R^{-k} B_R^m.
$$

Here $B_R\geq1$ by the maximum principle applied to $\langle P(z,\cdot),f\rangle$, with the pairing linear in $P$. Fix $L>\ln B_R/\ln R$ and use $g=\sum_{k\leq mL} b_k$. Then

$$
\|F_m-g\|_2\leq\sum_{k>mL}\|b_k\|_2\leq\frac{(B_R R^{-L})^m}{1-R^{-1}}\longrightarrow0.
$$

Thus $g$ is feasible for large $m$, has norm tending to one, and has degree at most $mL$. Proposition 1 gives $H(f)\leq 2L$. Take the infimum over $L$.

### A bound for rules built from indicators

Let $f=\Phi(B_1,\ldots,B_s)$, where $\Phi$ is any sign-valued rule on zeros and ones and $B_i$ is a zero-one function of degree at most $d_i\geq1$. The $B_i$ may overlap. Expand $\Phi$ as its unique multilinear polynomial and substitute $z^{d_i}B_i$ for input $i$. Its coefficients are integers, so the result meets the hypotheses. By multilinear interpolation over the vertices, each active input contributes at most $|1-z^{d_i}|+|z^{d_i}|$ to the bound on the absolute value, and each inactive input contributes one. Hence

$$
H(f)\leq\frac{\ln\mathbb{E}\prod_{i:B_i=1}(1+2R^{d_i})^2}{\ln R}.
$$

The logarithms in this quotient can use any common base. The entropy in the conclusion is in bits because the quantization bound in Section 2 uses base two.

---

## 4. A test case and the obstruction

### Why a direct moment bound fails

For an integer-valued function $u$ let $D_Tu$ be its signed average against $\chi_T$ over the coordinates in $T$, with the other bits fixed. Its values are multiples of $2^{-|T|}$. Thus

$$
\sum_T|\widehat u(T)|\leq\sum_T\mathbb{E}|D_Tu|\leq\sum_T 2^{|T|}\mathbb{E}|D_Tu|^2=\sum_S 3^{|S|}\widehat u(S)^2.
$$

The equality follows from Parseval and the binomial theorem. Denote the last moment by $M(u)$. For a sign $f$, Jensen applied to $1/|\widehat f(S)|$ under its Fourier law gives $H(f)\leq2\log_2\sum_S|\widehat f(S)|\leq2\log_2 M(f)$.

Take $r\geq1$ controls and $N=2^r$ data bits. Let $B$ indicate that all controls are positive and $\chi$ be the product of all data bits. Set $q=2^{-r}$ and

$$
f=1+B(\chi-1).
$$

Each data bit has influence $q$. A control is pivotal when the other controls are positive and the parity is negative, also with probability $q$. Hence $I(f)=q(N+r)$. The coefficient at the empty set is $1-q$. The other nonzero coefficients are $-q$ on nonempty sets of controls and $q$ on the full set of data bits joined to any set of controls. Thus $M(f)\geq q3^N$ while $I(f)\to1$. The actual entropy is $-(1-q)^2\log_2((1-q)^2)+2r(2N-1)q^2$, which tends to zero.

### A bound that survives this example

Use the single indicator $B(1-\chi)/2$ of degree at most $d=N+r$ and probability $q/2$. In Section 3 take $R=2^{1/d}$. The bound gives

$$
H(f)\leq d\log_2(1+12q)\leq\frac{12}{\ln 2}I(f).
$$

More generally, for indicators of degrees at most $d$, write $K$ for their number active. If $\ln\mathbb{E}[25^K]\leq A\mathbb{E} K$ and $I(f)\geq c d\mathbb{E} K$ with $c>0$, then $H(f)\leq A I(f)/(c\ln 2)$. For independent indicators one can use $A=24$ by multiplying their expectations of $25^{B_i}$.

### Where this method stops

Encoding the individual input bits as the indicators gives $d=1$ and $\mathbb{E}[25^K]=13^n$. Even optimizing $R$ in the indicator bound costs at least $2n$ bits since $(1+(1+2R)^2)/2>R^2$. For odd majority every bit matters, yet $I(f)=n2^{1-n}\binom{n-1}{(n-1)/2}=O(\sqrt{n})$ since a flip matters exactly at a tie among the other inputs. Sections 6-7 go further by ruling out a uniform bound of this form even after optimizing the polynomial for any fixed number of copies.


---

## 5. What changes with many copies

For each $m\geq1$, define $\lambda_m(f)$ by applying the polynomial bound in Section 3 to $F_m$ and measuring cost per copy. Take the infimum over all the indicated integer-valued coefficients and radii,

$$
\lambda_m(f)=\inf_{P(1)=F_m,\ R>1}\frac{\ln B_R(P)}{m\ln R},\qquad \deg_x a_j\leq j.
$$

Every $\lambda_m$ is at most $n$ by the monomial $z^{mn}F_m$. The quantity differs from $A_m$ in Section 1. Here the polynomial must recover the function exactly at one. The correlation condition in Section 1 allows error and arbitrary scale.

**Proposition 3.** The limit of $\lambda_m$ exists and equals its infimum over $m$. It also equals the infimum of the real numbers $L\geq0$ for which there exist $c>0$ and integer-valued $g_m$ for every sufficiently large $m$ satisfying

$$
\deg g_m\leq mL,\qquad \|g_m-F_m\|_2\leq e^{-cm}.
$$

Write $\lambda_\infty(f)$ for this common value. Then $H(f)\leq2\lambda_\infty(f)$. For signs $u,v$ on disjoint bits, $\lambda_\infty(uv)\leq\lambda_\infty(u)+\lambda_\infty(v)$.

### From a polynomial to approximations

Fix a block size $b$ and one polynomial for $F_b$ at radius $R$. For any $L>\ln B_R/(b\ln R)$ choose $L'$ strictly between that quotient and $L$. Apply the truncation proof in Section 3 to $k$ copies of the polynomial with cutoff $kbL'$. The error decays exponentially in $k$. For $m=kb+r$, $0\leq r<b$, multiply by $F_r$ on the leftover blocks, interpreting $F_0=1$. This preserves the norm of the error and adds degree at most $rn$. Thus the degree is at most $mL$ eventually and the error is at most $e^{-cm}$ for some $c>0$. The infimum of approximation rates is at most $\inf_b\lambda_b$.

### From approximations to a polynomial

Given the displayed approximations for a fixed $L$, let $k=\deg g_m$ and use

$$
P_m(z,x)=z^k g_m(x)+z^{mn}(F_m(x)-g_m(x)).
$$

Take $n\geq1$ and $R=e^{c/(2n)}$. On the circle the norm is at most $R^k(1+e^{-cm})+e^{-cm/2}$. Therefore $\limsup_m\lambda_m\leq L$. This closes the chain of inequalities. Proposition 2 and the product law $H(F_m)=mH(f)$ give the entropy assertion. Finally, multiplying approximants on disjoint blocks adds the degrees. The error is at most the first error times the second norm, plus the second error. It still decays exponentially, proving the product assertion.

---

## 6. A limitation for every prescribed block count

**Proposition 4.** Fix any positive integer $M$. For each $D=2^\ell$ with $\ell\geq2$ there is an explicit sign $f$ such that

$$
\lambda_m(f)\geq D/2\quad(1\leq m\leq M),\qquad \lambda_\infty(f)\leq\frac{6}{\ln 2}I(f).
$$

Here $I(f)\to0$ as $D\to\infty$, uniformly in the chosen $M$. Multiplying by a fresh fair sign gives a balanced example with influence tending to one, the same entropy, and the same lower bound for $m\leq M$.

Thus no fixed finite choice of block counts suffices for this particular polynomial estimate uniformly in dimension. The threshold $M$ is specified before constructing the function. For each fixed function the obstruction eventually disappears in this example.

### Construction at two different scales

Take $2\ell$ disjoint blocks of $D$ bits. Let $A$ be the event that the product of the bits in each block is positive. Put $q=\Pr(A)=D^{-2}$ and $h=1-2\mathbf{1}_A$. Choose $N$ to be the smallest power of two at least $D$ satisfying

$$
\frac{q^M N}{16\ln N}\geq MD/2.
$$

Such an $N$ exists since $N/\ln N$ tends to infinity. On fresh inputs let $B$ indicate that $s=2\log_2 N$ new control bits are all positive. Let $\chi$ be parity on $N$ further data bits. Set $v=1+B(\chi-1)$ and $f=hv$.

Each bit of $h$ is pivotal precisely when the other $2\ell-1$ blocks all have positive parity. Each bit of $v$ has influence $N^{-2}$ as in Section 4. The two factors depend on disjoint inputs, so

$$
I(f)=4\ell D q+(N+s)N^{-2}\longrightarrow0.
$$

### Small cost in the limit

For a single indicator $U$ of degree at most $d\geq1$ and mean $p$, the polynomial $1-2z^d U$ at $R=2^{1/d}$ has $B_R^2\leq1+24p$. Consequently $\lambda_1(1-2U)\leq (12/\ln 2)dp$.

For $h$ use $d=2\ell D$ and $p=q$. For $v$ use $U=B(1-\chi)/2$, $d=N+s$ and $p=N^{-2}/2$. In both cases $2dp$ is the influence. Proposition 3 gives the claimed upper bound on $\lambda_\infty$. In particular $H(f)\to0$. For the balanced version, multiplying by a fair bit adds one to influence, leaves the entropy unchanged and adds at most one to the limiting cost.

---

## 7. Proof of the finite-block obstruction

Fix $1\leq m\leq M$ and any admissible $P=\sum_j a_j z^j$ for $F_m$. Let $t=\ln R>0$. All expectations below use the uniform input law unless a density is specified.

### Large radii

Project onto the span of characters containing every data bit from every copy of $v$. This is an orthogonal projection $\Pi$. The projected part of $F_m$ is the product of the $hB\chi$ terms, with norm $N^{-m}$. Each contributing character has degree at least $mN$. Hence $z^{-mN}\Pi P(z)$ is a polynomial. The maximum principle, pairing it with the unit vector in the direction of $\Pi F_m$, gives $B_R\geq R^{mN}N^{-m}$. For $t\geq2\ln N/N$ the cost per copy is at least $N/2$.

### Small radii

For one copy change the density on the first $2\ell$ blocks to $w=1/(2q)$ on $A$ and $w=1/(2(1-q))$ elsewhere. Under this law $h$ has mean zero. Moreover $\mathbb{E}[wh\chi_S]=0$ for every character of degree below $D$ on these blocks. Indeed, $wh$ is a function of the block parities with zero constant coefficient. Every other coefficient uses at least one full block.

Take the product density $W$ across all $m$ copies. A character of degree below $mD$ touches fewer than $D$ bits of the first group in at least one copy. Independence gives $\mathbb{E}[WF_m a_j]=0$ for $j<mD$. This argument and the projection above still work with an extra fair sign in each copy.

Put $K=\sum_j a_j^2$, $L=\sum_{j<mD}a_j^2$, and $\delta=\mathbb{E} K-1$. Pointwise $a_j^2-F_m a_j\geq0$ by integrality, and these differences sum to $K-1$. Thus $\delta\geq0$ and

$$
\mathbb{E}[WL]\leq\mathbb{E}[W(K-1)],\qquad \mathbb{E} L\leq\frac{\max W}{\min W}\delta\leq q^{-m}\delta.
$$

Averaging over the circle gives $B_R^2\geq\sum_j R^{2j}\mathbb{E} a_j^2$. If $\delta<q^m/2$, the expected mass at indices at least $mD$ is at least $1/2$. Therefore $B_R^2\geq (1+R^{2mD})/2\geq R^{mD}$.

If $\delta\geq q^m/2$, then $\ln B_R\geq\ln(1+q^m/2)/2\geq q^m/8$. For $t<2\ln N/N$ the cost per copy is at least $q^M N/(16M\ln N)\geq D/2$. This finishes all cases.

**Scope.** The divergence just proved concerns a sufficient upper estimate. The actual ratios in this example are bounded. The equivalent criterion in Section 2.1 still requires a universal bound on the cost of correlated integer approximations or a proof that this cost relative to influence is unbounded in the limit.
