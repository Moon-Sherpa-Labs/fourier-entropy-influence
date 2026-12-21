# Fourier coefficients at a fixed binary precision

Research draft for review. The universal Fourier entropy-influence inequality is unresolved here.

## Main results

For a nonconstant sign function on the uniform cube let $B$ be its Fourier support and let $s(S)=|S|$. Let $a_S$ be the Fourier coefficient and $p_S=a_S^2$. Write $d_S$ for the smallest nonnegative integer $d$ with $2^d a_S$ integral. All logarithms are in base two. The entropy is $H=\sum_{S\in B}p_S\log(1/p_S)$ and the influence is $I=\sum_{S\in B}s(S)p_S$.

* For every $j\ge1$ the coefficients with $d_S\ge j$ can be paired, by a permutation of this set, so that each pair has combined degree at least $j+1$. The permutation can depend on $j$.
* For any affine subspace $C$ of codimension $t$ in the space of Fourier indices, the precision parameters $d_S+1-t$ on $B\cap C$ obey a partial sum inequality against twice the degrees. Both lists are sorted in decreasing order separately.
* As a result, an arbitrary partition into affine cells gives an entropy bound. Large amplitude variation is allowed inside a cell. The bound uses the uniform mean degree inside each occupied cell, weighted across cells by their true spectral mass.
* The loss from passing to these uniform means can grow without bound relative to influence. Odd majority gives an explicit obstruction, even if the affine partition is optimized.

The starting point is the incidence matrix argument in [Potapov's paper on plateaued functions](https://arxiv.org/abs/2609.21563). The proof below works with all the different denominators simultaneously. This draft does not claim priority.

## 1. The integer matrix

Identify indices with subsets of $[n]$ or with their binary vectors. For any $U\subseteq[n]$, the following sum is an average on a coordinate face,
$$
\sum_{S\supseteq U}a_S
=2^{-|U|}\sum_{x\in\{\pm1\}^U} f(x,\mathbf1_{U^c})\chi_U(x).
$$
When $U$ is nonempty the numerator is even. At $U=\varnothing$ the sum is $f(\mathbf1)$.

First consider a cell $C$ cut out by $t\ge1$ independent parity tests. The indicator of $C$ has a signed Fourier expansion with $2^t$ terms of magnitude $2^{-t}$ on the index cube. Consequently
$$
\sum_{S\in C,\ S\supseteq U} a_S\ \in\ 2^{1-t-|U|}\mathbb Z .
$$
Indeed the signed averages now evaluate $f$ at translates of the face above. There are $2^{t+|U|}$ summands, each a sign, with repetitions allowed.

For $t=0$ and nonconstant $f$ that is not a signed character, replace one nonzero coefficient by $a_{S_0}-f(\mathbf1)$. No denominator changes, the total sum becomes zero, and all nonempty face sums change by integers. The displayed divisibility then holds also for $t=0$. The modified coefficient is used only to certify denominators. A nonconstant signed character satisfies the claims directly since $d_S=0$ and $s(S)\ge1$.

Put $B_C=B\cap C$ and denote the possibly modified coefficients by $b_S$. Form the square matrix $Z$ on $B_C$ with $Z_{US}=\mathbf1_{\{U\subseteq S\}}$. Ordering by size makes it triangular with diagonal one, so its inverse has integer entries. The matrix
$$
K= Z\operatorname{diag}(b_S) Z^{\mathsf T}
$$
satisfies $2^{t-1+s(U)+s(V)}K_{UV}\in\mathbb Z$. This follows by applying the divisibility to $U\cup V$.

## 2. Denominator sums and the pairing

**Partial sums.** Write $d_1^*\ge\cdots\ge d_m^*$ and $s_1^*\ge\cdots\ge s_m^*$ for the two sorted lists on $B_C$. For each $1\le k\le m$,
$$
\sum_{i=1}^k(d_i^*+1-t)\le 2\sum_{i=1}^k s_i^*.
$$
To see this, multiply row $U$ by $2^{s(U)}$ and column $V$ by $2^{s(V)+t-1}$. All entries become integers. Thus each $k$-row, $k$-column minor of $K$ becomes an integer when multiplied by
$2^{2\sum_{i\le k}s_i^*+k(t-1)}$.
By the Cauchy-Binet formula, the minors of $Z^{-1}K Z^{-\mathsf T}$ are integer linear combinations of these minors. One such minor is the product of the $k$ coefficients with largest denominators. The numerator of their reduced product is odd, so the asserted exponent must be at least $\sum_{i\le k} d_i^*$.

**Pairing.** Fix $j\ge1$. Let $D=\{S\in B_C:d_S\ge j\}$ and $h=j+1-t$. For every integer $u$ with $0\le u<h$,
$$
\#\{S\in D:s(S)\le u\}\le \#\{S\in D:s(S)\ge h-u\}.
$$
Take $Z$ now indexed just by $D$, and put $c_S=2^{j-1}b_S$. The entries of $Z\operatorname{diag}(c_S)Z^{\mathsf T}$ with $s(U)+s(V)<h$ are integers by Section 1. The omitted terms from $B_C\setminus D$ were integers after scaling.

Suppose the count inequality failed. There would be integers $z_U$ indexed by $U\in D$ of size at most $u$, with at least one odd, such that
$$
L_S=\sum_{U\subseteq S}z_U=0\quad\text{for every }S\in D\text{ with }s(S)\ge h-u.
$$
Indeed there are fewer homogeneous equations than unknowns. Clear denominators of a nonzero rational solution and divide out common factors. Extend $z$ by zero on other indices. Then $\sum_{S\supseteq V} c_S L_S$ is integral for all $V\in D$. For small $V$ this uses the integer entries, and for $s(V)\ge h-u$ it vanishes. Invert $Z$ over the integers. Each $c_S L_S$ is integral. Since each $c_S$ has an even reduced denominator, all $L_S$ are even. Invert $Z^{\mathsf T}$ to conclude all $z_U$ are even, a contradiction.

Matching the increasing list of degrees to the decreasing list therefore gives a permutation $\pi$ of $D$ with $s(S)+s(\pi(S))\ge h$. If $h\le0$ this holds trivially.

## 3. A family of entropy upper bounds

Let $\mathcal P$ be any partition of the frequency cube into affine subspaces. The cells may have different codimensions $t_C$. Use $p(C)=\sum_{S\in B_C}p_S$ and the uniform average $\bar s_C=|B_C|^{-1}\sum_{S\in B_C} s(S)$, omitting empty cells. Then
$$
\boxed{H(f)\ \le\ \sum_{C\in\mathcal P} p(C)\big(4\bar s_C+2t_C-2\big).}
$$
For each cell the mean of $\log(1/p_S)$ under the conditional spectral law is at most its mean under the uniform law on $B_C$. This follows because $p$ and $\log(1/p)$ are oppositely ordered. Equivalently, the conditional mean is at most $\log(|B_C|/p(C))$ by the entropy bound for a finite set, and the latter is at most the uniform mean by Jensen. Use $\log(1/p_S)\le 2d_S$ and the full partial sum in Section 2. Multiply by $p(C)$ and sum.

In particular, if the nonzero magnitudes in each cell differ by a factor at most $R$, and the expected number of independent parity tests needed to identify the cell is at most $K I(f)$, then
$$
H(f)\le (4R^2+2K)I(f)-2.
$$
Indeed $\bar s_C\le R^2\mathbb E[s(S)\mid C]$, and on a parity decision tree the number of independent tests along a path is the codimension of its leaf. This includes the case of just one nonzero magnitude with $R=1,K=0$. The bounds concern nonconstant functions. Constants have zero entropy and influence.

## 4. Why optimizing this upper bound cannot settle the conjecture

For majority on $n=2b+1$ signs, all odd sets are in the support and no even sets are. For an odd set $S$ of size $2k+1$, differentiate in one of its bits. The derivative is the indicator that the other bits tie. At a tie, the generating polynomial for the products over all subsets of those bits is $(1-z^2)^b$. Symmetry gives
$$
a_S=\frac{\binom{2b}{b}}{2^{2b}}\frac{(-1)^k\binom b k}{\binom{2b}{2k}} .
$$
In particular all these coefficients have the same binary denominator exponent $2b-\operatorname{popcount}(b)$, where popcount counts binary ones. This follows from $v_2(m!)=m-\operatorname{popcount}(m)$, obtained by summing $\lfloor m/2^i\rfloor$ for $i\ge1$.

For an occupied affine cell of codimension $t_C$, its intersection with the odd sets has dimension at least $n-t_C-1$. A uniformly chosen point of an affine space of dimension $q$ has $q$ independent fair coordinates after selecting pivot columns. Its mean weight is at least $q/2$. Hence
$$
4\bar s_C+2t_C-2\ge 2n-4.
$$
Every partition has this same obstruction. But $I(f)=n\,\binom{2b}{b}2^{-2b}=O(\sqrt n)$. The right side of the boxed bound divided by influence therefore diverges. This is a failure of the estimate. It does not demonstrate diverging Fourier entropy divided by influence.

## 5. The precise role of squared mass

For $r\ge0$ let $W_r=\sum_{S:0<|a_S|<2^{-r}}p_S$. The inequality $W_{K I(f)}\le3/4$ for every sign function and a universal $K$ would imply $H(f)\le2K I(f)$.

Indeed take $m$ independent copies and multiply them. Under the product Fourier law, $m^{-1}\log(1/|a_{S_1}\cdots a_{S_m}|)$ converges in probability to $H(f)/2$. Influence adds. If $H(f)>2K I(f)$ then the corresponding $W$ tends to one. Conversely, a Fourier entropy bound gives such a tail bound by Markov's inequality. The fraction $3/4$ can be replaced by any fixed number strictly between zero and one.

The denominator pairing is exact but controls counts. To reach this last criterion one needs control of the mass of the low-degree coefficients with small magnitude. Numerators, which can vary even when all denominators are identical, cannot simply be discarded.
