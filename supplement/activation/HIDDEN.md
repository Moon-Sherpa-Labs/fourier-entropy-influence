# An obstruction in the space of gate outputs

**Result.** There are Boolean signs presented by $N$ indicator gates for which the cost $M$ in [the product estimate](../signed/PRODUCTS.md) is at most a constant times influence, yet both of these approaches fail on the given gates.

1. The joint activation condition (3) cannot hold for any fixed parameter, even if all the individual costs can be chosen arbitrarily large.
2. Even a real polynomial approximating the sign in mean square as a function of the **gate outputs** requires degree at least $c\sqrt{N\log_2 N}$. Influence is only $O((\log N)^2)$. The obstruction persists for joint approximation on arbitrarily many independent copies.

These claims concern the given presentation. Conditioning on the shared inputs gives a direct constant entropy bound for the same signs. The proof does not impose these gates on an arbitrary competing representation. In particular there is no obstruction here to approximation by polynomials in the original input bits, or to the Fourier entropy-influence conjecture.

## 1. The construction

Take $r\ge16$ a power of two and $N=2^r$. All underlying bits are uniform and independent. Let $U$ indicate that a block of $r$ controls is all ones. Let $B$ be uniform on $\{0,\ldots,2N-1\}$, using $r+1$ bits. Select a threshold $T$ equal to $r$ when $U=0$, and $\min(B,N)$ when $U=1$. With independent $r$-bit words $Y_1,\ldots,Y_N$ interpreted as integers from 0 to $N-1$, put
$$
 J_j=\mathbf1_{\{Y_j<T\}},\qquad K=\sum_j J_j,\qquad f=(-1)^K.
$$
The $J_j$ are exchangeable, and given $T$, $K$ is binomial with parameters $N,T/N$. Their common mean satisfies
$$
 (1-1/N)r/N\le\mu\le(r+1)/N.
$$
The event $U=1,B\ge N$ forces all gates to be active and has probability $1/(2N)$.

Each $J_j$ depends on at most $3r+1$ bits. For an indicator depending on $D$ bits, all coefficients are multiples of $2^{-D}$, so $\|\widehat J\|_1\le2^D\mu$. Thus $d_j=3r+1$ is admissible in the product bound and $M\le(3r+1)(r+1)$.

Write $b=r-\log_2 r$. Given $U=0$, each gate tests that $b$ specified bits are zero. The $N$ signs on disjoint data have total influence $2rb$, since each tested bit is pivotal with probability $2^{1-b}$. On $U=1$ data influence is at most $Nr$. The other inputs contribute at most $2r+1$. Hence
$$
 2(1-1/N)rb\le I(f)\le 2rb+3r+1 .
$$
In particular $I(f)\ge r^2/2$ and $M\le 8I(f)$. Thus the missing condition in the old product proof cannot be inferred from an economical total cost alone.

## 2. No choice of individual rates fixes the joint moment test

Use any proposed $k\ge1$ and any finite rates $d_j\ge1$. With $\rho=(4k-1)/(4k+1)$ let
$$
 a_j(t)=\Re\left(1-\frac{(1-\rho)e^{-itd_j\ln2}}{1-\rho e^{-itd_j\ln2}}\right).
$$
As in the earlier proof $0\le a_j\le5/4$. Its average over one period is 1 by the absolutely convergent geometric series. Even if the periods are incommensurate, the average of the finite sum on $[0,L]$ tends to $N$ as $L\to\infty$. At some height $t$, therefore, $A=\sum_j a_j(t)\ge N/2$.

At that height the event forcing every gate on gives
$$
 \ln \mathbb E \prod_j(1+J_j a_j/k)
 \ge -\ln(2N)+\sum_j\ln(1+a_j/k)
 \ge -\ln(2N)+\frac{4A}{9k}.
$$
Here $\ln(1+x)\ge x/(1+x)$. The right-hand side of the proposed condition (3) is $8\mu A/k$. For $r\ge16$, $8\mu\le1/9$. Consequently the condition would require
$$
 k\ge A/(3\ln(2N))\ge N/(6\ln(2N)).
$$
The same obstruction works for any list of indicators that are simultaneously active with probability $\gamma>0$ and have maximum activation probability at most $1/72$, replacing $\ln(2N)$ by $\ln(1/\gamma)$ and $N$ by the number of indicators. For the special case $\gamma=1$ the maximum activation hypothesis is impossible.

## 3. A lower bound for every real polynomial in the gates

Let $P$ be any real polynomial of total degree $D$ in $J_1,\ldots,J_N$. Assume
$$
 \mathbb E(P-f)^2\le 1/64 .
$$
We will prove
$$
 \boxed{\displaystyle D\ \ge\ \frac{\ln2}{16\sqrt2}\sqrt{Nr}.} \tag{4}
$$
First reduce powers of individual outputs using $J_j^a=J_j$ for $a\ge1$. Average the polynomial over permutations of the $N$ gate coordinates. The law and target are invariant, so Jensen's inequality does not increase the error. A symmetrized product of $u$ distinct gates is $\binom K u/\binom N u$, giving a univariate polynomial $p(K)$ of degree at most $D$. If $D>N$ the claim is immediate. Write $s=2r$.

### The frequent branch controls a high finite difference

For $0\le t\le s$ let $p_t=2^{-s}\binom{s}t$ and $q_t=\binom Nt(r/N)^t(1-r/N)^{N-t}$. The ratio $q_t/p_t$ takes its minimum at $t=r$ and $r+1$. Indeed the ratio of consecutive ratios is
$$
 \frac{(N-t)r}{(N-r)(2r-t)},
$$
which is less than one before $r$ and greater than one after $r$. The binomial with probabilities $q_t$ has mode $r$, mean $r$ and variance at most $r$. At least $3/4$ of its mass lies within $2\sqrt r$ of $r$, by Chebyshev's inequality. This gives $q_r\ge3/(20\sqrt r)$. Also $p_r\le1/\sqrt{r+1}$ by induction from $r=0$ using the central-probability ratio $(2r+1)/(2r+2)$. It follows that
$$
 \Pr(K=t)\ge(1-1/N)q_t\ge (3/40)p_t .
$$
Thus for $Z\sim\mathrm{Bin}(s,1/2)$, the mean squared error of $p(Z)$ is at most $40/(3\cdot64)<1/4$. By Cauchy-Schwarz,
$$
 |\Delta^s p(0)|=\left|\sum_{t=0}^s(-1)^{s-t}\binom st p(t)\right|\ge 2^{s-1}.
$$
Indeed replacing $p(t)$ by $(-1)^t$ gives absolute value $2^s$ and the error is at most half this value. Here $\Delta$ is the unit forward difference.

### The rare branch controls the whole interval

For every integer $t$ from 0 to $N$, the event $U=1,B=t$ has probability $1/(2N^2)$. Conditional on that event the binomial distribution of $K$ has a mode at $t$, hence probability at least $1/(N+1)$ there, including the two degenerate endpoints. Thus
$$
 \Pr(K=t)\ge1/(4N^3),\qquad
 |p(t)|\le1+N^{3/2}/4\le2N^{3/2}.
$$
Only integer values were controlled. To obtain a bound on an interval without assuming anything about polynomial oscillation between grid points, use the Bernstein polynomial
$$
 Q(z)=\sum_{t=0}^N\binom Nt z^t(1-z)^{N-t}p(t).
$$
This has degree at most $D$, since the binomial expectation of $\binom K j$ is $\binom N j z^j$ and these binomial polynomials form a basis. In fact $[z^s]Q=\binom N s\Delta^s p(0)$ by expanding the powers of $1-z$. On the entire real interval $[0,1]$, $|Q|\le2N^{3/2}$ by convexity.

### Comparing the coefficient to the interval bound

For any polynomial $Q$ of degree at most $D$ bounded by $L$ on $[0,1]$, and $0<\eta\le1$, one has
$$
 \max_{|z|=\eta}|Q(z)|\le L e^{4D\sqrt\eta}.
$$
To verify this, put $w=2z-1$ and solve $2w=v+v^{-1}$ with $|v|\ge1$. On $|v|=1$ the Laurent polynomial $v^{-D}Q((2+v+v^{-1})/4)$ has absolute value at most $L$. As a polynomial in $1/v$ it has the same bound for $|v|\ge1$ by the maximum modulus principle. Moreover
$$
 |v|\le |w|+\sqrt{|w^2-1|}
 \le 1+2\eta+2\sqrt{\eta(1+\eta)}
 =(\sqrt{1+\eta}+\sqrt\eta)^2
 \le e^{2\sqrt\eta}.
$$
The last step follows by integrating $(1+u^2)^{-1/2}\le1$ from zero to $\sqrt\eta$. This actually proves the sharper exponent $2D\sqrt\eta$, so the displayed weaker bound follows as well.

Now choose $\eta=s/N$. Cauchy's coefficient estimate and $\binom N s\ge(N/s)^s$ give
$$
 2^{s-1}\le \eta^s\binom N s |\Delta^s p(0)|
 \le 2N^{3/2} e^{4D\sqrt{s/N}}.
$$
Since $N=2^r$ and $s=2r$, this implies $4D\sqrt{2r/N}\ge(r/2-2)\ln2\ge(r/4)\ln2$. This proves (4).

## 4. Allowing joint polynomials on many copies does not remove this obstruction

For the fixed sign above, work in the finite $L^2$ space of the law of the gate vector. Every pattern has positive probability because the count has full support and the law is exchangeable. Let $V_j$ be the span of degree at most $j$ polynomials in the gate outputs, put $V_{-1}=0$, and let $f_j$ be the orthogonal component of $f$ in $V_j\ominus V_{j-1}$. All functions on the gate cube are in $V_N$, so $\Pr(W=j)=\|f_j\|_2^2$ defines a probability distribution.

If $L=(\ln2)\sqrt{Nr}/(16\sqrt2)$, the preceding result gives $\Pr(W\ge\lceil L\rceil)>1/64$ by considering the best polynomial of degree $\lceil L\rceil-1$. Thus $\mathbb EW>L/64$.

On $m$ independent copies the squared norm of the projection of $\prod_{\ell=1}^m f^{(\ell)}$ onto total gate degree at most $d$ is exactly
$$
 \Pr(W_1+\cdots+W_m\le d)
$$
for independent copies of $W$. Indeed the total-degree space is the orthogonal sum of tensor products of the successive difference spaces with total index at most $d$. Both inclusions follow by expanding monomials by blocks and observing that a tensor product of degree-$j_\ell$ factors has degree at most $\sum j_\ell$. Cauchy-Schwarz therefore bounds normalized correlation with every such polynomial by the square root of the displayed probability.

For each fixed proposed factor $B_0<\infty$, choose $r$ large enough that $B_0 I(f)<L/64$. For that sign, normalized correlations tend uniformly to zero for degree at most $B_0 m I(f)$ as $m\to\infty$ by the weak law. This includes integer polynomials in those gates, even with unrestricted norm. The order of the choices matters.

## 5. Conditioning resolves the example

Fixing the $2r+1$ shared bits makes the data blocks independent. For a partition by fixing $h$ bits, the Fourier label on the remaining coordinates has the average of the restricted spectral laws by Parseval in the fixed coordinates. Its entropy is at most the mean of the restricted entropies plus $h$ by adjoining the assignment. Recovering the full label costs at most a further $h$. Thus
$$
 H(f)\le 2(2r+1)+\mathbb E_{U,B} H(f\mid\text{fixed shared inputs}),
$$
where the last term is Fourier entropy of the restricted signs, not a probabilistic conditioning of the original spectral label.

On the ordinary branch, the spectra multiply across the $N$ disjoint subcube tests. Each test has nonempty squared mass $4q(1-q)$ for $q=r/N=2^{-b}$, with every nonempty supported coefficient of magnitude $2q$. Its nonempty entropy is $8q(1-q)(b-1)$. The empty term is at most $4q/\ln2$. On the rare branch bound the entropy by the number $Nr$ of data bits. Consequently $H(f)\le4r+2+8r(b-1)+4r/\ln2+r\le 8r^2+4r$ for $r\ge16$. The lower influence bound gives $H(f)\le17 I(f)$.

The selector partition with $2^{2r+1}$ cells can also be shortened by using just one cell for $U=0$. See [the partition argument](PARTITIONS.md) for the more general version. This example motivates using information in the original inputs that is unavailable to a polynomial restricted to the output indicators.
