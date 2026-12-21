# Recovering a sparse ternary function from the global law

This is a converse for the structured tests in [FLOW §5](FLOW.md). We use natural logarithms, converting explicitly to bits when using [the deficit theorem](DEFICIT.md). The proof does not assume that the local coordinate sets are independent.

Consider $N=2^d+1$, $L=\ln N$, $a=3/\ln2$, $G$ as in SELECTOR and $m=|G|=N(N-1)(N-2)$. Take any odd, $G$-invariant real $b_N$ of norm one whose nonzero Walsh labels satisfy
$$
 |S|/L\to v>0,\qquad -\ln|\widehat b_N(S)|/L\to w
$$
uniformly on the support. Suppose every label is contained in a translate of one coordinate set of size $s\le cL$ for fixed $c$, with distinct translates indexed by the group and overlap at most 13. Suppose also $b_N$ tends in law to $X=Y_+-Y_-$, with $Y_\pm$ independent Poisson of mean $1/2$. Then
$$
                 v\ge a/2,\qquad w\ge3,\qquad
                 v=a/2\ \Longrightarrow\ w=3.                    \tag{1}
$$
For any fixed $v>a/2$ let $W(v)$ be the supremum of such $w$ over sequences, allowing any finite $c$ depending on the sequence. In terms of the potentially infinite optimal FEI constant $C$ in nats, we have
$$
                 3+(v-a/2)C/2\ \le\ W(v)\ \le\ vC-3 .             \tag{2}
$$
Hence finiteness at **one** $v>a/2$ suffices. The endpoint in (1) does not imply finiteness away from it. In contrast to (2), the endpoint is unconditional. We give a precise reason why the dependence on $c$ matters below.

## 1. Decomposing the Fourier support

For large $N$, every positive label has degree above 13 and hence a unique translate. Write $b_N=\sum_{j\in G} U_j$ by its orthogonal decomposition according to those translates. Each $U_j$ is odd, depends on the $s$ inputs in its translate and has $\mathbb E U_j^2=1/m$ by symmetry. They have the same law. For any fixed $k$, each $U_j$ has zero mean conditioned on any $13k$ of its inputs for large $N$, because its degrees exceed $13k$.

Let $U$ denote a single term on its own cube. We claim for every fixed real $t$ that
$$
  \mathbb E e^{it b_N}-(\mathbb E e^{itU})^m\to0 .                 \tag{3}
$$
Take a fixed $A\ge1$ and replace each term by $Z_j=U_j\mathbf1_{\{|U_j|\le A\}}$. The total $L^1$ cost is at most $1/A$ using the sum of second moments. The same bound holds for independent copies. For every fixed integer $k$ compare the $k$th moments of the two truncated sums. In a tuple of $p\le k$ distinct images with multiplicities $r_j\ge1$, condition on all positions shared by any two of them. At most $13(k-1)$ positions in each term are exposed. The remaining inputs are disjoint. For multiplicity one, the conditional expectation of $Z_j$ in absolute value is at most $2^{13k}/(mA)$ by the conditional mean zero of $U_j$ and the bound on $\mathbb E U_j^2$. For $r_j\ge2$ the conditional absolute moment is at most $2^{13k} A^{r_j-2}/m$. These bounds use only that fixing $h$ independent fair signs costs a factor at most $2^h$ on nonnegative expectations. Thus the joint moment in absolute value is bounded by $O_{A,k}(m^{-p})$, also for independent copies. All but a fraction $O_k(s^2/N)$ of choices of distinct images are disjoint by transitivity. Counting the finitely many multiplicity patterns shows that the difference of each fixed moment tends to zero.

Here the truncation permits a rigorous passage from moments to characteristic functions. The independent truncated sum $Z'$ has $\sup_N\mathbb E e^{B|Z'|}<\infty$ at every fixed $B>0$. Indeed each summand is centered by oddness and has exponential moment at $\pm B$ at most $1+B^2e^{BA}/(2m)$ by Taylor's theorem. For fixed $t$ approximate both characteristic functions by their Taylor polynomials of degree $2k-1$. The absolute remainders are at most $|t|^{2k}$ times the $2k$th moments divided by $(2k)!$. First send $N$ to infinity at fixed $k$. Comparing these moments with those of $Z'$ bounds the limsup of the two errors together by a constant times $(|t|/B)^{2k}$, with $B>|t|$. Send $k$ to infinity at fixed truncation, and then $A$ to infinity using the $L^1$ cost. This proves (3). No exponential moment of the original sum is required.

## 2. Quantization from two frequencies of the characteristic function

The assumed convergence and (3) give
$$
           m\mathbb E(1-\cos(tU))\ \longrightarrow\ 1-\cos t .
$$
Indeed $\mathbb E e^{itU}$ is real by oddness and differs from one by at most $t^2/(2m)$. The limiting characteristic function of $X$ is $\exp(\cos t-1)$, so logarithms give the assertion. Define a probability measure on the values of $U$ by weighting them with $mU^2$. Under that measure the bounded continuous function $(1-\cos ty)/y^2$, extended at zero by $t^2/2$, has limiting expectation $1-\cos t$.

At $t=2\pi$ the limiting expectation is zero. On every bounded interval this forces the mass to concentrate near **nonzero** integers, since the function is strictly positive elsewhere. At $t=\pi$ the limiting expectation is two. At $\pm1$ this second function is two, at other nonzero integers it is at most $1/2$, and it tends to zero at infinity. To see the resulting concentration explicitly, remove a large tail where the second function is at most $1/2$, and on the remaining compact interval take disjoint small neighborhoods of the nonzero integers. Off these neighborhoods the first test forces vanishing mass. Within them the second test is bounded by $2+\epsilon$ near $\pm1$ and $1/2+\epsilon$ elsewhere. Its limiting mean of two forces the mass outside any prescribed neighborhoods of $\pm1$ to tend to zero as $\epsilon\downarrow0$.

Round to $Z=\operatorname{sgn}(U)\mathbf1_{\{|U|>1/2\}}$. This is odd and
$$
                 m\mathbb E(U-Z)^2=o(1),\qquad
                 m\Pr(Z\ne0)\to1.                                 \tag{4}
$$
For the first assertion, $(y-Z(y))^2/y^2\le1$ and tends to zero near $\pm1$. The second follows by the norm triangle inequality. Since $s=O(L)$, Parseval and (4) also give
$$
        \mathcal D(Z)=\sum_T |T|\widehat Z(T)^2
                                      =(v+o(1))L/m.                \tag{5}
$$
Indeed the energy of the error is at most $s$ times its squared norm. A larger size cap without a rate in (4) would not suffice here.

## 3. Applying the boundary and entropy estimates

On the local cube take $A=\{Z=1\}$, of probability $\mu=(1+o(1))/(2m)$. Its normalized spectrum has half of its mass on odd labels, since the odd part of $\mathbf1_A$ is $Z/2$. At even labels the normalized probability is at most $\mu$. In units of nats the normalized entropy $h(A)$ satisfies
$$
                         h(A)\ge (w-o(1))L.                         \tag{6}
$$
Indeed, for any fixed $\epsilon>0$ at most $m^{-1}O(e^{(2w-2\epsilon)L})$ local coefficients of $Z$ have magnitude above $e^{-(w-\epsilon)L}$ by (4). Their total squared mass for $U$ is $o(1/m)$ by the uniform coefficient hypothesis. By (4) their mass for $Z$ is also $o(1/m)$. On all other odd labels the normalized probabilities $\widehat Z(T)^2/(4\mu)$ are at most $\exp[-(2w-3-2\epsilon-o(1))L]$. The even half contributes at least $(3/2-o(1))L$. Adding and sending $\epsilon$ to zero proves (6). Also $w\ge3$, since $|\widehat Z(T)|\le\Pr(Z\ne0)=(1+o(1))/m$. If $w<3$ then $U$ has at most $m^{-1}\exp((2w+o(1))L)$ nonzero labels, on which the squared mass of $Z$ would be $o(1/m)$, contradicting (4).

Let $j=J(Z)=\sum_i\mathbb E|D_i Z|$ with the half-difference. The sign $2\mathbf1_A-1$ has influence exactly $j$. Indeed across each edge the sum of absolute differences for the two indicators of the positive and negative sets equals the absolute difference of $Z$, and oddness makes their total costs equal. Hence the boundary per point in $A$ is $j/(2\mu)$. Also $j\le2\mathcal D(Z)$ by integrality of the edge differences. Using [DEFICIT](DEFICIT.md), the boundary per point is at least $\log_2(1/\mu)=(a+o(1))L$ and at most $(2v+o(1))L$ by (5). This proves the first inequality of (1).

If $2v=a$, the excess boundary $D$ of $A$ is $o(L)$ and $s=O(L)$. Equation (2) of DEFICIT gives $h(A)=\ln(1/\mu)+o(L)=(3+o(1))L$ in nats. This proves the endpoint claim by (6). More generally the same bound controls $w-3$ by a quantity tending to zero as $2v-a\downarrow0$ for a **fixed** size constant $c$. It gives no uniform continuity over all $c$.

If $C<\infty$, [INDICATORS (1)](../vector/INDICATORS.md) converted to nats gives
$$
        h(A)+\ln(1/\mu)\le C\,j/(4\mu)\le (Cv+o(1))L .
$$
This proves the upper bound in (2). The lower bound for $v>a/2$ follows by [FLOW](FLOW.md) with $z=v-a/2$ and arbitrary seeds. The endpoint is nonvacuous. In that construction use a one-bit sign and $m'=\lfloor\sqrt L\rfloor$ product copies in place of $m$ from FLOW. The marks are unbiased, the same factorial proof gives $X$, and the data degree is exactly $m'$ with zero surprise. The projected words then have $v=a/2$ and $w=3$.

## 4. A quantitative restriction on the remaining gap

If $u=2v-a>0$ and $s\le cL$, (2) of DEFICIT and (6) imply
$$
            w-3\le (\ln2)\,u
 \left[\tfrac12\log_2(c/u)+12\log_2(2+\log_2(c/u))+34\right]
                                                                    \tag{7}
$$
when $u\le c$. Indeed the bound in DEFICIT is increasing in the deficit for fixed dimension. Differentiating $D F(\log_2(s/D))$ gives $F-F'/\ln2>0$ for $F(x)=x/2+12\log_2(2+x)+34$ on $x\ge0$. If $u>c$ use $D\le s$ and replace $u$ by $c$. The same inequalities hold with limit superiors by taking subsequences. In particular this result loses a factor depending on $c$ precisely where the lower construction in (2) allows templates of size proportional to $n/I(f)$ for arbitrary seeds. This is a genuine restriction of the endpoint theorem.
