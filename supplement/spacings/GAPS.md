# Ignoring absences between selected reports

Use any law $p$ on subsets $S$ of $[n]$, including laws with atoms of very different sizes. Put $d=|S|$, $I=\mathbb E d$, $H=H(S)$ with natural logs. Assign all sites independent continuous uniform times on $[0,1]$, independently of $S$. Test the sites in increasing order, reporting the members of $S$. Write $t_1<\cdots<t_d$ for their times. A prefix through a report includes **all** the negative tests up through that report, unless specified otherwise.

## 1. A bound at two positive ranks

For a particular permutation and a sampled label of positive mass with $d\ge k+b$, $k,b\ge1$, let $P$ be the sites through the $k$th report and $J$ the sites after it through the $(k+b)$th report. Write $A=S\cap P$ and $T=S\cap J$. For an independent label $S'$ of the same law, put
$$
 m=\Pr(S'\cap P=A),\quad v=\Pr(S'\cap P=A,\ T\subseteq S'),
 \quad q=\Pr(S'\cap P=A,\ S'\cap J=T).
$$
These are functions of the sampled path and order. In particular $q\le v\le m$. Then
$$
 \boxed{\displaystyle
 \mathbb E\big[\mathbf1_{d\ge k+b}\ln(v/q)\big]
 \le \Pr(d\ge k+b)(k+b)\sum_{\ell=k}^{k+b-1}\frac1\ell .}           \tag{1}
$$
The left side is defined as zero when the rank is absent. For $b\le k$ the cost given the rank is present is at most $2b$. Larger blocks cost at most $b(1+b/k)$. No bound on maximum degree or alphabet size enters the estimate. It is an average over labels and orders, without conditioning on a particular history.

To prove it, fix all times and list every prefix that ends with report number $k+b$. It has exactly $q$ probability, and its initial part, final reports and last site specify $m,v$ as above. For a real $z$,
$$
                  q\ln(v/q)\le qz+v e^{-z}-q                       \tag{2}
$$
by $\ln x\le x-1$. We can include zero-probability patterns on the right. Use $z=(k+b)\ln(t_{k+b}/t_k)$. The exact terms sum to $\Pr(d\ge k+b)$ for $q$, and after averaging the times the $qz$ terms sum to the right side of (1). Indeed for any fixed label of size $d\ge k+b$, conditional on $t_{k+b}$, the earlier times are ordered uniforms below it. Consecutive ratios $t_\ell/t_{\ell+1}$ have density $\ell x^{\ell-1}$ on $(0,1)$ and hence mean negative logarithm $1/\ell$.

For the loose terms in (2), condition instead on $S'$ with size $d'$ and member times $u_1<\cdots<u_{d'}$. Any compatible exact initial part must end at $u_k$. If the last reported time is $u_{k+j}$ for $j\ge b$, the other $b-1$ reports are chosen among the $j-1$ intervening members of $S'$. The remaining sites after $u_k$ impose no constraints in $v$. Thus the loose sum from $S'$ is at most
$$
                 \sum_{j=b}^{d'-k}\binom{j-1}{b-1}
                          (u_k/u_{k+j})^{k+b}.                    \tag{3}
$$
It is zero unless $d'\ge k+b$. The expectation of the ratio raised to a positive integer $a$ is $(k)_a/(k+j)_a$, where $(x)_a=x(x+1)\cdots(x+a-1)$. This follows from the beta density of the $k$th among $k+j-1$ ordered uniforms scaled by $u_{k+j}$, obtained by counting how many are below it. For $a>b$,
$$
 \sum_{j=b}^\infty \binom{j-1}{b-1}\frac{(k)_a}{(k+j)_a}
 =\frac{(k)_a}{(a-1)!}\int_0^1
           x^{k+b-1}(1-x)^{a-b-1}\,dx
 =\frac{(k)_b}{(a-b)_b}.                                         \tag{4}
$$
For the integral, expand the positive series $\sum_{j\ge b}\binom{j-1}{b-1}x^j=x^b/(1-x)^b$ and use the integer beta integrals. Equation (4) equals one at $a=k+b$. This cancels the total negative term of (2) in expectation and proves (1).

## 2. The first report and a schedule of growing blocks

At the first report take $P=A=\varnothing$ and $b=1$. The sum of loose masses over all first-site possibilities is exactly $\sum_i\Pr(i\in S)=I$. Thus the total cost of replacing $q$ by $v$ at that step is at most $I/e$ even for a fixed order, by $q\ln(v/q)\le v/e$.

Use a first block consisting of the first report if it exists. Thereafter when $k=1,2,4,8,\ldots$ reports have been made, test until $k$ more have occurred or the list is exhausted. The last block may be short. A full block uses $J$ up to its last report. A short block uses the entire remaining set for $J$, and $q=p_S$ on that outcome. A block with zero further reports is a stop. The empty initial label is also a stop. When no sites remain a stop has no information cost.

For all nonempty blocks keep the notation $m,v,q$. Then
$$
 \mathbb E\sum_{\rm nonempty}\ln(v/q)
              \le I/e+3\,\mathbb E(d-1)_+.                       \tag{5}
$$
In fact at fixed $k\ge1$ the loose sum in (2) for outcomes with $b$ further reports, $1\le b\le k$, is bounded by (3) even when $b<k$ and $q$ also requires no later reports. The $t_{k+b}$ in the price is the last **positive** time regardless of where the block ends. Summing (3) in expectation over $b$ costs at most $\sum_{b=1}^k\Pr(d\ge k+b)=\mathbb E\min(k,(d-k)_+)$. The exact $qz$ terms cost at most twice this because for each fixed nonempty outcome length, determined by $d$, the expected log ratio costs at most $2b$. Dropping $-q$ gives (5) by adding the block lengths. One can retain the negative term to subtract the expected number of nonempty blocks after the first.

The information cost of stops is at most $I$. At each node of probability $m$, if its stop probability is $p_0/m$, the term $p_0\ln(m/p_0)$ is at most $m-p_0$. These differences sum to the expected number of nonempty blocks, at most $I$. The record of all blocks is equivalent to $S$ for fixed order. Its exact log costs $\ln(m/q)$ including stops telescope to $-\ln p_S$. We conclude
$$
 \boxed{\displaystyle 0\le H-\mathbb E\sum_{\rm nonempty}\ln(m/v)
             \le (4+1/e)I.}                                      \tag{6}
$$
For individual reports throughout, (1) with $b=1$ improves the $3$ in (5) to $2$ and the $4$ in (6) to $3$. [Local versions](LOCAL.md) also retain the signed coefficients.

## 3. Limits to removing absences

The proof requires both the random order and some earlier exact information. Two failures describe the issue.

* For a fixed order take a label uniformly among the $N$ pairs $\{0,i\}$, $1\le i\le N$, with total probability $1-1/N$, and the whole set $\{0,\ldots,N\}$ with probability $1/N$. Put site zero first. The missing constraint in the following single gap only admits the whole set at extra ratio about one in this example, so this by itself gives no divergence. If the two mixture weights are instead $1/2,1/2$, the cost at the second report alone is at least $(N-1)\ln(N+1)/(2N)$, contradicting (1) for a fixed order. The full label has very high degree in this latter example. A failure for the **total** divided by influence is given in [the failure analysis](FAILURES.md).
* With no prior report and a first block of two, take probability $1-1/n$ uniform on all two-subsets of $[n]$, and probability $1/n$ on the full label. For any order a pair not equal to the first two sites has exact first-block probability $(1-1/n)/\binom n2$, and loose probability larger by $1/n$. This gives cost of order $\ln n$ even though $I<3$. The examples here are laws, without an assertion that they are squared Walsh laws of signs.

The inequalities only account for the cost of ignoring these absences. They do not bound the retained inclusion surprisal $\ln(m/v)$.
