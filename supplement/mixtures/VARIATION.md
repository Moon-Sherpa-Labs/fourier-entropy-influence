# No bound by positive variation for fixed mixtures of translates

Here all entropies use natural logs and $\ell=\ln2$. Choose an arbitrary probability vector $w$ indexed by binary shifts of the whole cube. It may itself be random with any law depending on the sign and dimension. It must be independent of the common uniform word $X$, of the free mask $A$ and of the parameter $t$ determining its distribution. Given $w,A,X$, use the spectral probability law
$$
   P=\sum_v w_v p_v,\qquad p_v=\text{squared spectrum with free mask }A
                   \text{ and exterior from }X+v.
$$
Let $F(t)=\mathbb E H(P)$ for independent retention probability $t$, $B(t)=F(t)/t$ and $B(0)=F'(0)$. This is a polynomial extension since $F(0)=0$. It has $B(1)=H(f)$. The class includes all sample counts in [RESTRICTIONS](RESTRICTIONS.md) by taking independent uniform shifts with replacement. It includes unequal weights, random counts, correlated shifts and every law on probability vectors invariant under common translation, by adding an independent common translation. It need not include assignment rules depending on the actual exterior values or different rules at different scales.

**Claim.** For every $J\ge5$ let $n=4096^J$, $12J\le r\le24J$ an integer, $p=2^{-r}$, $N=n+3r+1$. There exists a sign on $N$ bits with
$$
    pn/2\le I\le 2pn,\qquad H(f)\le5pn\ell,\qquad \max_i\mu_i\le p,
$$
for which **every** such law satisfies
$$
  \boxed{\quad B(0)+\sum_{j=1}^{\lfloor J/2\rfloor}
                       [B(t_j)-B(s_j)]_+
            \ \ge\ \frac{pn\ln n}{800},\qquad
       t_j=2/4096^j,\quad s_j=t_j/64 .\quad}                       \tag{1}
$$
The intervals are disjoint. In particular the base term plus the integral of the positive part of $B'$ costs at least $(\ln n)/1600$ per unit influence. This uses positive parts **after averaging**, including any cancellation at each individual scale. The signed integral plus the base term is exactly the entropy and can be much smaller.

## 1. The sign

Use the [construction of TRANSFER](TRANSFER.md) with $m=2^r$ and $m^2$ addresses. We require that each stack of two distinct maps have rank $2r$ and that for each $d\ne0$ and each $c\in\mathbb F_2^r$,
$$
                         \#\{y:L_y d=c\}\le4m.                   \tag{2}
$$
Independent fair matrix entries give both conditions with positive probability. Each nontrivial row combination of a stack vanishes with probability $2^{-n}$. The union bound for this failure is at most $m^6 2^{-n}$. Each count in (2) is binomial with mean $m$. The probability of a count at least $4m$ is at most $\binom{m^2}{4m}m^{-4m}\le(e/4)^{4m}$ by counting subsets. The latter estimate follows also from the factorial bound by integrating $\ln x$. The total failure probability is at most
$$
          m^6 2^{-n}+2^n m(e/4)^{4m}<1 .
$$
Indeed $n\le m\le n^2$, $e<11/4$, $2(11/16)^4<1/2$, and $n\ge2^{60}$.

Let $G=\{L_y x=b\}$, independent of $z$. For any translation $u$ with nonzero projection on $(x,y,b)$,
$$
                          \Pr(G\cap(G+u))\le4p^2.                 \tag{3}
$$
If the address changes, condition on the address and $b$ and use stacked rank to get $p^2$. With the address unchanged, the translated equation requires $L_y u_x=u_b$ as well as the original equation. If $u_x=0$ this is impossible, and otherwise (2) gives the bound since $b$ is uniform.

Take $f=1-\mathbf1_G+\mathbf1_G g(x)(-1)^z$. Its negative class $E$ has density $p/2$, and
$$
 \mu_i=2\big[\Pr(E)-\Pr(E\cap(E+e_i))\big]\in[p-8p^2,p].
$$
For $z$ the intersection is empty. This is the standard flip convention in which a changing undirected edge is seen at both endpoints. Therefore the claimed influence bounds hold. The nonempty spectral mass is $2p-p^2$ and $H(f)\le h(2p)+2pN\ell\le5pn\ell$ by the alphabet bound and $h(u)\le u\ln(e/u)$.

For $g$ take the graph phase of [OSCILLATIONS §§1–2](../splitting/OSCILLATIONS.md). The coordinate graph has the complete bipartite edges between halves of each aligned block of size $4096^j$, $1\le j\le J$. Its expected restriction entropy in nats is $nt\ell\,Q(t)$, where $Q$ is expected binary adjacency rank divided by $nt$. The linked autocorrelation proof and the upper and lower rank triangle inequalities give
$$
                            Q(t_j)-Q(s_j)>1/5.                   \tag{4}
$$
In brief the scale of size $b_0$ contributes $2[1-(1-t)^{b_0/2}]^2/(tb_0)$ by considering whether both halves are hit. Each other scale is bounded by $\min(tb_0/2,2/(tb_0))$. With $L=4096$, the lower bound on the difference is $1/4-2/(L-1)-L/[64(L-1)]-64/(L-1)>1/5$. No rank additivity across scales is assumed.

## 2. If much weight is spread out, one bit already costs a lot

For fixed $w$ put $\lambda_a=\sum_{v:\pi v=a}w_v$ with $\pi$ projection onto $(x,y,b)$. Call $a$ light if $\lambda_a\le1/\sqrt n$, and put $\theta=\mathbb E_w\sum_{a\ {\rm light}}\lambda_a$. A common translation is essential in this step.

Let $D_i=\{X:f(X)\ne f(X+e_i)\}$ be the pivotal endpoint set, invariant under flipping $i$. A restriction leaving only $i$ free has Fourier label $i$ exactly on this event and otherwise label zero. Thus
$$
         B(0)=\sum_i\mathbb E h(Z_i),\qquad
           Z_i=\sum_v w_v\mathbf1_{D_i}(X+v).
$$
For any **data** position $i$, conditional on $X+v\in D_i$ and $w$, the probability of $X+v'\in D_i$ is at most $16p^2/\mu_i\le32p$ unless $\pi v'=\pi v$ or $\pi v'=\pi v+e_i$. Indeed $D_i\subseteq G\cup(G+e_i)$ and (3) bounds each of the four intersections. Consequently for $a=\pi v$
$$
 \mathbb E[Z_i\mid X+v\in D_i,w]\le\lambda_a+\lambda_{a+e_i}+32p .
$$
For light $a$, all but at most $\sqrt n$ indices $i$ also have $a+e_i$ light, since these neighbors are distinct. On these good pairs the right side is at most $3/\sqrt n$. Expand
$h(Z_i)\ge\sum_v w_v\mathbf1_{D_i}(X+v)\ln(1/Z_i)$, with zero terms omitted. Keep just the good pairs and apply conditional Jensen to $-\ln Z_i$. The positive mass of a retained row avoids any undefined logarithm. Summing gives
$$
 B(0)\ge(n-\sqrt n)(p-8p^2)\theta(\tfrac12\ln n-\ln3)
                         \ge\theta pn\ln n/8 .                    \tag{5}
$$
So $\theta\ge1/100$ proves (1).

## 3. Otherwise the rises survive

Conditional on $w,A,X$ let $R$ denote the drawn shift and $S$ its Fourier label. Compared with the mean of the individual entropies the gain from mixing is the mutual information between $S$ and $R$. The expectation of the individual entropies is the single-restriction curve $F^f_1(t)$, by uniformity of $X$. We claim
$$
       0\le F(t)-F^f_1(t)
          \le h(2p)+2p\ln(2\sqrt n+1)+2\theta p\,tN\ell .         \tag{6}
$$
To bound the information, first distinguish $S=0$ from nonzero. The mean nonempty mass for any fixed $A,v$ is at most $2p$, since on each restriction variance is at most four times negative density. Concavity pays $h(2p)$ in expectation. On nonempty labels reveal whether the row is light or which heavy row was used. There are at most $2\sqrt n$ heavy shifts since the omitted bit is $z$. On the light outcome the remaining information costs at most $|A|\ell$. For each fixed $w,A$ the probability, averaged over $X$, of a light row and nonempty label is at most $2p$ times the light mass. Averaging proves (6). Equivalently these are applications of the mutual information chain rule, first on the label side and then on the row side.

By (1) of [TRANSFER](TRANSFER.md) and (6),
$$
       |B(t)-pn\ell Q(t)|
          \le 100pr\ell/t + 2\theta pN\ell .                      \tag{7}
$$
When $\theta<1/100$ and $t\ge1/(32\sqrt n)$, the right side is at most $pn\ell/20$. Indeed $3200r/\sqrt n\le3200(24J)2^{-6J}<1/100$ for $J\ge5$, and $N\le2n$. Both endpoints for each $j\le\lfloor J/2\rfloor$ meet the cutoff. By (4) the rise on every indicated interval is at least $pn\ell/10$. Since $\lfloor J/2\rfloor\ge J/3$ and $\ln n=12J\ell$, this proves (1).

The proof even gives a dichotomy between a large base term and many separate rises. [Stability under products](STABILITY.md) uses that dichotomy. No inequality here requires applying the independent-sign estimate in RESTRICTIONS to dependent fixes.
