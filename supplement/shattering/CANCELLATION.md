# Why using the actual signs still requires cancellation

Use the joint restriction process, uniformly random order, and nonnegative prices of [HISTORIES](HISTORIES.md) satisfying (3) there. They can depend on the original sign, a selected family $B$, and every input revealed so far. We show that even this freedom does not yield a universal estimate by the positive costs alone. The result does not exclude using the negative dependence term, or changing the law of the order.

Put $L_0=4096$, $n=L_0^m$, and let $f_m$ be the following quadratic sign on $n$ bits. At each scale $j=1,\ldots,m$ partition into consecutive blocks of size $b_j=L_0^j$. In each block add all coordinate edges from its first half to its second. Take the sign $(-1)^{\sum_{ij\ {\rm edge}} x_i x_j}$ with one term per edge. One may multiply by any sign on additional disjoint variables, with total dimension $N\ge n$. In what follows $G$ uses the full dimension $N$.

**Theorem.** For any positive-mass event of original labels contained in $B$, put $q$ equal to its probability, $D_0=\ln(1/q)$, and $\mathbb E_*$ for conditional expectation. For every $0<\delta\le1$,
$$
 \boxed{\quad
   \mathbb E_* G(S)\ \ge\
   \frac n5\#\{1\le j\le m:1/(32 b_j)\ge\delta\}
   -4(1/\delta-1)-\sqrt{2nD_0(1/\delta-1)} .
 \quad}                                                            \tag{1}
$$
In particular, for the quadratic sign by itself, $H/I\le2\ln2$, yet $\mathbb E_*G(S)/I\to\infty$ whenever $D_0=o(n)$. Indeed choose $\delta=(1+D_0)/n$ eventually, so the two errors together are at most $(4+\sqrt2)n$ and the number of qualifying scales tends to infinity. For any fixed $K$ there is a $c_K>0$ such that the probability within $B$ of $G(S)\le K I$ is at most $e^{-c_K n}$ for all sufficiently large $m$, uniformly over the rule. To see this directly choose an integer $J>5(K/2+4+\sqrt2)$ and take $D_0\le n/(64 L_0^J)$ with $n\ge64 L_0^J$. At least $J$ scales qualify with that choice of $\delta$, contradicting the cost ceiling. A union of $\exp(o(n))$ systems still covers exponentially little mass.

## 1. Fair directions of an affine law

For the restriction of the quadratic factor to surviving graph coordinates $R$, the Fourier law is uniform on a translate of the image of the induced binary adjacency matrix. Translation of the inputs by $z$ multiplies the sign by a character with label $M_Rz$ times a constant sign, where $M_R$ is that matrix. Hence the squared spectrum is invariant under its image. For $z\in\ker M_R$ every nonzero coefficient must satisfy the same prescribed character value at $z$. This gives a single coset since $(\ker M_R)^\perp=\operatorname{im}M_R$. Input fixings change only the linear and constant terms. In particular the number
$$
       a(R)=\#\{i\in R:e_i\in\operatorname{im}M_R\}
$$
depends only on $R$. In these directions the conditional label bit given all other frequency bits is fair. In the other graph directions it is determined. These conclusions persist when multiplied by an arbitrary disjoint factor because at each actual history the spectrum is a product. Every original graph bit has influence $1/2$ since its derivative in the exponent is a nonconstant linear function. The graph sign alone has entropy at most $n\ln2$.

Let $\bar a(t)$ denote the mean of $a(R)$ at independent retention probability $t$, and let $P(t)=\mathbb E\,\operatorname{rank}(M_R)/(nt)$. In bits, [the restriction identity](../splitting/FLOW.md) for the graph sign yields $nP'(t)\le\bar a(t)/t^2$, since the positive $\psi$ sum is $a(R)$ and the dependence term is nonnegative. At $t_j=2/b_j$ and $s_j=t_j/64$ the [rank computation](../splitting/OSCILLATIONS.md) gives $P(t_j)-P(s_j)>1/5$. Briefly, the single-scale ratio is
$2[1-(1-t)^{b_j/2}]^2/(tb_j)$, between zero and $\min(tb_j/2,2/(tb_j))$. At $t_j$ it exceeds $1/4$, and by rank subadditivity all other scales can reduce it by at most $2/(L_0-1)$. At $s_j$ the entire ratio is at most $(L_0/64+64)/(L_0-1)$. The intervals are disjoint. Integrating over those with $s_j\ge\delta$ proves
$$
          \int_\delta^1\bar a(t)\,dt/t^2
              \ge (n/5)\#\{j:s_j\ge\delta\}.                      \tag{2}
$$
The use of bits here converts the value of $\psi$ at a fair site to one. The selection divergences below are in nats.

## 2. Paying for departures from fair bits

Independently take the remaining size $l\sim{\rm Bin}(N,t)$. Conditioning initially on a label event leaves the random permutation independent of that initial label. Thus the **marginal** set of surviving graph coordinates under selection still has independent retention probability $t$. The revealed input values need not be uniform under selection.

At a history of positive selected mass let $\gamma$ be the selected conditional law of the surviving label. Applying (3) of HISTORIES to its positive superlevels as in [CAPACITY](CAPACITY.md) gives expected price at least $2\sum_i\mathbb E_\gamma\min(\tau_i,1-\tau_i)-4$. Retain only the directions counted by $a(R)$. There $u_i=1/2$ and
$$
          2\min(\tau_i,1-\tau_i)
            \ge1-\sqrt{2\,{\rm KL}(\tau_i\Vert u_i)} .
$$
Indeed $\ln2-h(x)\ge2(x-1/2)^2$ by the second derivative bound. Average using Cauchy–Schwarz over sites, labels, histories and sizes. With $A(t)=\mathbb E_{l\sim{\rm Bin}(N,t)}A_l$ from HISTORIES (5), the lower bound becomes
$$
       \bar a(t)-4-\sqrt{2nt A(t)} ,
$$
since $\bar a(t)\le nt$. Even at sizes zero and one the inequality holds with zero price. On $[\delta,1]$ the last term after division by $t^2$ integrates to at most
$$
    \sqrt{2n}\left(\int_0^1 A(t)\frac{dt}{t}\right)^{1/2}
              \left(\int_\delta^1\frac{dt}{t^2}\right)^{1/2}
          \le\sqrt{2n D_0(1/\delta-1)} .
$$
Prices are nonnegative outside this interval. This and (2) prove (1).

## 3. Scope

* The proof also applies with the entire lower bound multiplied by $\ln2$ if the price condition is weakened to $2(\ln2)|E(A)|$ on each subfamily. Any pointwise charge majorizing the mean of $U$ for **every** sublaw on the priced labels satisfies this weaker condition, by taking a uniform sublaw. We require this property separately at each history.
* The example can be placed arbitrarily close to any prescribed ratio of a fixed nonconstant sign $h$. Multiply the graph sign by $\lceil A n/I(h)\rceil$ disjoint copies of $h$ for a fixed sufficiently large $A$. Entropy and influence add, so the distance from $H(h)/I(h)$ is at most $(2\ln2+H(h)/I(h))/(1+2A)$. Total influence stays $O_A(n)$ for fixed $h$. The same obstruction follows by (1) with a larger fixed $J$. This says nothing about exact maximizers.
* Neither conclusion controls the size of $\ln(1/p_s)-G(s)$ from below. In particular they do not violate the upper bound in HISTORIES (4). The examples rule out the strategy of paying uniformly for these positive charges, even after a subexponential partition into separately priced families. They leave open an estimate that retains signed cancellation across sizes or trades the costs against dependence.
