# A sharp obstruction for the entropy of all extensions of one label

Work on a uniform binary cube with Boolean signs, expectation-normalized Walsh coefficients $a_S$, squared masses $p_S=a_S^2$ and natural logs. For a fixed nonempty set $U$ of $m$ sites let $\uparrow U=\{S:U\subseteq S\}$. Write $n$ for the number of other sites. The partial entropy and partial influence are
$$
     T_U=\sum_{S\supseteq U}p_S\ln(1/p_S),\qquad
     W_U=\sum_{S\supseteq U}|S|p_S.
$$
They include the cost of the $m$ compulsory sites and the logarithm of the **original** probabilities. Zero terms vanish. Let $R_n$ be the supremum of $T_U/W_U$ over all $m\ge1$, all signs and choices of $U$ with $W_U>0$. Put $L=\ln2$, $N=\ln n$.

**Theorem.** As $n\to\infty$,
$$
 \boxed{\quad R_n=N-2\ln N+\ln(2L)+2+o(1).\quad}                  \tag{1}
$$
The same asymptotic holds with $n$ replaced by the **total** dimension and the supremum taken over all nonempty $U$ in that dimension. The partial ratio can diverge even for signs whose full entropy tends to zero, as shown in [Realization](REALIZATION.md). Consequently, a proof that requires a universal entropy bound paid only by the influence of extensions of each fixed nonempty label cannot succeed.

## 1. Exact reduction and upper estimates

Let $y$ denote the other inputs, $u$ the inputs on $U$, and take
$$
       g(y)=\mathbb E_u f(u,y)\chi_U(u).
$$
Then $|g|\le1$, $g$ takes values on the grid $\delta\mathbb Z$ with $\delta=2^{1-m}$, and $\widehat g(s)=a_{U\cup s}$. Conversely every such grid table occurs. For each $y$, take $f(u,y)\chi_U(u)$ equal to $+1$ on exactly $2^{m-1}(1+g(y))$ control words and $-1$ on the rest. Thus no relaxation has been made. Put
$$
 p_s'=\widehat g(s)^2,\quad q=\mathbb E g^2,\quad
 w=\sum_s|s|p_s',\quad d=w/q,\quad \gamma_s=p_s'/q,\quad b=\ln(1/q).
$$
Then $T_U=q[H(\gamma)+b]$ and $W_U=q(d+m)$. Spatial entropy gives
$$
                 b\le2d+2(m-1)L.                                \tag{2}
$$
Indeed $\operatorname{Ent}(g^2)\ge q(b+2\ln\delta)$ by the grid, and $\operatorname{Ent}(g^2)\le2w$ by the two-point inequality and tensorization proved in [GRAPH §1](../channels/GRAPH.md).

Subadditivity of entropy gives $H(\gamma)\le n h(d/n)\le d\ln(en/d)$, interpreting the last expression as zero at $d=0$. Also for any subset of nonempty $s$ of mass $v$ in the original units and energy $z>0$,
$$
 \sum_{\rm subset}p_s'\ln(1/p_s')
       \le z\ln(en v/z)+v b+v\ln(q/v).                           \tag{3}
$$
Apply the previous argument to the normalized subset. The last term costs at most $q/e$. Another estimate used below is
$$
 \sum_{s\ne\emptyset}p_s'
  [\ln(1/p_s')-2|s|\ln|s|-2|s|(m-1)L]_+\le16w .                \tag{4}
$$
This is [the integer restriction estimate](../lattice/RANGE.md) applied to $g/\delta$ with height $1/\delta$. Squared coefficients are divided by $\delta^2$, adding $2(m-1)L$ to the price after putting them back in the original units.

## 2. Optimization and rigidity of near-maximal partial ratios

Fix $0<\epsilon<1$. If $2(m-1)L\le(1-\epsilon)N$, the nonempty terms with $|s|\le n^{\epsilon/4}$ cost at most $(1-\epsilon/2)N$ per energy plus $16w$ in total by (4). On the other terms use (3), with $z/v\ge n^{\epsilon/4}$. The empty frequency of $g$ costs at most $qb+q/e$. Using (2) for all the terms involving $b$ gives
$$
                     T_U/W_U\le (1-\epsilon/4)N+O(1).
$$
The $O(1)$ here is uniform in the grid and dimension because $q\le W_U$. Hence any sequence with ratio at least $N-o(N)$ has $m\ge(1-o(1))N/(2L)$.

For larger $m$ use (2) and subadditivity directly. With $c=2L$,
$$
    T_U/W_U\le\frac{d(N+3-\ln d)+c m}{d+m}.                      \tag{5}
$$
There is no need to solve the optimizing equation to control the supremum. For any $K>c$,
$$
           \sup_{d\ge0}d(N+3-\ln d-K)=e^{N+2-K}.
$$
Thus (5) is at most $K$ whenever $e^{N+2-K}\le m(K-c)$. Taking $K=N-2\ln N+\ln c+2+\eta$ for fixed $\eta>0$ gives $e^{N+2-K}=e^{-\eta}N^2/c$. The required inequality holds eventually on every sequence with ratio at least $N-o(N)$. This proves the upper bound by contradiction along subsequences, uniformly over $m$.

In fact, for any sequence attaining (1) to $o(1)$,
$$
        m\sim N/c,\qquad d\sim N^2/c,\qquad b\sim2d .              \tag{6}
$$
To see this, put $K=T_U/W_U$ along that sequence. Then $m(K-c)\le e^{N+2-K}\sim N^2/c$, giving the first assertion. Now $d(N+3-\ln d-K)$ must be asymptotically equal to its maximum, since it lies between those two bounds. Divide by $e^{N+2-K}$ and use that $x(1-\ln x)$ tends to one only when $x\to1$. This gives the second assertion. The slack in (5) is $o(1)$ by the same upper estimate, so the slack in the upper bound (2) for $b$ is $o(d+m)$. This proves (6).

The matching construction and the checks needed for the $o(1)$ accuracy are in [the narrow band argument](BAND.md). Its $m$ is $O(\ln n)$, so it can also be used with a total dimension limit $D$, by taking $n=D-\lceil(\ln D)^2\rceil$ and adding unused sites. Replacing $\ln n$ by $\ln D$ in (1) costs $o(1)$. Conversely $R_n$ is nondecreasing by padding, so it bounds all partial ratios at total dimension $n$. Empty or constant tables do not enter the lower construction. At zero energy the partial entropy vanishes.

## 3. Comparison with the conditional question

[The previous conditional theorem](../lattice/FACES.md) optimizes $H(\gamma)/(d+m)$. Its answer is $N-2\ln N+\ln(2L)+o(1)$. Equation (1) optimizes $[H(\gamma)+\ln(1/q)]/(d+m)$ instead. At the present optimum the second term contributes $2+o(1)$ by (6). The conditional theorem also allows examples with $q$ bounded below. Such examples cannot realize (1) to additive $o(1)$, since (6) forces $q\to0$. The symbol $R_n$ is local to each question.
