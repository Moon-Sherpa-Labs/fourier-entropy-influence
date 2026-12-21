# Dimension-free control below the first moment

Use the definitions in [COMPARISON](COMPARISON.md). The law of the label $S$ is $p_s=\widehat z(s)^2/\mu$ for a nonzero ternary table $z$, where $\mu=\mathbb E z^2$. Write $b=\log_2(1/\mu)$, $m=2\mathbb E|S|$, $D=m-b$, $l=\ln2$ and $L=\ln(1/p_S)-bl\ge0$. Costs in the surprise use nats. In particular $D=2I(f)$ for signs. For indicators the estimates vanish on coordinate subcubes.

## 1. A general estimate

For each concave penalty of [COMPARISON §1](COMPARISON.md),
$$
 \mathbb E\phi(L)\le D\left(\frac{31}2+
                   \sup_{d\in\mathbb N,\ d\ge1}
                            \frac{\phi(2d\ln d)}{2d}\right).       \tag{1}
$$
We will only use a finite supremum. By the height-one case of [RANGE (1)](../lattice/RANGE.md), division by $\mu$ and $2\ln\mu\le0$ give
$$
           \sum_{s\ne0}p_s[L_s-2|s|\ln|s|]_+\le8m .
$$
Also $p_0 L_0\le1-p_0\le m/2$ by $-x\ln x\le1-x$. By the unit slope bound, the maximum $U$ of $\mathbb E\phi(L)/m$ through any finite dimension is at most $8.5$ plus the supremum. Thus (1) follows by the comparison. In particular one does not have to spend a multiple of $b$ to use the degree estimate.

## 2. Exact labels with high probability

For $T\ge0$ let $r>1$ solve $2r\ln r=T+1$. Smooth a truncated linear penalty by using
$$
           \phi_T(x)=\int_0^1\min(x,T+u)\,du .
$$
Its derivative starts at one, decreases linearly from one to zero on $[T,T+1]$ and then vanishes. For $d\le r$ bound its ratio in (1) by $\ln d$, and for $d>r$ by $(T+1)/(2d)$. Hence
$$
 \boxed{\quad T\Pr(L\ge T)\le\mathbb E\min(L,T)
                          \le D(15.5+\ln r).\quad}                  \tag{2}
$$
As $T\to\infty$, $\ln r=\ln T-\ln\ln T-\ln 2+o(1)$ by the defining equation.

For $0<\alpha<1$ set $u=D/\alpha$. If $\Pr(L\ge T)\ge\alpha$, then
$$
             T\le u[18+\ln(e+u)] .                                \tag{3}
$$
Indeed $T\le u(15.5+\ln r)$. If $\ln r\le1$ this suffices. Otherwise $r\le1/2+8.25u$ and $15.5+\ln 8.25<18$. By taking a decreasing limit of thresholds strictly above the right side of (3), the set of labels with
$$
          p_s\ge 2^{-b}\exp\{-u[18+\ln(e+u)]\}
$$
has probability at least $1-\alpha$. Its cardinality is at most $2^b\exp\{u[18+\ln(e+u)]\}$ by summing the masses. This is a list of **exact** labels. In particular, when $b\to\infty$ and $D\ln(e+D)=o(b)$ one can take $\alpha\to0$ slowly enough that $2^{b+o(b)}$ labels suffice. For instance take $\alpha=[(1+D)\ln(e+b)/b]^{1/3}$ eventually, which tends to zero by considering separately $D\le\sqrt b$ and $D>\sqrt b$. The [earlier approximate list](../lattice/DEGREE.md) works under the more general condition $D=o(b)$ and allows missed positions.

## 3. An integrable comparison

For $a\ge0$, let $Y_a$ be the inverse on the nonnegative half-line of $f(y)=y[a+\ln(e+y)]$. We have
$$
          \boxed{\quad\mathbb E Y_a(L)
                         \le\left(1+\frac{15.5}{a+1}\right)D .\quad} \tag{4}
$$
Indeed $f'\ge a+1$, $0<f''\le2/e$ and hence $(a+1)Y_a$ is admissible, by differentiating the inverse twice. Also $f(2d)\ge2d\ln d$, so the supremum for that penalty is at most $a+1$. Apply (1). For fixed $a$, $Y_a(x)\sim x/\ln x$ as $x\to\infty$. This is a single expectation estimate over all scales.

## 4. Remaining gap

For indicators with $b\to\infty$, let $h$ be the entropy in bits. Assume $\ln(1/p_S)/(h l)\to1$ in probability. If $D\ln(e+D)=o(b)$ then $h/b\to1$ by (3) and $h\ge b$. If $h/b\to\infty$, then $L/(hl)\to1$ in probability. Taking fixed $\alpha$ arbitrarily close to one and thresholds $(1-\epsilon)hl$ in (3) shows $D\to\infty$ and
$$
             \limsup \frac{h\ln2}{D\ln D}\le1 .
$$
In particular $D\ln D/b$ must diverge. This leaves a nonempty range of rates in [the concentrated reduction](../vector/INDICATORS.md) where $D=o(b)$. Neither (2) nor (4) bounds $\mathbb E L$ by a constant times $D$. Taking a larger cap or a larger $a$ changes the right side or the inverse function.
