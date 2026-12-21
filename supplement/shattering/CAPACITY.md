# How many labels can have small projection costs?

Here (and only here) consider arbitrary nonnegative prices on a family $B$ and all its projections satisfying [PRICES (1)](PRICES.md). The theorem is independent of whether there is a sign with a prescribed law. The projection cost $G(s)$ is the same as in that note. It uses no input values at the deleted sites. Write $L=\ln2$, $h$ for binary entropy in nats, $\rho=h^{-1}$ using $[0,1/2]$, and $\mathcal H_j$ for the harmonic sum with $\mathcal H_0=0$.

## 1. A finite lower bound, including selected and sparse laws

Let $S$ have **any** law on $B$, and put $H_l=\mathbb E_{|R|=l} H(S\cap R)$ with the entropy taken at each fixed projection, then averaged. For $n\ge2$ and every integer $1\le b<n$,
$$
 \boxed{\quad
 \mathbb E G(S)\ \ge\
 2n(\mathcal H_{n-1}-\mathcal H_{b-1})
    \rho\!\left(\frac{H(S)-H_b}{n-b}\right)-4(n/b-1) .
 \quad}                                                       \tag{1}
$$
One may replace $H_b$ by $b h(\mathbb E|S|/n)$, taking the positive part of the numerator. Indeed entropy is subadditive and $h$ concave.

**Proof.** Fix $R$ of size $l$. Write $q$ for the projected law. By integrating the price condition over positive superlevel families of $q$ on labels of size at least two, the mean price is at least twice the sum of the smaller endpoint probabilities on their internal edges. In restoring all edges we add at most $q(|U|=1)+2q(|U|=2)\le2$ to the sum of minima, by charging each restored edge to its upper endpoint. Hence
$$
       \mathbb E_q P_R\ \ge\ 2\sum_{i\in R}\mathbb E\min(u_i,1-u_i)-4 ,
 \qquad u_i=\Pr(i\in S\mid S\cap(R\setminus\{i\})).
$$
As $\rho$ is increasing convex and $\rho(h(u_i))=\min(u_i,1-u_i)$, Jensen over the conditioning, a uniform $R$ and uniform $i\in R$ gives
$$
       \mathbb E P_R(S\cap R)\ge2l\rho(H_l-H_{l-1})-4 .
$$
Indeed the conditional entropy averages to $H_l-H_{l-1}$ by the chain rule. These increments decrease weakly with $l$ since a uniform site can be held fixed while its uniformly chosen conditioning set grows in random order.

In the finite series for $G$ keep only $l>b$ and insert the last display. The errors sum to $4n\sum_{l>b}1/[l(l-1)]=4(n/b-1)$. The weights $1/(l-1)$ and the terms $\rho(H_l-H_{l-1})$ are both decreasing. Their mean product is at least the product of their means by summing the pairwise products of differences. One more Jensen inequality proves (1). No assumption about available edges at the top dimension was made. At $n\le1$ all costs vanish.

## 2. Sharp exponential size

For fixed $c\ge0$ let $N_n(c)$ be the largest possible number of distinct $s\in B$ with $G(s)\le c n\ln n$, optimizing over $B$ and a **single** admissible system of prices for it. Then
$$
              \lim_{n\to\infty}\frac{\ln N_n(c)}{n}
                    = h\!\left(\min(c/2,1/2)\right).              \tag{2}
$$
For the upper bound put the uniform law on the cheap labels in (1) with $b=1$. Here $H_1\le L$ and $\mathcal H_{n-1}/\ln n\to1$ by integral comparison. Along any subsequence with entropy rate tending to $a$, this gives $c\ge2\rho(a)$. For the lower bound charge $P_R(U)=2|U|$ at sizes at least two and zero otherwise. This is admissible by charging each edge to its larger endpoint. Its cost at $d=|s|\ge1$ is exactly $2d\mathcal H_{d-1}$ by [PRICES (3)](PRICES.md), and zero at $d=0$. For $0<\theta<\min(c/2,1/2)$ all labels of size $\lfloor\theta n\rfloor$ qualify for sufficiently large $n$. With $k=\lfloor\theta n\rfloor$, the binomial mass at $k$ for parameter $k/n$ is maximal by the adjacent probability ratio, so it is at least $1/(n+1)$. This gives $\ln\binom nk\ge nh(k/n)-\ln(n+1)$. Let $\theta$ increase to the endpoint. At $c=0$ one label suffices for the lower bound.

For the product of signs on squares in [PRICES §3](PRICES.md) every label has mass $2^{-n}$. Thus for each $0\le c<1$ the probability covered at that price is at most
$$
               \exp\{-n[L-h(c/2)-o(1)]\}.
$$
This remains exponentially small for a union over $\exp(o(n))$ different systems, even if each has its own selected family. In particular a bound $G(s)\le K I$ for any fixed $K$ covers only an exponentially small fraction. The obstruction holds even if the labels in each family are far apart. Their random projections are responsible for the bound.

## 3. Sparse regime

Suppose along a sequence $d=\mathbb E|S|\to\infty$, $d/n\to0$, and
$H(S)\sim n h(d/n)$. Then every admissible system on a containing family has
$$
                    \mathbb E G(S)\ge(2-o(1))d\ln d.
$$
Choose $b=\lceil n/d\rceil$. Now $H_b\le b h(d/n)=o(H(S))$ and the inverse in (1) is asymptotic to $d/n$. For this last assertion squeeze between fixed multiples $1\pm\epsilon$ of $d/n$ using $h(x)\sim x\ln(1/x)$ at zero. The harmonic difference is $\ln d+o(1)$ and the loss is $O(d)$. The order and coefficient are attained by uniform layers $|s|=d$, using the previous price. Their entropy is asymptotic to $nh(d/n)$ by $\binom nd\ge(n/d)^d$ and subadditivity. These distributions are examples for the price optimization only. Realizability by Boolean signs is a separate requirement.

The [input-dependent argument](HISTORIES.md) studies what happens if the rule uses actual restricted signs. The proof of (1) here needs a uniform projection of the original law without conditioning on fixed input values, and cannot simply be applied after such conditioning.
