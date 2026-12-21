# A graph with a prescribed slow sign and a gap above its first two eigenvalues

All graphs here are spanning subgraphs of the fair $n$-cube, with each undirected edge of weight one. For $N=2^n$ use the probability inner product and
$$
   L_B h(x)=\sum_{xy\in B}(h(x)-h(y)),\qquad
   \mathcal E_B(h)=\langle h,L_Bh\rangle
          =N^{-1}\sum_{\{x,y\}\in B}(h(x)-h(y))^2 .
$$
For a sign $f$, $I_B(f)$ counts changing edges of $B$ at both endpoints divided by $N$, so $\mathcal E_B(f)=2I_B(f)$. Write $I=I_{\rm cube}$ and $H$ for entropy in nats of the squared expectation-normalized Walsh coefficients. Internal edges of a sign class have zero influence.

## 1. Two independent copies

Let $P$ be a balanced sign on $a$ inputs of the form $zP_{\rm base}$ with $z$ a fresh parity bit. Take two independent collections $X_0,X_1$, each containing these $a$ sites, $k$ extra sites called the markers and $d$ unused sites. Add a fair selector $t\in\{0,1\}$. Further unused sites may be put in either collection so
$$
                  n\ge 1+2(a+k+d).
$$
Write $P_i=P(X_i)$, ignoring extra bits, and put $F=P_t$. Its two versions on the selector give
$$
       F=\frac{P_0+P_1}2
            +(-1)^t\frac{P_0-P_1}2.
$$
The two copies have disjoint Fourier supports since both are balanced on disjoint sites. Each spectral mass of $P$ becomes four masses of one quarter its size. In particular
$$
 H(F)=H(P)+\ln4,\qquad
 s_F=s_{P_t}+\mathbf1_{P_0\ne P_1},\qquad
 I(F)=I(P)+1/2.                                                   \tag{1}
$$
The selector is not a random restriction in this formula. The Fourier coefficients of the whole function are used.

## 2. Constructing a regular missing graph

Take all changing edges of $F$ whose endpoints both have sensitivity at most $d$. Optionally remove from this list every flip of the active parity bit when all $k$ active marker bits have their specified values. These flips always change $F$. The designated edges, including any already absent from the list, form a matching covering a fraction $q=2^{-k}$ of vertices, since they preserve $t$ and the marker values. Without this option write $q=0$.

The remaining list has degree $l(x)\le d$. Complete it to an exactly $d$-regular graph $A$ by adding at each input the first $d-l(x)$ of the $d$ unused directions of the **active** collection. Each such direction is prescribed identically at the two endpoints because $F$, the sensitivity, and the list degrees are independent of the unused bits. All added edges are unchanged edges. Take $B$ to be the cube complement of $A$. Then
$$
       q\le I_B(F)\le q+\Delta,\qquad
       \Delta=2\mathbb E[s_F\mathbf1_{s_F>d}].                    \tag{2}
$$
Indeed every remaining changing edge outside the matching has a high-sensitivity endpoint. Charge it to one such endpoint, with cost two per edge. No assumption on the distribution of these endpoints is needed.

Crucially, $B$ contains **all** flips in the inactive collection and all selector flips with equal copy signs. The added edges in the active collection cannot spoil these two properties.

## 3. A Poincaré bound inside each sign class

Let $\mathcal E_{\rm same}$ retain just edges of $B$ inside a sign class. For every real table $h$,
$$
            \mathcal E_{\rm same}(h)\ \ge\
           \tfrac16\|h-\mathbb E[h\mid F]\|_2^2.                  \tag{3}
$$
To see this, condition on $F=\sigma$ for either sign. Then the selector is fair. At $t=i$ the active collection has its uniform law conditioned on $P_i=\sigma$, denoted $\nu_i$, and the inactive collection has its full uniform law. Denote the two values by $h_i(x_0,x_1)$ and the mean over the inactive collection by $r_i(x_i)$. Let $V_i$ be the corresponding mean conditional variance, averaging over $\nu_i$. Put $V=(V_0+V_1)/2$. The normalized conditional energy from inactive flips, $E_{\rm free}$, satisfies $V\le E_{\rm free}/2$, since the first positive full-cube eigenvalue is 2 by Walsh expansion.

Under the independent law $\nu_0\otimes\nu_1$, the two conditional means are independent. By the variance decomposition,
$$
 \operatorname{Var}(h\mid F=\sigma)
 \le V+\tfrac12\mathbb E_{\nu_0\otimes\nu_1}(r_0-r_1)^2 .
$$
The two conditional variances of $r_i$ enter with factor $1/2$, the squared difference of means with $1/4$. On this joint law $\mathbb E(h_i-r_i)^2\le2V_i$ by conditioning on an additional event of probability $1/2$. The normalized conditional energy of the equal-sign selector edges is
$$
             E_{\rm switch}=\tfrac14\mathbb E_{\nu_0\otimes\nu_1}
                                               (h_0-h_1)^2.
$$
The factor is the conditional probability of $t=0$ and the second copy having the desired sign. The edge is counted once. Inserting $h_0,h_1$ between the means and using the square of a sum of three terms yields
$$
      \operatorname{Var}(h\mid F=\sigma)\le 7V+6E_{\rm switch}
                                          \le6(E_{\rm free}+E_{\rm switch}).
$$
Average over $\sigma$ to prove (3). In particular each sign class is internally connected. This argument is independent of the geometry of the level sets of $P$.

## 4. The second and third eigenvalues

Order the eigenvalues with multiplicity as $0=\lambda_1\le\lambda_2\le\lambda_3\le\cdots$. Equation (3) on the codimension-two space perpendicular to $1,F$ gives
$$
       \boxed{\quad q/24\le\lambda_2\le2(q+\Delta),\qquad
                   \lambda_3\ge1/6.\quad}                         \tag{4}
$$
For the upper bound use $F$ in the Rayleigh quotient. For the lower bound write a mean-zero $h$ as $bF+u$ with $u\perp F,1$. On the matching, $(v+w)^2\ge v^2/2-w^2$ applied to the differences gives energy at least $q b^2-2\|u\|_2^2$, using disjoint endpoints and $qN/2$ edges. Use $1/24$ of this matching energy together with (3), obtaining $q b^2/24+\|u\|_2^2/12$. The argument includes $q=0$ without a positive lower bound in that case. If $q>0$, $B$ is connected. If $q=\Delta=0$, it has exactly two connected components.

## 5. Scaling a single eigenvector

Suppose $q>0$ and $2(q+\Delta)<1/6$. Then the second eigenvalue $\beta$ is simple. Choose its unit eigenvector $v$ in the probability norm with $c=\langle v,F\rangle\ge0$. By (2) and the spectral gap,
$$
      1-c^2\le12(q+\Delta),\qquad \|v-F\|_2^2\le24(q+\Delta).
                                                                    \tag{5}
$$
The sup norm is also controlled if $n(q+\Delta)$ is small. In the heat evolution for time $12n$ all components of $F$ except $cv$ contract in probability norm to at most $e^{-2n}$. The error in sup norm is at most $\sqrt N e^{-2n}$. The full heat operator is a contraction in sup norm because it is a convex combination of powers of the stochastic matrix $\mathrm{Id}-L_B/n$ by the exponential series. Hence
$$
           1\le\|v\|_\infty\le
                   \frac{e^{12n\beta}}c(1+\sqrt N e^{-2n}).        \tag{6}
$$
When $q+\Delta=o(1/n)$ these bounds make $v$ uniformly bounded with sup norm tending to one. They do not show uniform closeness to $F$ at every vertex.

With $\delta$ the total variation distance of the two Walsh probability laws, Parseval and Cauchy–Schwarz give $\delta\le\|v-F\|_2$. Using a coupling agreeing on the common mass, the chain rule gives
$$
          |H(\widehat v^2)-H(F)|\le h_2(\delta)+n\delta\ln2
$$
where $h_2$ is binary entropy in nats. In particular $q+\Delta=o(n^{-2})$ gives additive entropy error $o(1)$. All estimates in §§3–5 hold for every choice satisfying their respective finite hypotheses.
