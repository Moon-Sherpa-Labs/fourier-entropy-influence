# Incidence bounds and a necessary structure in the lowest band

## 1. Any sign, any low-degree selection

Let $F$ be any Boolean sign on $N$ fair inputs and $p_S=\widehat F(S)^2$. Choose any family $\mathcal A$ of labels of size at most $D$. For a set $T$ of $l$ directions, $1\le l\le D$, put
$$
  A_T=\sum_{S\in\mathcal A,\ S\supseteq T}p_S,\qquad
  M_T=\sum_{S\supseteq T}p_S,\qquad
  W_l=\sum_{|T|=l}M_T=\mathbb E\binom{|S|}l .
$$
Use the same definitions for $T=\emptyset$ so $A_\emptyset$ is the selected mass. For an integer $r\ge2$, put $\theta=1-1/r$, $K=2^{2(l-1)\theta}(2r-1)^{D-l}$. Then
$$
 A_T\le K M_T^{1+\theta},\qquad
 \Pr\{S\in\mathcal A,\ \exists T\subseteq S,\ |T|=l,\ A_T\le\tau\}
      \le \tau^{\theta/(1+\theta)}K^{1/(1+\theta)}W_l .             \tag{1}
$$
The second estimate holds for every $\tau\ge0$. It concerns the event that **any** of the subsets has small selected incidence. In particular it is stronger than sampling a single uniform subset. The expectation in $W_l$ must use the entire law.

To prove this take $h=\partial_T F=\mathbb E_{x_T} F\chi_T$ on complementary inputs. This signed face average has squared norm $M_T$. Its values lie in $2^{1-l}\mathbb Z$, since it is a sum of $2^l$ signs divided by $2^l$. In particular $\mathbb E|h|\le2^{l-1}M_T$. Let $g$ be the projection of $h$ onto the labels $S\setminus T$ for $S\supseteq T$ selected. Then $\mathbb E hg=\|g\|_2^2=A_T$ and $\deg g\le D-l$. Interpolation by Hölder gives
$$
 \|h\|_{2r/(2r-1)}
      \le \|h\|_1^\theta \|h\|_2^{1-\theta}
      \le 2^{(l-1)\theta} M_T^{(1+\theta)/2}.
$$
Also $\|g\|_{2r}\le(2r-1)^{(D-l)/2}\sqrt{A_T}$. Indeed expanding the even power of $a+x_i b$ and averaging over $x_i$ gives a sum of even terms. Apply Hölder on the other variables and use $\binom{2r}{2j}\le\binom rj(2r-1)^j$ to bound its $2r$-norm squared by $\|a\|_{2r}^2+(2r-1)\|b\|_{2r}^2$. Induction gives the stated estimate. These steps also cover constants. Hölder on $\mathbb E hg$ and division for $A_T>0$ prove the first inequality. For $A_T\le\tau$ use $A_T=A_T^{\theta/(1+\theta)}A_T^{1/(1+\theta)}$, sum and take a union bound to prove the second. For $r=2$ this reads
$$
    A_T\le 2^{l-1}3^{D-l}M_T^{3/2},\quad
    \Pr(\text{specified event})\le
                   \tau^{1/3}(2^{l-1}3^{D-l})^{2/3}W_l .            \tag{2}
$$
## 2. What failure of universal FEI would imply

Write $a=3/\ln2$, $L=\ln N$. If the optimal FEI constant in nats is infinite, there is a sequence of **odd, projective-group invariant signs** on $N=2^b+1$ positions, with $N$ tending to infinity, for which
$$
 \begin{gathered}
     I/L\longrightarrow a,\qquad I_i=I/N,\qquad H/I\longrightarrow\infty,\\
     |S|/L\ \xrightarrow{\rm law}\ aJ/2,\qquad
     \Pr(J=j)=2^{-j},\quad j=1,2,\dots,\\
     \mathbb E(|S|/L)^r\longrightarrow\mathbb E(aJ/2)^r
                       \quad\text{for every fixed integer }r\ge1,\\
     -\ln p_S/L\longrightarrow\infty,\qquad
     (-\ln p_S)/H\longrightarrow1\quad\text{in probability}.
 \end{gathered}                                                     \tag{3}
$$
In addition one may require
$$
                   W_l\le L^{(1+o(1))l}
                     \quad\text{uniformly for } 1\le l\le L/100.   \tag{4}
$$
For clarity these are necessary examples **conditional on failure**, not a sequence known to exist.

Take seeds $f_j$ with $H(f_j)/I(f_j)\ge j^3$, and set $z_j=1/j$. For each fixed $j$ apply [the joint law](SPECTRUM.md) and [the moment construction](MOMENTS.md). The limiting mean of the normalized surprise is $z_jH(f_j)/I(f_j)+12$ and its limiting law differs from that mean by $6J-12$. Dividing by the mean makes that difference tend to zero in probability as $j\to\infty$. To take a diagonal, choose $N_j$ increasing sufficiently fast at step $j$ to approximate the two mean limits and degree moments through order $j$ within $1/j$, and the joint limiting law within the following finite tolerances. For group numbers $1$ through $j$ require the probabilities of boxes of radius $1/j$ around their limiting pairs to be within $1/j^2$ of $2^{-1},\ldots,2^{-j}$ respectively. These boxes are continuity sets and disjoint for large $j$. Finally require $C_0(1+z_j n_j/I(f_j))\le L^{1/j}$ in MOMENTS (1), which is possible by keeping the seed fixed first. This gives (3) and (4). The construction and (3) also preserve exact conditional uniformity of all inclusion probabilities through triples at each degree of positive mass.

## 3. Five coordinates cannot be uniform

The following conclusion holds for **any** sign sequence having the degree law and bounded normalized fifth moments of (3), without any seed representation. Put
$$
 \mathcal A=\{S:\ ||S|/L-a/2|\le 0.02\},\qquad
 D=\lfloor (a/2+0.02)L\rfloor .
$$
This family has mass tending to $1/2$. Declare a five-set heavy if $A_T>N^{-4.9}$. Then
$$
 \Pr(S\in\mathcal A,\ \text{all five-subsets of }S\text{ are heavy})
                                  \longrightarrow 1/2.              \tag{5}
$$
Indeed $W_5=O(L^5)$, and $2(a/2+0.02)\ln 3<4.9$ (even $\ln2>0.69$, $\ln3<1.10$ suffice). Apply (2) with $l=5$. The exceptional mass is at most
$O(L^5)N^{[2(a/2+0.02)\ln3-4.9]/3}=o(1)$.

There are at most $\binom D5 N^{4.9}$ heavy five-sets since $\sum_{|T|=5}A_T\le\binom D5$. Under transitivity on ordered triples, the collection of heavy five-sets is invariant and each triple has the same number of extensions to them. This number is at most $10\binom D5 N^{4.9}/\binom N3=N^{1.9+o(1)}$. Thus in the lowest group almost every label is a clique in a sparse five-uniform hypergraph. Exact uniformity at order five, even just within this band, is impossible since it would give every $A_T\le\binom D5/\binom N5<N^{-4.9}$ for large $N$. This reasoning does not settle uniformity at order four.

## 4. A cover by polynomially many sets of coordinates

For any fixed $\epsilon>0$, (3)'s degree and fixed-moment conditions alone give a cover of all but $o(1)$ of the band mass by subsets of $N^{4.9+o(1)}$ coordinate sets of size at most $O(L N^\epsilon)$. Choose a fixed integer $l>4.9/\epsilon$ and use (2) with that $l$. With probability $1/2-o(1)$ the sampled label is in the band and each $l$-subset has $A_T>N^{-4.9}$. For large $N$ its degree is at least $l$, so the same holds for every smaller subset by inclusion.

Start at $T=\emptyset$ and, while possible, add a member $i$ of the label outside $T$ with $A_{T+i}/A_T\le N^{-\epsilon}$. Reaching size $l$ would contradict the stated incidence. At termination the label lies in the set
$$
       U_T=T\cup\{i\notin T:A_{T+i}/A_T>N^{-\epsilon}\}.
$$
It has size at most $l+D N^\epsilon$ because $\sum_{i\notin T}A_{T+i}\le D A_T$. There are at most $N^{4.9}\sum_{j<l}\binom Dj$ possible $T$ by the same incidence count.

Assume also (4). For each fixed $\delta>0$ the coordinate sets can be taken of size $O(L^{3+\delta})$ at the expense of a larger **fixed** polynomial in $N$ for their number. Here are the parameters for (1). Choose $r$ large enough that $(1+\theta)/\theta<2+\delta/3$. Choose $c>0$ large enough and $B$ such that
$$
  [(1+\theta)c+(a/2+0.02)\ln(2r-1)]/\theta
                <B<(2+\delta)c .
$$
Use $l=\lfloor cL/\ln L\rfloor$, eventually at most $L/100$, and $\tau=N^{-B}$. By (4), $\ln W_l\le(c+o(1))L$ when $W_l>0$. Equation (1) now makes the exceptional mass $o(1)$. Use the same greedy process with step threshold $L^{-(2+\delta)}$. Its $l$-fold product is below $\tau$ for large $N$. The sets have size at most $l+D L^{2+\delta}$, and their number is bounded by $N^B\sum_{j<l}\binom Dj=N^{B+o(1)}$ using $\binom Dj\le(eD/j)^j$ for $j\ge1$.

**Limit of this route.** A cover of coordinates is not a list of individual Fourier labels. The latter may still require $\exp(O(L\ln L))$ entries even when only degrees of order $L$ are considered in one of these sets. The particular constructed signs already have a stronger description using the active templates of SPECTRUM. The incidence conclusion applies directly from the degree moments without knowing the templates. No conclusion here bounds the entropy per unit of influence uniformly.
