# Unbounded variation of restriction entropy at bounded final ratios

This construction tests attempts to pay for each splitting scale separately. It uses graph phases on the original binary cube. The graph on **coordinate names** used for a phase is different from the cube graph on **input vertices** used for influence.

## 1. Entropy equals binary rank

For a simple undirected graph with adjacency matrix $M$ on $n$ coordinate names put
$$
 f(x)=(-1)^{q(x)},\qquad q(x)=\sum_{\{i,j\}\text{ edge}}x_i x_j+\ell(x)+c ,
$$
where the polynomial is over $\mathbb F_2$ and $\ell$ is linear. Translation by $z$ changes the exponent by $x\cdot Mz+q(z)+q(0)$. The autocorrelation $\mathbb E_x f(x)f(x+z)$ is zero outside $\ker M$ and equals $(-1)^{q(z)+q(0)}$ on that kernel. The exponent there is linear by the polar identity. Autocorrelation is the character transform of the squared spectrum. Inverting it shows the Fourier law is uniform on the affine set of characters agreeing with this linear functional on the kernel. In particular $H(f)=\operatorname{rank}_{\mathbb F_2}M$.

Every nonisolated coordinate has influence $1/2$, since its derivative in the exponent is a nonconstant affine function. An isolated coordinate has influence zero or one depending on its linear term. This proves $H\le2I$ for all such signs. Fixing outside bits changes the linear and constant terms and deletes the corresponding rows and columns. In [the notation for the restriction curve](FLOW.md),
$$
             F(t)=\mathbb E \operatorname{rank} M[R_t,R_t].
$$
## 2. Many different scales in one graph

Fix an integer $m\ge1$, let $L=4096=2^{12}$, $b_j=L^j$ for $1\le j\le m$ and $n=b_m$. At each scale $j$ partition the ordered coordinates into consecutive blocks of size $b_j$. Within each block include every edge between its first half and its second half. These edge sets are disjoint across scales since every smaller block lies entirely in one half of its containing larger block. Use their union, with zero linear and constant terms. Every vertex is nonisolated, so $I=n/2$.

Let $P(t)=F(t)/(nt)$ at positive $t$. At a single scale $j$ the corresponding normalized expected rank is
$$
    P_j(t)=\frac{2}{tb_j}\left[1-(1-t)^{b_j/2}\right]^2
       \le \min\{tb_j/2,\ 2/(tb_j)\}.
$$
Indeed in each block the restricted adjacency has rank two when both halves are hit, and zero otherwise. There is no independence assumption about the ranks at **different** scales. Rank subadditivity in both directions gives
$$
    P(t)\le\sum_i P_i(t),\qquad
    P(t)\ge P_j(t)-\sum_{i\ne j}P_i(t).
$$
The lower bound follows by writing the matrix at scale $j$ as the sum of the total matrix and all other matrices over $\mathbb F_2$.

Take $t_j=2/b_j$ and $s_j=t_j/64$. At $t_j$ the term $P_j$ is at least $(1-e^{-1})^2>1/4$. At smaller block sizes the upper bound sums to at most $1/(L-1)$ and at larger block sizes to at most $1/(L-1)$. At $s_j$ the bounds for $i\le j$ sum to at most $L/[64(L-1)]$ and those for $i>j$ to at most $64/(L-1)$. Thus
$$
       P(t_j)-P(s_j)>
           \frac14-\frac{2}{L-1}-\frac{L}{64(L-1)}-\frac{64}{L-1}
           >\frac15 .                                              \tag{1}
$$
The intervals $[s_j,t_j]$ are disjoint with dyadic endpoints. Between successive peaks the curve falls again. In fact $P(t_{j+1})-P(s_j)>1/5$ for $1\le j<m$ by the very same estimates.

Consequently the positive variation of $B=nP$, even just on the dyadic grid, exceeds $mn/5$. To see this, telescope on each interval and discard negative increments. The negative variation on the grid is also at least $(m-1)n/5$. Dividing by $I$ gives growth proportional to $m$ even though the terminal ratio $H/I$ is at most two. By (1) of [FLOW](FLOW.md), the integral of $\mathbb E U/t^2$ divided by $I$ also diverges along this example. Since $n=4096^m$, taking positive increments alone can cost order $\log n$.

This disproves any uniform upper bound on either positive variation proposed in §3 of FLOW. The same lower bound applies if positive parts are taken separately on individual signs before averaging, by convexity. The proof uses only rank inequalities and the stated geometric sums. Large matrices need not be constructed or sampled.

## 3. The obstruction can persist near any achieved ratio

For independent inputs the product of two signs has additive influence, entropy and curve $B$. For a fixed sign $h$ on $N_h$ bits, $B_h(t)\le N_h$ by the size of the label alphabet and expected number of free bits. Also $B_h(0)=0$ and $B_h$ is a polynomial.

Fix any nonconstant $h$ and any $\epsilon>0$. Tensor one copy of the $m$-scale sign $f_m$ with
$k_m=\lceil A n/I(h)\rceil$ independent copies of $h$, where $A>0$ is a fixed constant. Its ratio differs from $H(h)/I(h)$ by at most $(2+H(h)/I(h))/(2A+1)$. Choose $A$ large enough that this is below $\epsilon/2$. For all sufficiently large $m$, $k_m/n\le (A+1)/I(h)$. As $B_h(t)\to0$ at zero, there exists $j_0$ independent of $m$ so that $k_m B_h(s_j)\le n/20$ for $j\ge j_0$. Nonnegativity of $B_h(t_j)$ and (1) give a rise of at least $3n/20$ on each remaining interval. Total influence is at most $(A+3/2)n$ for sufficiently large $m$. Thus the positive variation per unit influence is unbounded within $\epsilon$ of this fixed ratio.

This argument does not place the examples among exact maximizers in their dimensions. If the universal supremum is finite it shows that being close to it alone does not bound positive variation. If it is infinite one can choose the initial ratio arbitrarily high.

## 4. Arbitrarily small individual influences and balance

These extra conditions can be imposed at the same time. For a sign $u$ on the data just constructed, gate it by $r\ge1$ fresh independent bits, taking $u$ if they are all zero and $+1$ otherwise. Put $p=2^{-r}$ and call the result $v$. The data influences are multiplied by $p$, and each control influence is $2p\Pr(u=-1)\le2p$.

For every $0<t\le1$,
$$
       0\le B_v(t)-p B_u(t)\le 2r.                             \tag{2}
$$
Indeed fix the retained sets and outside values. Let $a$ be the conditional probability that the gate is on, $s$ the number of retained controls and $g$ the restricted data sign. The data frequency marginal is $(1-a)\delta_\emptyset+a\,p_g$ by averaging the conditional squared spectra. Its entropy lies between $aH(g)$ and $aH(g)+h_2(a)$. Adding the control labels increases this by at most $s$. If $s=0$ then $h_2(a)=0$, and otherwise $h_2(a)\le1\le s$. Average using independence of controls from data and $\mathbb E s=tr$, then divide by $t$.

Given any target influence ceiling $\delta>0$ fix $r$ with $2p<\delta$. Multiply $v$ by an independent majority sign on an odd, fixed number $2b+1$ of variables large enough that each majority influence $\binom{2b}{b}/4^b$ is below $\delta$. Such a $b$ exists since these probabilities equal $\prod_{i=1}^b(1-1/(2i))$, which tends to zero. This product of signs is balanced. The added curve is bounded by $2b+1$ and the added influence is fixed. By (2) the terminal entropy of the product is $pH(u)+O_{r,b}(1)$, its influence $pI(u)+O_{r,b}(1)$, and each of the indicated rises is at least $3pn/20-O_{r,b}(1)$. Taking $m$ large proves the claims of §3 with ratio error below $\epsilon$, exact balance and all individual influences below $\delta$.

The calculations are for finite signs only. They exclude a class of proposed universal estimates. They supply neither an unbounded sequence of actual FEI ratios nor the desired upper bound.
