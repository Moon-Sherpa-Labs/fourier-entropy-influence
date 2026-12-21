# The joint law of degree and surprise for the symmetric signs

Take the stronger, disjoint-tuple construction of [APPROXIMATION](APPROXIMATION.md). Keep $L=\ln N$, $a=3/\ln2$, and a fixed nonconstant seed with influence $I$ and entropy $H$ in nats. For now $m=\lfloor zL/I\rfloor$ with fixed $z>0$. Under $P_S=\widehat B_N(S)^2$ the following joint convergence holds, with convergence of the two first moments:
$$
 \boxed{\displaystyle
 \left(\frac{|S|}{L},\frac{-\ln P_S}{L}\right)
       \ \xrightarrow{\rm law}\
       \left(z+\frac a2 J,\ zH/I+6J\right),\qquad
                \Pr(J=j)=2^{-j}\quad(j\ge1).}                      \tag{1}
$$
In particular
$$
           \frac{H(B_N)}{\ln N}\longrightarrow zH/I+12,\qquad
      \frac{H(B_N)}{I(B_N)}\longrightarrow\frac{zH/I+12}{z+a}.        \tag{2}
$$
The selector itself has ratio contribution $12/a=4\ln2$ in natural units. The factor $6$ in [TRIPLES](TRIPLES.md) was the smallest surprise increment, while the mean increment in this calculation is $12$.

Sections 1–3 also apply when $m/L\to\infty$ with $m\le L^4$ and the stronger template hypothesis, as required by [CONCENTRATION](CONCENTRATION.md). No bound on the seed ratio is assumed. We keep $f$ fixed throughout each limit.

## 1. Projecting the products and expanding the words

Use $u,k,r,l,Y$ of APPROXIMATION. For some fixed $\eta>0$, $0<\eta<I/2$, project each $F_i$ onto the labels of its data whose degree is within $\eta m$ of $mI$ and surprise within $\eta m$ of $mH$. Call it $Q_i$. The error has squared norm $O(e^{-c_\eta m})$ by the elementary concentration proof in CONCENTRATION §1. The support has cardinality at most $e^{m(H+\eta)}$, and its maximum coefficient is at most $e^{-m(H-\eta)/2}$. All these estimates remain valid if $H=0$.

Replace $F_i$ by $Q_i$ in $Y$. The norm of the change decays faster than every fixed negative power of $L$. Indeed the squared pointwise error is bounded by
$$
        (1+D)^{2l+5}\sum_i\mathbf1_{A_i}|F_i-Q_i|^2
$$
by counting candidate subsets and Cauchy–Schwarz. Conditional on the data of one index $i$, the expectation of $(1+D)^{2l+5}\mathbf1_{A_i}$ is at most $M^{-1}\exp(O((\ln L)^2))$. The tuple proof of TRIPLES §5 still works here. There are at most $2l+5$ extra positions, their assignments to repeated indices cost at most $(2l+7)^{2l+7}$, and for $p$ extra distinct indices the bound from their prefix overlaps and the conditioning is $\lambda^{p+1}2^{R\binom{p+1}{2}+pR}/M$. The logarithm of the sum of these bounds is at most $O((\ln L)^2)-\ln M$. Summing over $i$ proves the assertion since $m$ is at least a positive constant times $L$. Before and after projection all degrees are at most $mn+(l+1)(k+r)$.

Each term of the resulting polynomial uses a tuple of $p\le l+1$ signed indices on pairwise disjoint **full** templates. Designate the index providing $Q_i$ as its distinguished index. The other factors are the $p$ all-positive prefix indicators and a signed function of the $p$ suffixes of absolute value at most one, from the rank comparisons and the inclusion-exclusion sign. Its label is uniquely described within this term by a data label $T$ of $Q_i$ and one word label on the $k+r$ bits of each tuple member. Each coefficient in this term is bounded in magnitude by
$$
                         2^{-pk}|\widehat Q_i(T)|.                  \tag{3}
$$
A prefix indicator has all coefficient magnitudes $2^{-k}$. The suffix factor has all coefficient magnitudes at most one. Its bits are disjoint from all the prefix and data bits in this term.

## 2. Which word labels can be discarded

Call a word label active when it is nonempty, including a label using only suffix bits. An active word is regular when its number of prefix positions differs from $k/2$ by at most $k^{2/3}$. In every expanded term **retain** exactly the Fourier contributions where the distinguished word is active and every active word is regular. Denote the sum of the retained terms by $V$. This is a termwise operation before adding coincident coefficients.

We prove that the deleted part has squared norm smaller than any fixed negative power of $L$. The estimate must account for pairs of terms, since several different tuples can give the same Fourier label.

Take two tuples of sizes $p,p'$ and let $w$ be the number of distinct **group images** in their union, ignoring orientation. The number of common images is $c=p+p'-w$. If their distinguished images differ then the Fourier supports are disjoint for sufficiently large $N$. Indeed the first term requires at least $mI/2$ positions in the first distinguished data, while the second can supply at most $(l+1)R$ of these through other images, and none from the word of the first image itself. These bounds are incompatible. Hence we may suppose the distinguished images coincide. The data labels must match there and contribute an absolute product sum of at most one by Cauchy–Schwarz. The orientations may be opposite.

Consider the sum of the absolute products of matching coefficients of the two terms, allowing deletions on each side. For each common image the same word label must occur on both sides, since every other template in either term is disjoint from that image. There are at most $2^{k+r}$ choices per common image. For a noncommon word, any occupied position must be in the union of the opposite tuple's templates, giving at most $(l+1)R$ possible positions and at most $2^{(l+1)R}$ word labels there. By (3) an upper bound on the absolute product sum is
$$
  2^{-(p+p')k}\,2^{c(k+r)}\,2^{(p+p'-2c)(l+1)R}
                    \le 2^{-wk}\exp(O((\ln L)^2)).                  \tag{4}
$$
The number of ordered pairs with $w$ images is at most $M^w\exp(O((\ln L)^2))$ including the assignments of roles, signs and repetitions. Since $M2^{-k}=\lambda=O(\ln L)$, the total of (4) before any saving is at most $\exp(O((\ln L)^2))$.

There are two savings for a term whose contribution was deleted.

* If its distinguished word is empty, this common image has only one possibility in place of $2^{k+r}$. If a common active word is irregular, the allowed fraction is at most $2e^{-2k^{1/3}}$ by the binomial tail estimate. For clarity, the centered sum of $k$ fair zero-one variables has exponential moment $\cosh(s/2)^k\le e^{ks^2/8}$, by integrating $\tanh x\le x$ for $x\ge0$. Optimizing Markov at deviation $k^{2/3}$ and using both tails gives the estimate. The possible choices of the irregular image cost at most $l+1$.
* If the deleted contribution has an irregular active word on a noncommon image, its nonempty label must touch another distinct template in the opposite tuple. For any fixed assignment of roles to $w$ distinct group images, only an $O(w^2 b^2/N)$ fraction of those choices have an intersecting pair, by transitivity and a union bound, with $b=mn+L_0$. Here $b=O_f(L^4)$. This saves $N^{-1+o(1)}$ in the counting bound.

Apply these bounds to the sum of absolute inner products of the deleted pieces. Since $k\sim a L$ and $l,r=O(\ln L)$, both savings dominate $\exp(O((\ln L)^2))$ times any fixed power of $L$. This proves the deletion estimate. This use of the nonempty condition is essential. An arbitrary number of competitors with empty word labels can contribute to the same final label.

Combining with (3) and (4) of APPROXIMATION and the degree bounds for the two polynomial changes proves
$$
             \|B_N-V\|_2^2=o(L^{-10}),\qquad
             \mathcal D(B_N-V)=o(m/L).                             \tag{5}
$$
Indeed for polynomials of degree at most $d$ the energy is bounded by $d$ times the squared norm. The elementary norm and energy triangle inequalities apply, since energy is a squared seminorm.

## 3. Counting and bounding the retained coefficients

The active group images of a retained label are uniquely determined from the label. They are precisely the images in whose full templates the label occupies more than $(l+1)R$ positions. Each active word has at least $k/2-k^{2/3}$ positions. Inactive images in a term have no positions there, since they are disjoint from all other images in that term and the distinguished word is active. Other images meet the union in at most $(l+1)R$ positions. The distinguished image can also be recognized by using more than $(l+1)R$ of its data positions. Thus all representations in the retained sum give the same group number $j$ of active images, where $1\le j\le l+1$.

For the set $\mathcal V_j$ of nonzero labels of $V$ with this number,
$$
\begin{aligned}
  \big||S|-mI-jk/2\big|&\le \eta m+j(k^{2/3}+r),\\
  |\mathcal V_j| &\le \exp[m(H+\eta)+2j\ln M+O((\ln L)^2)],\\
  \sup_{S\in\mathcal V_j}|\widehat V(S)|
         &\le \exp[-m(H-\eta)/2-j\ln M+O((\ln L)^2)].              \tag{6}
\end{aligned}
$$
The first bound counts disjoint positions. For the second choose $j$ signed indices with a distinguished one, any of the $e^{m(H+\eta)}$ possible data labels, and the $j$ labels on $k+r$ bits. Use $k\ln2=\ln M-\ln\lambda$ and $j r=O((\ln L)^2)$. For the third, in a tuple of size $p$ the $j$ active images and the distinguished one are already known. There are at most $M^{p-j}\exp(O((\ln L)^2))$ choices of inactive images, orientations and roles. Sum (3) over these choices and over $p\le l+1$, using $2^{-pk}=(\lambda/M)^p$. All estimates in (6) are uniform in $j$.

The omitted labels, meaning the complement of the support of $V$, have $P$-mass $o(L^{-10})$ and degree mass $o(m/L)$ by (5). Their entropy is $o(m)$ by comparison with the weights $N^{-|S|}$ as in CONCENTRATION (3). These estimates and (6) require no limiting law for degree. They are the inputs to CONCENTRATION §3 when $m/L\to\infty$.

## 4. Joint convergence and the mean

Return to $m=\lfloor zL/I\rfloor$. For any fixed $\epsilon>0$ choose $\eta$ sufficiently small that $\eta m<\epsilon L/4$ for all large $N$. The true mass in $\mathcal V_j$ at surprise greater than $mH+2j\ln M+\epsilon L$ is at most $|\mathcal V_j|e^{-mH-2j\ln M-\epsilon L}$. The sum over $j$ tends to zero by (6). At surprise smaller than $mH+2j\ln M-\epsilon L$ there can be at most $e^{mH+2j\ln M-\epsilon L}$ labels in that group. Their squared mass for $V$ is therefore negligible by (6), also summed over all $j$. By (5) and the triangle inequality their true mass is negligible as well.

For any fixed $j$ the normalized degree on $\mathcal V_j$ lies within $\eta m/L+o(1)$ of $z+aj/2$, and the error term from $j(k^{2/3}+r)$ is $o(L)$ uniformly even for $j\le l+1$. Choose $\eta$ so small that the degree neighborhoods for successive groups are separated, for instance $\eta z/I<a/10$. The degree law of [GEOMETRIC](GEOMETRIC.md), applied to disjoint intervals of radius $a/5$ around each limiting point, now gives $P(\mathcal V_j)\to 2^{-j}$ for every fixed $j$. All omitted labels have vanishing mass. Taking $\eta,\epsilon$ arbitrarily small proves (1), since $2\ln M/L\to6$ and the mass beyond any fixed large group number is arbitrarily small in the limit.

For the entropy upper limit write $p_j=P(\mathcal V_j)$. The group index costs at most $\ln(l+2)=o(L)$ including the omitted group. The entropy contribution of the omitted labels is $o(L)$ by §3. Entropy within the other groups costs at most $\sum_j p_j\ln|\mathcal V_j|$, skipping empty groups. From (6), on these groups $j\le 3|S|/k$ for large $N$. The uniform first-moment tail bound of GEOMETRIC therefore gives $\sum_j j p_j\to2$. Dividing by $L$ proves an upper limit at most $z(H+\eta)/I+12$. Take $\eta\downarrow0$. The lower limit follows from the distributional limit by truncating the nonnegative normalized surprise at any finite height and then taking this height to infinity. This proves (2).
