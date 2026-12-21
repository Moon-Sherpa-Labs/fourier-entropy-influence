# Entropy of positions within occupied blocks

Use a sign on a fair cube with data bits $X$ and arbitrary remaining bits $Y$, called controls. Partition the data sites into $m$ blocks $B_j$. Let $S$ denote **only the data part** of the Walsh label and $K_j=|S\cap B_j|$, $K=(K_j)$. Write $p(s)=\Pr(S=s)$, $p_K(k)=\Pr(K=k)$, $d(k)=\sum k_j$, $I_X=\mathbb E|S|$, $v_X=\Pr(S\ne\emptyset)$, and $I_Y$ for the sum of the control influences. Use $L=\ln 2$ and entropy in nats.

## 1. An unrestricted estimate

Take $K'$ an independent copy of $K$. Define
$$
      C(k)=\mathbb E\prod_j \binom{K'_j}{k_j},
       \qquad \binom ab=0\ \text{for } b>a .
$$
Then for every sign,
$$
 \boxed{\quad H(S)\le 2H(K)+2L(I_X-v_X)
                  +2\mathbb E\ln C(K)+2I_Y .\quad}                \tag{1}
$$
The logarithm can have either sign since the product counts choices of subsets. It is finite on the support because $C(k)\ge p_K(k)$, and $C(0)=1$. The data entropy here includes all locations within blocks.

First suppose there are no controls. For any nonempty $s$ with $d=|s|$, the mixed signed half-difference has values in $2^{1-d}\mathbb Z$. Its mean is $\widehat f(s)$, and its second moment is $\Pr(s\subseteq S)$ by Parseval. Hence $|\widehat f(s)|\le 2^{d-1}\Pr(s\subseteq S)$. For $s=\emptyset$ use one. Sum over the class $\mathcal B(k)$ of labels of shape $k$, counting how many are contained in a fresh $S$. This gives
$$
               \sum_{s\in\mathcal B(k)}\sqrt{p(s)}
                        \le 2^{(d(k)-1)_+} C(k).                   \tag{2}
$$
At fixed $k$ of positive probability Jensen's inequality under $p(\cdot\mid k)$ for the log of $1/\sqrt{p(s)}$ gives
$$
       \mathbb E[\ln(1/p(S))\mid K=k]
       \le 2\ln\left(\frac{\sum_{s\in\mathcal B(k)}\sqrt{p(s)}}{p_K(k)}\right).
$$
Average to prove (1) without the last term.

For controls fix $Y=y$ in the input domain and use the result for that sign. The averaged data laws are exactly $p$ by Parseval. The increase of entropy over their mean entropies is at most $2I_Y$, by applying [the two-point entropy estimate](../channels/GRAPH.md) to each data coefficient as a function of $y$ and summing. To pass to averaged shapes, combine $H(K)$ and $\mathbb E\ln C(K)$ into $\sum_k p_K(k)\ln(C(k)/p_K(k))$. For each $k$ the term is jointly concave in its two nonnegative masses by the log-sum inequality and $C(k)$ is linear in the shape law. Thus this combination cannot decrease on averaging. This proves (1) including controls. Inequality (2) was used on individual sections. Applying it directly to square roots of averaged probabilities fails. For example use two control bits to output one of four data signs uniformly. With one block, $K=1$ always, $C(1)=1$, and the sum of the square roots of the four averaged masses is $4\sqrt{1/4}=2$. Each individual section gives exactly one.

## 2. One location in each occupied block

Suppose every positive data label uses at most one site per block. Equivalently the sign is affine separately in each block when other inputs are fixed. Indeed a zero marginal mass requires every corresponding Walsh coefficient to vanish, and conversely the affine restriction eliminates all the offending terms by orthogonality. Write $T=\{j:K_j=1\}$. Here $C(T)=\Pr(T\subseteq T')\le1$. Hence
$$
              H(S)\le 2H(T)+2L(I_X-v_X)+2I_Y .                   \tag{3}
$$
For a sign without controls this reduces the block alphabet sizes to two at a dimension-independent cost and a factor of two in front of the activation entropy. If $C_m^*$ denotes the maximum ordinary sign ratio in nats through dimension $m$, then
$$
              H(S)\le (2C_m^*+4+2L)I_X+2I_Y .                   \tag{4}
$$
To see this first work with a fixed input value of all controls. Multiply every data input by an independent fair sign $\xi_i$ and then use one common input sign $z_j$ in block $j$. For fixed $\xi$ this gives a sign on $m$ bits. Its coefficient at $T$ is $\sum_{s\in\mathcal B(T)}\widehat f(s)\chi_s(\xi)$ by the one-location hypothesis. The averaged squared spectrum is the activation law and the mean influence is $I_X$ within the section. By the same two-point bound the entropy of the average exceeds the mean entropy by at most $2I_X$, since the squared coefficients in the $\xi$ variables have total degree moment $I_X$. Thus $H(T)\le(C_m^*+2)I_X$ on that section. Apply (3) there, then average over controls and charge their $2I_Y$ once. For $m=0$ all data quantities are zero. The hypothesis does not restrict singleton blocks, and the appearance of $C_m^*$ leaves the general bound unresolved.

## 3. Testing the matrix relaxation

In the [matrix example](MATRIX.md) use all data blocks and include the control bit and the $b$ physical auxiliaries among controls. If its displacement law were the squared spectrum of a sign, (3) would apply. In fact
$$
 H(S)\ge\delta m k L/2,\quad H(T)\le h(\delta)+\delta mL,\quad
 I_X=\delta m/2,\quad I_Y=\delta(b+1).
$$
The first inequality already follows by keeping only the conditional entropy of the data locations given $T$. Given $T$ the chosen locations are independent and uniform in their occupied blocks, including the deterministic empty case. The second inequality reveals the control first. The right side of (3) is $O(\delta k)$ while the left side is at least $\delta m k L/2$. This rules out the laws even without any test of the spacing of individual Walsh coefficients.

## 4. Limitation from high degrees

Taking a single block without controls gives $C(d)=\mathbb E\binom{|S|}{d}$. A tiny mass at high degrees can overwhelm this estimate. For example take a character on $a$ sites, append $a^2-a$ unused sites, and switch to parity of all $a^2$ sites on the event that $r=\lceil 6\log_2 a\rceil$ fresh selector bits are all zero, for $a\ge2$. Put $\epsilon=2^{-r}$. Treat **all** bits as data in one block. The first character has mass $(1-\epsilon)^2$ at degree $a$. The second branch has total mass $\epsilon$ at degrees at least $a^2$ since their data labels are distinct. Therefore
$$
 C(a)\ge \epsilon\binom{a^2}{a}\ge\epsilon a^a .
$$
Also $I=(1-\epsilon)a+\epsilon a^2+r\epsilon$ by the two disjoint spectral branches. All the terms $p_K(k)\ln(C(k)/p_K(k))$ are nonnegative. Just the term for $a$ divided by $I$ grows at least on the order of $\ln a$. Yet the whole spectrum is supported on at most $2^{r+1}$ labels, giving $H/I\to0$. The example explains why the general moment term cannot simply be discarded on the grounds that multiple hits are rare.
