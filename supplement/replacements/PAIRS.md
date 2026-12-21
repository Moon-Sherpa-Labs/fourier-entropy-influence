# Rounding by sampling integer polynomials on pairs

Use [COVER (7)](COVER.md) and denote its two limiting log norms per copy by $\sigma_-(f)$ and $\sigma_+(f)$. The input $f$ is always a fixed Boolean sign. Its spectral label $S$ has law $p$, entropy $H$ in nats and mean size $I$. This argument exploits both positions and signs of coefficients. It can improve on the exact covering rate even after tensorization.

## 1. A criterion with no normalization loss

Let $F_m=f^{\otimes m}$ on disjoint inputs. Suppose that for every sufficiently small $\delta>0$ and every sufficiently large $m$ there is a family $\Gamma_m$ with $p^{\otimes m}$-mass tending to one on which
$$
     |s|\le m(I+\delta),\qquad -\ln p^{\otimes m}(s)\le m(H+\delta).
$$
Write $P_m$ for the Fourier projection of $F_m$ onto that family and $W_m$ for the sum of the absolute values of its coefficients. Suppose a random integer-valued polynomial $Y$ on the product cube satisfies
$$
 \deg Y\le m(I+\delta),\qquad
 \mathbb E Y=P_m/W_m,\qquad
 \mathbb E\|Y\|_2^2\le 2^{-m(K-\delta)} .                         \tag{1}
$$
Here the expectations are over the choice of the polynomial. Then
$$
 \boxed{\displaystyle H\ge K\ln4,\qquad
        \sigma_+(f)\le H/2-K\ln2.}                               \tag{2}
$$
Indeed $W_m=\sum_{s\in\Gamma_m}p^{\otimes m}(s)/|\widehat F_m(s)|\le e^{m(H+\delta)/2}$. Average the correlation with $F_m$. Because $|Y|\le Y^2$ on integer values,
$$
 \|P_m\|_2^2/W_m=\mathbb E\langle Y,F_m\rangle
       \le\mathbb E\|Y\|_2^2 .
$$
Taking logarithms proves $H\ge K\ln4$ in the limit. Put $b=2^{-m(K-\delta)}$ and $M=\lceil e^{m\delta}W_m^2 b\rceil$. For $G$ the sum of $M$ independent copies of $Y$ and $a=M/W_m$, the variance identity gives
$$
              \mathbb E\|G/a-P_m\|_2^2\le W_m^2 b/M\le e^{-m\delta}.
$$
Select a realization at most the average. It has $\|G\|_2/a\to1$ and normalized correlation tending to one since $\|P_m-F_m\|_2\to0$. The ceiling in $a\le e^{m\delta}W_m b+1/W_m$ is harmless as $W_m\ge\|P_m\|_2\to1$ or larger, and $H/2-K\ln2\ge0$. Send $m$ to infinity before $\delta$ to zero, which gives (2) at every fixed correlation threshold strictly between zero and one. No infinite integer table is required.

## 2. Disjoint exchanges

We give several sufficient rules for (1). Within a class of labels with a common degree, absolute coefficient and sign, suppose a random choice of $k$ disjoint exchanges and fixed entries gives a uniform label of the class after independent fair orientations. On each exchanged piece one chooses between two distinct Walsh characters $\chi_a,\chi_b$. The piece may comprise many coordinates. The product of the fixed characters, the common sign and the factors
$$
                             (\chi_a+\chi_b)/2
$$
is integer-valued, since each factor is in $\{-1,0,1\}$. Each piece uses a disjoint set of input coordinates. Its whole expansion consists of $2^k$ distinct labels with coefficient of magnitude $2^{-k}$ and the correct sign. Thus the squared probability norm is $2^{-k}$. Its expected coefficients are the common sign times the uniform law on the class. The degree condition holds when each orientation gives a label in the class.

Choose the class at random in proportion to its total absolute coefficient weight in $\Gamma_m$. This gives $\mathbb E Y=P_m/W_m$. It suffices to keep whole classes with high total squared mass, typical degree and surprise as above, and $k\ge m(K-\delta)$. The orientations are a device to describe the Fourier expansion. The sampled table uses the entire product of half sums.

### Rule A. All signs

In each empirical type of the $m$ labels of $f$, all product coefficients are identical including sign. Counts are fixed, say $m_s$, with maximum $m_*$. One may pair
$$
               k=\min(\lfloor m/2\rfloor,m-m_*)
$$
disjoint pairs of positions with different labels. For example, list equal labels consecutively, and pair the first $k$ positions with the last $k$ in order. The index separation $m-k$ is at least $m_*$, so each pair differs. At a pair use the two block characters corresponding to $(s,t)$ and $(t,s)$. A uniform permutation of all positions makes the resulting law uniform on the entire type. The law of large numbers for the type at fixed $f$ gives (1) with
$$
                         K=\min(1/2,1-\max_s p_s).                \tag{3}
$$
For a character $K=H=0$. This deduction makes no independence assumption on the sites of one label.

### Rule B. Conditional products in the frequency coordinates

Partition the occupied labels into classes $c$. Suppose that within each class the label law is a product of independent bits of probabilities $u_{ci}$, including possible deterministic bits. Require the Fourier signs in that class to be a fixed sign times a product of fixed signs raised to the chosen bits. Then one can use
$$
                K=\sum_c p(c)\sum_i \min(u_{ci},1-u_{ci}).       \tag{4}
$$
In a product of $m$ copies fix the class at each position, and the number of ones at each coordinate among positions of each class. These data determine the degree, surprise and product sign. Conditional on the data, column patterns are independent and uniform for the indicated counts, also for deterministic columns. In each column within each class, pair as many ones with zeros as possible, then apply an independent uniform permutation of those positions. The exchange is between two individual site characters. Different columns have disjoint input coordinates even when the position indices overlap. Fair orientations have the required uniform distribution. The total number of pairs divided by $m$ tends in probability to (4) by the law of large numbers for all class and column counts. The degree and surprise have the required concentration as well. All of the events selecting the good classes in the product depend only on these data.

### Rule C. Symmetric profiles

On $n$ sites, if the Fourier coefficient is constant on each level, one can use $K=\mathbb E\min(|S|,n-|S|)$. Given the degree in each copy, use the same exchange between one and zero sites within that copy, randomizing by a uniform permutation. All occupied labels at that degree have the same Fourier sign. This rule applies to arbitrary symmetric profiles, with no inequality comparing their entropy to that of single thresholds. It supplies a bound on approximation cost in terms of entropy, and a lower bound on entropy by (2). For a separate upper bound see [the multiple-transition proof](../shattering/SURVIVAL.md).

## 3. A tight limiting value on the rare point family

For $f_r$ of [SAVINGS](SAVINGS.md) with $r\ge3$, take the singleton zero class and classify every other label by the location $i$ of its first one. Then all later bits are independent fair, the first $i$ bits are deterministic, and the Fourier sign on every nonzero class is negative. In (4) each nonempty label pays for its first one only, in the sense that
$$
       K=I-\nu,\qquad
       H/2-I\ln2\le\sigma_-(f_r)\le\sigma_+(f_r)
                  \le H/2-I\ln2+\nu\ln2,\quad
       \nu=4\cdot2^{-r}(1-2^{-r}).
$$
The lower bound is [COVER (7)](COVER.md). Since $\nu/I=2(1-2^{-r})/r$,
$$
 \boxed{\displaystyle
       \lim_{r\to\infty}\frac{\sigma_-(f_r)}{I(f_r)}
       =\lim_{r\to\infty}\frac{\sigma_+(f_r)}{I(f_r)}
       =\ln2 .}
$$
The order is the copy limit at fixed positive degree slack, then slack to zero, then $r\to\infty$. In comparison, the covering upper bound $J/(2I)$ tends to $\ln(5/2)$, and rounding Walsh coefficients separately gives $H/(2I)\to2\ln2$. The rare point limit concerns allowed integer tables at almost the mean degree. The [different construction using count truncation](INTEGER.md) achieves norm near one by allowing a larger degree multiple. There is no contradiction between the statements.

**Remaining gap.** In these rules every exchange consumes at least one unit of degree, so $K\le I$. The improvement on $H/2$ in (2) is at most $I\ln2$. The bound still contains the full leading entropy term if the ratio were unbounded. To prove the universal estimate by this route requires an integer approximation bound independent of that term or a new constraint on $H$ itself.
