# A restriction estimate with a separate cost for height

All logarithms are natural. For a real table $z$ on $n$ fair sign inputs let
$$
 p_S=\widehat z(S)^2,\qquad d=|S|,\qquad
 W(z)=\sum_S d p_S,\quad T_+(z)=\sum_{S\ne0}p_S\ln(1/p_S).
$$
Use expectation-normalized Walsh coefficients and continuous zero terms. These masses need not sum to one. In particular $T_+$ can be negative. The energy $W$ is the sum over inputs of the mean squared half-difference, equal to the standard influence for signs.

If $z$ has **integer values** with $|z|\le M$ for some real $M\ge1$, then
$$
 \boxed{\displaystyle
 \sum_{d>0}p_S\left[\ln(1/p_S)-2d\ln d-(d-1)\ln M^2\right]_+
                         \le 16 W(z).}                             \tag{1}
$$
This applies separately to arbitrary subsets of labels. The dependence on height is needed. See [the sharp example](EXTREMES.md). A constant integer offset can always be subtracted before applying (1) as nonempty coefficients are unaffected.

We give a proof using a modification of [the earlier restricted selections](../selection/BOUNDARY.md). Here the constant loss is paid with all the energy. In return we need no change of the selected fractions between the two children. The proof also indicates precisely where the integer assumption enters.

## 1. One restriction

Divide $z$ by $M$. Until §4 write $p$ for the resulting masses, so $\sum p_S\le1$ also on every restriction. Select fractions $0\le\lambda_S\le1$ on nonempty labels. Write
$$
 r_S=p_S\lambda_S,\quad m=\sum d r_S,\quad
 H=\sum_{d>0}\eta(r_S),\quad
 P=4\sum_{d>0}d p_S\lambda_S\ln\lambda_S,\quad
 Z=\sum_{i\ne l}r_i r_l ,
$$
where $\eta(u)=-u\ln u$, and $i,l$ denote singleton labels in the ordered sum. For a table statistic $F$ define
$\mathcal L F=(n-1)F-\sum_j\mathbb E_j F^{(j)}$, using uniform fixing of bit $j$.

When fixing $j$, pair each nonempty $A$ omitting $j$ with $A+j$. Write $k=|A|$, $a,b$ for the two coefficients, $w=a^2+b^2$, $u=b^2/w$, $c=2ab/w$, $r=r_A+r_{A+j}$ and $\tau=r_{A+j}/r$. On either child retain fraction $r/w$ at $A$, so the child masses are $r(1\pm c)$ and their average is $r$. Zero denominators may be assigned zero, with zero terms omitted. No selection is made at the child empty set.

Expanding and using $h$ for binary entropy gives
$$
 \begin{split}
 \mathcal LH&=\sum_{j,A}r[h(\tau)+\psi(u)]-\sum_{d\ge2}\eta(r_S),\\
 \mathcal LP&=4\sum_{j,A}k r\,\mathrm{KL}(\tau\Vert u),\qquad
 \psi(u)=\ln2-h(1/2+\sqrt{u(1-u)}).
 \end{split}                                                       \tag{2}
$$
Here KL is for Bernoulli laws. In the first line the mass split contributes $r h(\tau)$, the two outputs have mean entropy $\eta(r)-r\psi(u)$, and dropping a singleton cancels its own subtracted entropy. In the second line, the extra unit of degree on an upper member, including a dropped singleton, contributes precisely $P$ after summation and cancels the subtracted copy. What remains is the entropy of the two fractions relative to their common child fraction.

Since $\psi(u)\le2u$ by the [two-point integral](../sampling/TWISTS.md), for $k\ge1$ put $a_k=-4k\ln(1-1/(2k))$ to get
$$
               \psi(u)-4k\,\mathrm{KL}(\tau\Vert u)\le a_k\tau .
$$
Indeed the minimum of $4k\,\mathrm{KL}(\tau\Vert u)+a_k\tau$ equals $-4k\ln(1-u/(2k))$ by tilting the Bernoulli weights by $1,e^{-a_k/(4k)}$. This is at least $2u$. Deterministic pairs obey the same inequalities.

## 2. Controlling the sum of the binary entropies

Temporarily give the empty label mass one. Put $q=\sum r_S\le1$ and $q_2=\sum_{d\ge2}p_S$ using **unselected** masses in $q_2$. The sum of conditional entropies of membership bits given all the others is at most the entropy of the whole label by the chain rule. Applying this after normalizing by $1+q$ and removing the pairs with empty lower member gives
$$
 \sum_{j,A}r h(\tau)-\sum_{d\ge2}\eta(r_S)
 \le L(q)-\sum_i L(r_i)\le (1+\ln2)q_2+Z/2,
 \qquad L(s)=(1+s)\ln(1+s).
$$
The last bound follows from $L'\le1+\ln2$, $L''\le1$ and $L(0)=0$ on the unit interval.

We need $\mathcal L Z\ge Z-12q_2$. For a fixed $j$, the mean child singleton mass at $i\ne j$ is $r_i+r_{ij}$ with deviation of magnitude at most $2\sqrt{p_i p_{ij}}$. The increase of the ordered products from the mean shifts is bounded by the increase of the square of their sum, at most $2\sum_{i\ne j}p_{ij}$ because both sums of means are at most one. The covariance contributions are bounded above by
$4(\sum_{i\ne j}\sqrt{p_i p_{ij}})^2\le4\sum_{i\ne j}p_{ij}$.
The original ordered products survive in $n-2$ directions. Each unordered upper pair was counted twice. This proves the estimate, including the zero cases.

## 3. Summing the degree charges

For any scalar function $g$ zero at degree zero,
$$
 \mathcal L\sum_{d>0} r_S g(d)
             =\sum_{d>0}r_S\big[d(g(d)-g(d-1))-g(d)\big].
$$
This follows from the pair averages. It holds for unselected masses also. The bracket vanishes for $g(d)=d$, equals $\mathbf1_{d\ge2}$ for $g(d)=(d-1)_+$, and equals $d a_{d-1}$ on $d\ge2$ and zero otherwise for
$G(d)=d\sum_{k=1}^{d-1}a_k/k$.
We have $a_k\le2+1/k$ from $-\ln(1-x)\le x+x^2/[2(1-x)]$. Hence $G(d)\le d(2\ln d+4)$ by the harmonic sum and $\sum k^{-2}\le2$.

Use $J=\sum_{d>0}(d-1)p_S$ and $W=\sum d p_S$ in the scaled convention. By (2) and §2 the statistic
$$
          F= H-P-Z/2-8J-\sum r_S G(d)-m\ln(4M^2)-5W/e
$$
satisfies $\mathcal L F\le0$. Indeed $1+\ln2+6<8$. On zero bits $F=0$. On one bit the only nonempty squared coefficient $p$ is zero or at least $1/(4M^2)$ by the integer spacing before rescaling. Thus
$H-P=m\ln(1/p)+5p\lambda\ln(1/\lambda)\le m\ln(4M^2)+5W/e$.
These are the base cases. For $n\ge2$, $(n-1)F\le\sum_j\mathbb E_j F^{(j)}$ proves $F\le0$ by induction.

## 4. Restoring the units

Take the selection to be an indicator of any set of nonempty labels. Then $P=0$, $Z\le W$, $J\le W$. Multiply through by $M^2$ and use the original $p_S$. The left entropy contributes the additional $\ln M^2$ times selected mass. The term $m\ln(4M^2)$ leaves $(d-1)\ln M^2$ on the right in each selected label and at most $W(z)\ln4$ in addition. Since
$$
                \tfrac12+8+4+\ln4+5/e<16 ,
$$
choosing exactly the positive contributors proves (1).

More generally for a bounded real $z$ of height $M>0$, one can omit $m\ln(4M^2)$ and use instead, in the scaled induction, the sum over coordinates of $\mathbb E[\eta((\partial_i z/M)^2)]$, with the unscaled signed half-difference $\partial_i z$. This statistic has $\mathcal L=0$ since all surviving edge terms are preserved in expectation. It pays for $m\ln(1/p)$ on a single bit. Thus (1) holds with right side
$$
 (1/2+8+4+5/e) W(z)
             +\sum_i\mathbb E(\partial_i z)^2\ln\frac{M^2}{(\partial_i z)^2}
             -(\ln M^2)m_{\rm orig},
$$
where $m_{\rm orig}$ is the energy on the positive contributors in (1). To see the sign of the last term, restoring units adds $\ln M^2$ times selected mass to the left entropy, and the subtracted height price in (1) includes the remaining $d-1$ units. The edge expression is interpreted as zero for zero jumps.
