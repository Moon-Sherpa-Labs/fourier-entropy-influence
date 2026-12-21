# Exact fixed-dimension maximum on symmetric signs and a larger class

For each $n\ge1$ write $N=2^n$, $v_0=4(N-1)/N^2$, $I_0=2n/N$. Define the **bit** ratio
$$
  c_n=\frac{h_2(v_0)+v_0\log_2(N-1)}{I_0}.
$$
This is the ratio at a sign exceptional on one vertex. Its nonempty squared coefficients are all $4/N^2$, and every one of the $n$ edges at the exceptional vertex changes sign.

**Result for review.** The largest $H_{\rm bits}/I$ of a nonconstant permutation-invariant sign on $n$ bits is exactly $c_n$. Equality holds precisely for a sign exceptional at weight zero or weight $n$, up to global sign. The proof is computer assisted in a specified finite range.

A more general statement uses arbitrary finite lists of full-dimensional Hamming balls. A ball sign $b_j$ is negative at distance at most $r_j$ from any chosen vertex and positive elsewhere, with $0\le r_j<n$. Set
$$
   f=\pm\prod_{j=1}^m b_j,\qquad T=\sum_j I(b_j).
$$
Then
$$
                         H_{\rm bits}(f)\le c_n T .                \tag{1}
$$
For $n\ge2$, $m\ge1$ equality holds only for a single factor with one side a singleton, and then does hold. In particular if the changing **edge sets** of the ball signs are pairwise disjoint, $T=I(f)$, with the stated maximum and equality description in this larger class. The balls themselves can overlap. For symmetric signs use all the transitions at one common center. For $n=1$ every sign has zero entropy and every nonconstant sign is exceptional at a point. At $n=0$ there is no nonconstant ratio.

## 1. Saving a fixed amount on combining factors

Use nats in this proof and put $L=\ln2$. We first assume $n\ge4$. Use $W_d,M,R$ of [COMMON](COMMON.md). The spectrum of a translated ball changes by signs on the amplitudes. A radius above the middle can also be reflected by complementing the center and the output, giving representative $\min(r,n-1-r)$. Write $v_j$ for the variance of each factor, and $v$ for that of the product.

For two endpoints count how many factors change sign. The product changes precisely for an odd count. Thus all the identities in [COMMON §§1–2](COMMON.md) using endpoint parity hold with this count. In particular $M(f)\le\sum_j M(b_j)$ and $v\le\sum_j v_j$. This step works with shared edges as well. The influence itself satisfies
$$
     I(f)=T-2n\,\mathbb E\lfloor N_1/2\rfloor
$$
where $N_1$ is the count on a stationary one-step walk. The equality condition $I=T$ follows since each edge is tested with positive probability.

If $m\ge2$ then
$$
            \sum_j R(v_j)-R(v)\ge2(m-1)v_0 L .                   \tag{2}
$$
Indeed $v_j\ge v_0$ for every nonconstant sign by integrality of the two class sizes. Extend $R$ constantly past one. This extension is increasing in the weak sense and concave, as the left derivative at one is $\ln Z_*\ge0$. Then $R(a)+R(b)-R(a+b)$ is nondecreasing in each positive argument separately by the decreasing increments of a concave function. For $a,b\ge v_0$ it is at least $2R(v_0)-R(2v_0)=2v_0 L$ since $2v_0\le1$. Merge the terms one by one and use $v\le\sum_j v_j$. This proves (2).

## 2. The two strict comparisons

Let $\Delta_n=n(4L-c_n L)$ be the one-point shortfall in nats scaled by $n$. For $n\ge16$,
$$
                           \Delta_n/L<6/5 .                      \tag{3}
$$
To verify this use $-(1-v_0)\ln(1-v_0)\ge (1-v_0)v_0$ and the exact nonempty price $(2n-2)L$ of the one-point spectrum. This gives
$$
 \Delta_n/L\le4+(4n-4)/N-2(1-1/N)(1-v_0)/L
        \le4+4n/N-2.88(1-5/N)<6/5 .
$$
Here $1/L>1.44$ and $n/2^n$ decreases. With $F_r=4L-(M(f_r)+R(v_r))/I_r$ the comparisons needed are
$$
 \boxed{\quad n F_r>\Delta_n\quad (1\le r<n/2),\qquad
        nF_0+2(1-1/N)L>\Delta_n .\quad}                          \tag{4}
$$
The second is exactly the comparison for a singleton factor **after saving** $v_0 L$ from its entropy upper estimate. This saving is available for each singleton when $m\ge2$ by (2) since $2(m-1)\ge m$. For $m=1$ and a singleton use its exact entropy. In every other case, summing the strict bounds from (4) and applying (2) proves (1), strictly.

Here is why (4) holds. For all $n\ge161$ use a strict improvement in the [level walk estimate (4)](../radial/WALK.md). Its function $F_{\rm walk}(z)=h(t)/t$ with $t=(1-z)/2$ satisfies
$$
       F_{\rm walk}'(z)=\frac{-\ln(1-t)}{2t^2}\ge1,\qquad -1<z<1.
$$
Indeed $-\ln(1-t)-2t^2$ is zero at zero and has derivative $(1-2t)^2/(1-t)\ge0$. By continuity at $-1$ and the shared eigenvectors, replacing $B-\mathrm{Id}/n$ by $B$ increases the quadratic form on the unit level vector by at least $1/n$. More explicitly $B$ is the $(n-1)$-cube adjacency divided by $n$, with spectrum in $[-1+1/n,1-1/n]$. Apply the scalar inequality at each of its eigenvalues. Thus we may **subtract** $1/n$ from the upper bound $2L+8(1-L)(r+1)(n-r-1)/n^2$ for $A_r/I_r$. The extra cubic cost (6) of COMMON is unchanged.

The positive margin proved in [LARGE](LARGE.md) and by the [integer certificate](tilt_cert.py) for $n\ge161,r\ge1$ uses exactly the older coarser estimate. Therefore $nF_r\ge1>(6/5)L$ there. Also $F_0>0$ from those proofs, and $2(1-1/N)>6/5$. This proves (4) in that range.

For $4\le n\le160$ use the exact shell calculation of COMMON. The [comparison code](optimum.py) checks (4) in bits by directed bounds. For $4\le n\le15$ the upper bound on $\Delta_n/L$ uses the exact expression
$$
   4n-\frac{4(N-1)(2n-2)-(N-2)^2\log_2((N-2)^2/N^2)}{2N}
$$
with the displayed log rounded up. For the other dimensions use (3). As a cross-check the program continues through $1,023$, adding just $1.4$ bits to the scaled coarse margin when $r\ge1$ and $n>160$ since $1/L>1.4$. [The record](optimum.txt) gives strict integer comparisons on all 262,140 representatives in dimensions 4 through 1,023.

## 3. Small dimensions and the failed three-bit comparison

The initial version started (4) at $n=3$ and failed at $r=1$. Its integer comparison tested $1291415050715664/422212465065984$ against $220418216639324/70368744177664$ in scaled bits. The former is smaller. In fact the price is too large there. For this threshold the sample is equally likely to be one of the three singleton labels or the triple. Thus $v=1$, $I=3/2$ and $M=\tfrac94 h(1/3)+\tfrac45(\tfrac34\cdot\tfrac19+\tfrac14\cdot3)$. Even using just $R(1)\ge1$ the price per influence exceeds $c_3 L$, as checked by [rational enclosures](ball_checks.py). This is a failure of the sufficient price comparison, distinct from the earlier [edge and projection correction](../reconciliation/TRACE.md).

For $n=3$ a singleton costs $I_0=3/4$, and any other representative costs $3/2$. If there are at least two factors, or a single nonsingleton factor, then $T\ge3/2$. The alphabet bound $H_{\rm bits}\le3$ gives $H_{\rm bits}/T\le2<c_3$. For the last inequality the nonempty entropy alone is $7/4$ bits. For $n=2$ every factor has a singleton side and influence one, $c_2=2$, and $H_{\rm bits}\le2$ gives strict inequality for at least two factors. The one-factor cases give equality exactly as stated.

## 4. What this does and does not yield for unrestricted signs

For any sign one can minimize $T$ over full-dimensional ball presentations, since singleton balls suffice and duplicate cuts cancel. This alone cannot bound $T/I$ uniformly. Every such factor has each influence equal to its total influence divided by $n$. Hence $T\ge n\max_i\mu_i(f)$. For a dictator this forces $T\ge n$ and the list of $N/2$ singleton balls attains $n$.

Even identical small influences are insufficient. By (3) of COMMON and [SQUARE](SQUARE.md) one always has $T\ge\sqrt n\,v(f)/1.64$. On $2^k$ disjoint blocks of $k$ bits take the sign negative if at least one block is all ones. Each influence is $2^{1-k}(1-2^{-k})^{2^k-1}$ and $v(f)\to4e^{-1}(1-e^{-1})$. Thus $I\sim2k/e$, while $\sqrt n=\sqrt{k2^k}$. The comparison via $T$ can have unbounded loss even on this family. **No universal FEI bound follows.**
