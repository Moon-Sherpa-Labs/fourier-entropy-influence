# One common comparison for every transition of a symmetric sign

**Restricted result for review.** If $f$ on the uniform binary cube depends only on Hamming weight, then for $n\ge1$,
$$
 \boxed{\qquad H_{\rm bits}(f)\le
       \left(4-\frac{1}{10000n}\right) I(f).\qquad}               \tag{1}
$$
The coefficient of $1/n$ is deliberately conservative. This proof has **one** comparison function for all dimensions and all transitions. It supplements the [earlier proof using two bounds](../radial/SYMMETRIC.md). It uses a new [integer certificate](tilt_cert.py) through dimension 1,023 and [analytic estimates](LARGE.md) for all larger dimensions. The one-point examples in the earlier proof show that four is still the limiting supremum in this class. Nothing here assumes that the individual threshold entropies add.

## 1. An additive bound with an exact remainder

Use **nats** in the proof, $L=\ln2$, $h$ the binary entropy, $p_S=\widehat f(S)^2$ for expectation-normalized Walsh coefficients, $v=1-p_\emptyset$, $I=\sum |S|p_S$. For degree $d$, define
$$
 z_d=1-2d/n,\quad W_d= n h(d/n)+\tfrac45 d z_d^2,\quad
 M(f)=\sum_S p_S W_{|S|},\quad
 Z=\sum_{S\ne\emptyset}\exp(-W_{|S|}),\quad Z_*=\max(1,Z).
$$
In particular $W_0=0$. Put $R(v)=v(1+\ln Z_*-\ln v)$ with $R(0)=0$. On nonempty labels use the probability law $q_S=\exp(-W_{|S|})/Z$. Write $p^+$ for the conditional law there. The entropy chain rule gives
$$
 H_{\rm nat}(f)=M(f)+R(v)-E(f),\quad
 E(f)=v\,{\rm KL}(p^+\Vert q)+v\ln(Z_*/Z)+v+(1-v)\ln(1-v)\ge0.    \tag{2}
$$
Use zero for a term of zero mass. The last two summands together are nonnegative by differentiation. This identity is valid for any sign.

Now assume $f(x)=g(|x|)$ and let $\mathcal R$ be the cuts $r$ with $g(r)\ne g(r+1)$. Use the threshold $f_r=1-2\mathbf1_{\{|x|\le r\}}$, and write $v_r,I_r$ for its variance and influence. The [amplitude formula](../radial/TRANSITIONS.md) reads, for $S\ne\emptyset$,
$$
 \widehat f(S)=\sum_{r\in\mathcal R}
                    \tfrac{g(r+1)-g(r)}2\,\widehat f_r(S).
$$
In particular the terms need to be squared **together**. For a stationary walk flipping one uniform bit at each step, let $N_j$ count the transitions between the weights of its initial and $j$th vertices. Count only cuts separating the endpoints. Let $N_*$ denote this count on two independent uniform vertices. Then
$$
     v=\sum_r v_r-4\mathbb E\lfloor N_*/2\rfloor,\qquad
     I=\sum_r I_r.                                                 \tag{3}
$$
Indeed endpoint disagreement equals $N-2\lfloor N/2\rfloor$. On a single edge $N\le1$. Each changing undirected edge contributes twice to the ordered count, and an internal edge contributes zero.

Here is the reason for the additional cubic in the price. For $|z|\le1$,
$$
 h((1-z)/2)+\tfrac25(z^2-z^3)
       =\sum_{j\ge1}a_j(1-z^j),\qquad
 a_2=\tfrac1{10},\quad a_3=\tfrac25,\quad
 a_{2k}=\frac1{2k(2k-1)}\ (k\ge2)
$$
with all remaining coefficients zero. This follows by integrating the power series for $\operatorname{atanh}$, including the endpoints by absolute convergence. All weights are nonnegative. The one-step eigenvalue on a Walsh character is $z_d$. Consequently
$$
 M(f)=2n\sum_j a_j\Pr[f(X_0)\ne f(X_j)]
       =\sum_r M(f_r)-C,\qquad
 C=4n\sum_j a_j\mathbb E\lfloor N_j/2\rfloor\ge0.                \tag{4}
$$
Both the two-step and the three-step cancellations enter. The remaining sums over transitions are over $\mathcal R$.

The scalar $R$ is nondecreasing on $[0,1]$ since $Z_*\ge1$, and $R(v)/v$ is nonincreasing. By (3) we may shrink the $v_r$ proportionally until their sum is $v$ and then compare the ratios to $R(v)/v$. Hence $C_R=\sum_r R(v_r)-R(v)\ge0$, even if $\sum_r v_r>1$. At zero variance the assertion is direct. Combining (2)–(4) gives the exact reduction
$$
 \boxed{\quad H_{\rm nat}(f)=
          \sum_{r\in\mathcal R}\big[M(f_r)+R(v_r)\big]
                       -C-C_R-E(f).\quad}                        \tag{5}
$$
Thus an upper bound by the sum of the indicated costs is valid. For example, at $n=2$ the profile $(+,-,+)$ has only the full label with positive probability. Its two threshold laws sum to $1/2$ at that label and to $1/2$ at each singleton. Both reinforcement and cancellation occur. In (4) only the even lengths can have both cuts between endpoints for this example. At $n=3$ the profile $(+,-,+,+)$ has positive three-step cancellation since weight zero can reach weight three. Constants have all terms zero. For $n=0$ the only signs are constant, with $H=I=0$.

## 2. What has to be checked on a single threshold

By reflection assume $0\le r<n/2$ and use $N,u,v_{\rm high}=N-u,W$ as in [SQUARE](SQUARE.md), writing $W=(n-r)\binom nr$ without a subscript for the count of crossing edges. Then
$$
       v_r=4u v_{\rm high}/N^2,\qquad I_r=2W/N .
$$
With $A_r=\sum_S p_S^{(r)} n h(|S|/n)$, the [level walk proof](../radial/WALK.md) gives
$$
       A_r/I_r\le2L+8(1-L)(r+1)(n-r-1)/n^2 .
$$
The additional cost has an exact value.
$$
  \frac{M(f_r)-A_r}{I_r}
             =\frac45\frac{n+2r(n-r-1)}{n^2}.                    \tag{6}
$$
To see this, sampling a label with weight $|S|p_S^{(r)}/I_r$ is equivalent to choosing a uniform distinguished direction, then adjoining it to the normalized spectral sample of the indicator of level $r$ on the other $n-1$ positions. This follows by taking the signed half-difference in that direction, which equals the level indicator up to sign. On that cube let $T$ be the unnormalized adjacency operator, with eigenvalues $n-1-2d'$. The squared multiplier $n^2 z_{1+d'}^2$ is the eigenvalue of $(T-\mathrm{Id})^2$. Starting at weight $r$, no single step returns to the level, and $(n-1)+2r(n-1-r)$ ordered two-step paths do. This gives (6), also at $n=1$.

At $r=0$ the nonempty squared probabilities are $4/N^2$. Since the price at zero is zero, $A_0/I_0=2\mathbb E h(K/n)$ for $K\sim\operatorname{Bin}(n,1/2)$. The first nonconstant term of the entropy series yields $A_0/I_0\le2L-1/n$, hence
$$
                       M(f_0)/I_0\le2L-1/(5n).                   \tag{7}
$$
The [large-dimension proof](LARGE.md) shows that
$$
        4L-\frac{M(f_r)+R(v_r)}{I_r}\ge \frac{L}{10000n}         \tag{8}
$$
for every $n\ge1024$. The next section covers all earlier dimensions. Summing (8) in (5) with (3) proves (1).

## 3. Integer certificate, dimensions 1 through 1,023

The [checker](tilt_cert.py) uses the [directed binary logarithm](../capped/RADIAL.md) from the earlier alternative certificate. Its scale is $S=2^{42}$ and $c_{\rm hi}\ge S/L$. The normalized sum is computed in the form
$$
 Z=\sum_{d=1}^n \binom nd \frac{d^d(n-d)^{n-d}}{n^n}
                   \exp\!\left(-\frac{4d(n-2d)^2}{5n^2}\right),
$$
where $0^0=1$. For $x\ge0$, $\exp(-x)\le(1+x/2^{23})^{-2^{23}}$ by $\ln(1+u)\le u$. Round the initial reciprocal up at scale $2^{74}$ and square 23 times rounding up at every step. The other factors are exact rationals. Round the whole sum up, take the maximum with one, and upper-bound its scaled binary logarithm.

For $n\le160$ the exact unnormalized shell masses are
$$
    4\binom nd\left([t^r]\,(1-t)^{d-1}(1+t)^{n-d}\right)^2 .
$$
This follows by summing the characters over weights up to $r$ via multiplication by $1/(1-t)$. The [recurrence and its derivation](../capped/RADIAL.md) apply unchanged. The checker verifies the total nonempty mass, degree sum and the moment in (6). It then upper-bounds the scaled price $S W_d/L$ by a directed binary log of $n^n/[d^d(n-d)^{n-d}]$ plus the upward-rounded rational term using $c_{\rm hi}$. For $161\le n\le1023$ the upper bounds in §2 suffice. In (7) use $1/L\ge1$ for the **subtracted** term.

Finally the checker subtracts upper bounds for the two costs in (8) from $4 I_r$ in bits. The scaled log of $v_r$ is rounded down. All tests take place after clearing $N^2$ and multiplying by $S$. The [record](tilted.txt) gives a lower margin exceeding $1/10000$ bits per influence in both ranges, stronger than needed in (8). The minimum is located by cross multiplication before downward rounding for display. These 262,144 strict comparisons certify inequalities on reflected thresholds. The mathematical step covering all profiles is (5). The small direct tests and the separate numerical reconstruction serve as checks on the implementation.
