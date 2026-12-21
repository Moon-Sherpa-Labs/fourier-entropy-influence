# Four bits per unit of influence for permutation-invariant signs

**Restricted computer-assisted result for review.** Let $f$ be a sign on a finite fair binary cube depending only on the Hamming weight. We obtain
$$
                        \boxed{ H_{\rm bits}(f)\le 4 I(f). }        \tag{1}
$$
The supremum in this class is four. The proof uses the [walk calculation](WALK.md), an [integer enclosure calculation](certify.py) on threshold indices up to dimension 1023, and explicit inequalities thereafter. No search over potential maximizers or minority-set pruning is used. This is neither a bound for all Boolean signs nor a statement about transitive signs in general. There is no claim of priority.

In the proof use **nats**, with $L=\ln2$. It suffices to bound entropy by $4L I$. A constant has both sides zero, including the case $n=0$. For sharpness a sign negative on a single point of weight zero has $I=2n/2^n$, nonempty probabilities $4/4^n$, and nonempty entropy in bits $4(2^n-1)(2n-2)/4^n$. The ratio of that term to $I$ tends to four. The calculation uses [the standard boundary convention](../reconciliation/TRACE.md).

See [the exact multi-transition identity](TRANSITIONS.md) for the Fourier cross terms, two cancellation terms and conditional relative entropy. The proof does not assume subadditivity of threshold entropies.

## 1. Two entropy upper estimates

Use $M,V,\mathcal R,f_r,I_r,m_r$ of WALK and abbreviate $v=V(f)$, $v_r=V(f_r)$. On the nonempty labels use either uniform prices $nL$ or the distribution proportional to $\exp(-n h(d/n))$, with $d$ the degree. The normalizing sum in the latter case is
$$
     Z_n=\sum_{d=1}^n\binom nd (d/n)^d(1-d/n)^{n-d}\le n ,
$$
since each term is a binomial probability. Use $0^0=1$ here. The chain rule, nonnegativity of relative entropy for the conditional law off the empty set and $h(v)\le v(1-\ln v)$ give
$$
 \begin{split}
 H_{\rm nat}(f)&\le U(v):=v(1+nL-\ln v),\\
 H_{\rm nat}(f)&\le M(f)+R(v),\qquad R(v)=v(1+\ln Z_n-\ln v).
 \end{split}                                                       \tag{2}
$$
The prices $nL$ dominate the uniform nonempty price $\ln(2^n-1)$. Relative entropy nonnegativity also follows directly by $\ln t\le t-1$. Set the right sides to zero at zero variance. Both scalar functions are increasing on $[0,1]$ and their ratios to the argument are decreasing there, since $Z_n\ge1$. For $v\le\sum v_r$ this implies $U(v)\le\sum U(v_r)$ and the analogous result for $R$, even when the sum of the $v_r$ exceeds one. To see this first decrease each $v_r$ proportionally to make the sum equal $v$, then apply the decreasing-ratio property. Thus (2) gives the separate upper bounds
$$
     \sum_{r\in\mathcal R} U(v_r),\qquad
     \sum_{r\in\mathcal R} [M(f_r)+R(v_r)] .                       \tag{3}
$$
The minimum of these **two sums** is valid. Moving the minimum inside the sum would require another proof.

## 2. A sufficient test on transitions

By reflection use representatives $0\le r\le\lfloor(n-1)/2\rfloor$. Every representative occurs at most twice, and
$$
   p_r=2^{-n}\sum_{j\le r}\binom nj,\quad v_r=4p_r(1-p_r),\quad
   I_r=2(n-r)\binom nr/2^n.
$$
Let $a_r$ be a lower bound for $4L I_r-U(v_r)$ and $b_r$ a lower bound for $4L I_r-M(f_r)-R(v_r)$. Suppose there is an index $t$ with
$$
     a_r\ge0\ \ (r<t),\qquad
     b_r\ge 2\sum_{j<t}(-b_j)_+\ \ (r\ge t).                      \tag{4}
$$
If all reflected transitions of $f$ have $r<t$, the first bound in (3) suffices. Otherwise a single transition with $r\ge t$ covers every possible negative contribution from smaller indices, and any further ones have nonnegative margins. Use the second bound in (3). This proves (1) by $I=\sum I_r$. Either range of (4) may be empty.

## 3. Finite certificate for $1\le n\le1023$

The [program](certify.py) computes lower margins for (4) with integer arithmetic, in units $1/(4^n 2^{60})$. For $n\le80$ it uses $Z_n$ as the stated rational sum and computes $M(f_r)$ using the weights
$$
  4^n\Pr_{f_r}(|S|=d)
     =4\binom nd\left(\sum_j(-1)^j\binom{d-1}{j}
                                      \binom{n-d}{r-j}\right)^2
            \quad(1\le d\le n).
$$
This follows by choosing one occupied direction and summing the character on the derivative shell of weight $r$ on $n-1$ inputs. Out-of-range binomial coefficients vanish. The program checks that these weights sum to $4^n v_r$ and the degree-weighted sum equals $4^n I_r$. For larger dimensions in this finite check it instead uses $Z_n\le n$ and (5) of WALK. All indices in the reflected range are checked.

For positive integers the log bounds reduce the argument to $[1,2]$ by a power of two. For $u$ in this interval set $z=(u-1)/(u+1)\le1/3$. Evaluate $2\sum_{j=0}^{17}z^{2j+1}/(2j+1)$ with lower and upper integer rounding after each operation at scale $2^{60}$. The missing positive tail is at most $9z^{37}/(4\cdot37)$. For the larger range, a mantissa used in the bound for $-\ln v_r$ is first enclosed by neighboring multiples of $2^{-15}$. Lower bounds are used on positive terms of a margin and upper bounds on subtracted costs. In particular the coarse price is bounded above by $2L_{\rm hi}+2(1-L_{\rm lo})t_r$ with $t_r$ from WALK.

The [record](certificate.txt) covers 262,144 pairs $(n,r)$. The [ledger](switches.csv) gives the chosen switch index in every dimension, the ranges uncertified by the two individual estimates and a rounded-down display of the remaining margin in the second test after scaling by $2^n$. A dash indicates an empty range. The acceptance test uses full integers before display rounding. The finite portion is a reproducible computation, without independent formal verification. [Separate checks](checks.txt) compare the formulas to direct character sums on small cubes. The remaining argument covers **every** $n\ge1024$.

## 4. Large dimensions, elementary estimates

Fix $n\ge1024$. Use $t=3$ in (4), $Z_n\le n$ and $M(f_r)\le m_r I_r$ from WALK. Write $x=1-2r/n>0$, $p=r/n$ and
$$
 D(x)=L-h(p),\quad
 F_r=4L-m_r-\frac{v_r}{I_r}(1+\ln n-\ln v_r),\quad b_r=I_r F_r .
$$
Here $D(x)$ measures a binomial large-deviation cost. The estimates we need are
$$
 \begin{split}
 &v_r\ge 2^{1-n}\binom nr,\qquad
 \frac{v_r}{I_r}\le\min\left(\frac{2}{nx},\frac{1.64}{\sqrt n}\right),\\
 &-\ln v_r\le nD(x)+\ln(2\sqrt n).
 \end{split}                                                       \tag{5}
$$
For the first inequality use $p_r\le1/2$. The identity $\sum_{j=0}^r(n-2j)\binom nj=(n-r)\binom nr$ gives $I_r\ge2nx p_r$. Here $v_r\le4p_r$, so the first ratio estimate is $4p_r/(2nx p_r)=2/(nx)$. For the second bound on the ratio, let $K\sim{\rm Bin}(n,1/2)$, $b$ its largest point probability, and let $\Delta$ be the difference of the conditional means of $2K-n$ above and below the cut between $r$ and $r+1$. Indeed $\mathbb E[(2K-n)\mathbf1_{K>r}]=I_r/2$, by the displayed binomial identity and centering. Hence
$$
 \Delta=\frac{I_r}{2(1-p_r)}+\frac{I_r}{2p_r}
       =\frac{I_r}{2p_r(1-p_r)}=\frac{2I_r}{v_r}.
$$
The separating midpoint in the variable $2K-n$ is $2r+1-n$. Measured from the midpoint, possible distances on either side are $1,3,5,\ldots$. On a side of mass $s$, the unnormalized distance sum is at least $s^2/b$. Indeed fill the nearest sites first up to mass $b$ each. For $s/b=j+\tau$ with $0\le\tau<1$ the resulting sum is $b(j^2+(2j+1)\tau)\ge s^2/b$. Thus $\Delta\ge1/b$ and $v_r/I_r\le2b$. For even $n$ the central probability is at most $(1+3n/2)^{-1/2}$ by induction from zero using the ratio $(n+1)/(n+2)$ at $n+2$. The squared induction comparison reduces to $(n+2)^2(3n+2)-(n+1)^2(3n+8)=n\ge0$. For odd $n$ use the identical central probability at $n+1$. This gives $2b<1.64/\sqrt n$.

The binomial law with parameter $p=r/n$ has a mode at $r$ by the consecutive probability ratio, including the point mass at $r=0$. At least $3/4$ of its probability lies within $\sqrt n$ of the mean by the variance bound $n/4$. Therefore its largest probability is at least $1/(4\sqrt n)$, using at most $2\sqrt n+1$ integer sites. Substitution into the first bound in (5) proves the last one.

## 5. Positive margins for $r\ge3$

We show $F_r\ge 2/n$ throughout this range. Decimal constants below are rational bounds. Logarithmic comparisons follow from $0.693<L<0.6932$ and the [integer checks](certify.py) for the other constants.

**Outer range, $3\le r\le n/32$.** Use $-\ln v_r\le(n-1)L-\ln\binom nr$ from the first part of (5). By (5) and $m_r\le 2L+8(1-L)(r+1)/n$,
$$
 \begin{split}
 (n-2r)F_r/2
 &\ge \ln\binom nr -(4-2L)r-4(1-L)-1-\ln(n/2)\\
 &\ge r(\ln(n/r)-2.614)-1.536-\ln n .
 \end{split}
$$
The binomial bound follows by multiplying $(n-j)/(r-j)\ge n/r$. The last expression is concave in $r$. At $r=3$ it is greater than one already at $n=1024$ using $\ln(1024/3)>5.83$, and increases thereafter. At $r=n/32$ it also exceeds one there and increases, since $\ln32>3.465$. This proves the assertion in this range.

**Intermediate range, $2/\sqrt n\le x\le15/16$.** Put
$$
          G(x)=L-D(x)/x-(1-L)(1-x^2).
$$
The expansion $D(x)=\sum_{j\ge1} x^{2j}/[2j(2j-1)]$ gives $(D(x)/x)'\ge1/2+x^2/4>2(1-L)x$ on this interval. Thus $G$ is decreasing. The bounds $G(1/4)>0.270$, $G(1/2)>0.200$ and $G(15/16)>0.064$ follow by substitution, with integer enclosures in the certificate. By $t_r\le1-x^2+4/n$ and (5),
$$
             F_r\ge 2\left(G(x)-\frac{1+2\ln n}{nx}\right)
                                 -\frac{8(1-L)}n .                 \tag{6}
$$
Here $1+\ln n+\ln(2\sqrt n)\le1+2\ln n$. In the three subintervals cut at $1/4,1/2$, the fractional term is respectively at most $0.233,0.059,0.030$. Use the left endpoint in each case and $n=1024$, since both $(1+2\ln n)/\sqrt n$ and $(1+2\ln n)/n$ decrease here. Equation (6) gives the required margin.

**Central range, $0<x\le2/\sqrt n$.** The same series gives $nD(x)\le nx^2/[2(1-x^2)]<2.01$. Now $m_r\le2$ and (5) give
$$
           F_r\ge 4L-2-\frac{1.64}{\sqrt n}
                                (3.01+L+1.5\ln n)>2/n.
$$
The subtracted term decreases from less than $0.724$ at $n=1024$. The three ranges cover all $r\ge3$.

## 6. The three outermost transitions

For $r\le2$ the binomial tail $p_r\le(1+n+n^2/2)2^{-n}<1/4$ gives $v_r\ge3\binom nr2^{-n}$. With $v_r/I_r\le2/(n-2r)$ the first test in (4) follows from
$$
                  1-\ln3-\ln\binom nr+4Lr\le0 .
$$
Use $\ln3>1$ and $\binom nr\ge 2^{4r}$ for $r=0,1,2$ here. For the second test, $-\ln v_r\le nL$ and $m_r\le 2L+24(1-L)/n$ imply
$$
              F_r\ge-\frac{24(1-L)}n
                     -\frac{2(1+\ln n+4L)}{n-4}>-1/10 .
$$
Both terms subtracted in this last display decrease. In the central range above $m_r\le2$ follows from $4(r+1)(n-r-1)\le n^2$. Since $I_r$ is proportional to $\binom{n-1}r$, the worst total negative margin divided by $I_2$ is at most $(2/10)(I_0+I_1+I_2)/I_2\le 0.4$. A single index $r\ge3$ supplies at least $(2/n)I_3/I_2=2(n-3)/(3n)>0.6$ in the same units. This proves (4) and finishes the large-dimensional part of (1).
