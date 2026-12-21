# An unweighted endpoint estimate and its boundary error

This is a separate written calculation on a fair cube. Write $p_S=\widehat f(S)^2$, $d=|S|$ and $I=\sum d p_S$ for a sign. Use natural logarithms. We prove with an explicit absolute $C$
$$
  \boxed{\displaystyle \sum_{S\ne\emptyset}p_S^{1-1/(2d)}
                      \le C(1+\ln(\max(1,n))) I .}                 \tag{1}
$$
There is **no degree weight** on the left. In particular this does not yield FEI. The estimate [at the same power with a denominator](TAIL.md) is independent of dimension. The earlier [counterexample](../selection/ENDPOINT.md) with a factor $d$ in the numerator does not disprove the dimension-free version of (1). In §5 we show why one estimate used here loses a logarithm even for majority.

The main step controls, in one restriction, the error from **all** higher degrees by a constant times the contributions at degrees two through seven. The proof uses a conditional entropy estimate with two elements of a spectral label revealed, and a scalar estimate for the change in a fractional power. No pruning or dimension search is involved.

## 1. A conditional entropy estimate

Take any nonnegative masses $r_S$ supported on sets of size at least two. No normalization is required. Put
$$
 B(y)=(1+y)\ln(1+y)-y\ln y,\qquad B(0)=0 .
$$
Then $x B(y/x)$ is the unnormalized binary entropy of two weights $x,y$ for $x>0$. Use zero when $x=0$. For any probability $p$ positive wherever $r$ is positive put $\ell_S=\ln(1/p_S)$. We claim
$$
 \sum_{d\ge3} r_S\sum_{j\in S} B(r_{S-j}/r_S)
   \le \sum_{d\ge3} r_S[\ell_S+6(1+\ln d)]
                           +(\ln 2)\sum_{d=2} r_S .                \tag{2}
$$
Here $S-j$ deletes $j$, and sums indexed by a degree condition run over all sets satisfying it. In particular there is no $\ell_S$ cost at degree two.

For each unordered pair $A$ use weights on the sets containing it
$$
    m_{A,S}=r_S/c_d,\qquad c_2=1,\quad
    c_d=\binom{d-1}{2}\ (d\ge3).
$$
Fix $A$ and apply the entropy chain rule to the remaining membership bits under the normalized weights, skipping zero totals. The sum of their entropies conditional on **all** the other bits is at most the joint entropy, since conditioning reduces entropy. Multiply by the original total. Each removal $S\to S-j$ with $A\subseteq S-j$ contributes
$m_{A,S} B(m_{A,S-j}/m_{A,S})$. Since $c_d\ge c_{d-1}$ and $B$ is increasing, summing over the $c_d$ possible $A$ gives at least the contribution on the left of (2).

To bound the resulting joint entropies, first describe the degree using probabilities $1/[d(d-1)]$, which sum to one over $d\ge2$. By nonnegativity of relative entropy this costs at most $\ln(d(d-1))$ for each mass. The total at size two is exactly $\sum_{d=2}r_S$. At any $d\ge3$ the total is $d/(d-2)$ times $R_d=\sum_{|S|=d}r_S$. Given $d$, the random $S$ has law $r_S/R_d$, and $A$ is a uniform pair of elements in $S$. At size two the pair determines $S$.

At a fixed degree $d\ge3$ of positive mass let $H_d$ be the entropy of $S$. Order its elements uniformly. The first two entries have joint entropy at least $2(H_d+\ln d!)/d$, since by exchangeability and conditioning the successive conditional entropies are nonincreasing. Given those two ordered entries, the remaining order costs $\ln((d-2)!)$ beyond the entropy of the set, and the order of the pair gives no further information on the set. Thus
$$
 H(S\mid A,d)\le\frac{d-2}{d}(H_d+\ln d!)-\ln((d-2)!)
                   \le\frac{d-2}{d}H_d+2.
$$
For the final inequality use $\ln d!\ge d\ln d-d$ and $\ln(d(d-1))\le2\ln d$. Finally $R_d H_d\le\sum_{|S|=d}r_S\ell_S$ by relative entropy against $p$ normalized on that degree. Using $d/(d-2)\le3$ proves (2).

## 2. A scalar inequality uniform in the coefficient ratio

Let $k\ge2$, $d=k+1$, $t=1/(2k)$, and $a,b$ be the lower and upper Walsh coefficients of a pair $T,S=T+j$ of sizes $k,d$, with $b\ne0$. Write
$$
 u=a^2/b^2,\quad h=\ln(1/b^2)/d,\quad z=(b^2)^{1-1/(2d)},\quad
 \Delta=\tfrac12(|a+b|^{2-2t}+|a-b|^{2-2t})-|a|^{2-2t}.
$$
For any $y\ge (a^2)^{1-t}/z$ we have
$$
       \boxed{\displaystyle
          \Delta/z\ge 1+t[h-2-B(y)]-33 t^2 .}                      \tag{3}
$$
For $a=0$ the ratio on the left is $e^{th}$, so suppose $a\ne0$. By the [two-point norm inequality](../selection/SPLIT.md), the first term in $\Delta$ is at least $(a^2+(1-2t)b^2)^{1-t}$. With $W=a^2+b^2$ it follows using $(1-s)^{1-t}\ge1-s$ on $[0,1]$ that
$$
 \frac{\Delta}{b^2 W^{-t}}
     \ge 1-2t-u[(1+1/u)^t-1]\ge1-t(2+v)-t^2,\quad
              v=u\ln(1+1/u)\in[0,1].
$$
Indeed for $l=\ln(1+1/u)$ the Taylor remainder costs at most $t^2 u l^2 e^{tl}/2\le t^2$. Here $e^l-1\ge l e^{l/2}$ and $l e^{-l/4}\le4/e$. Since $t\le1/4$, the logarithm of this last lower bound is at least $-t(2+v)-32t^2$, by $-\ln(1-x)\le x+x^2/(2(1-x))$ with $x\le(13/4)t\le13/16$. Therefore
$$
       \Delta/z\ge \exp(t[h-2-B(u)]-32t^2)
$$
using $B(u)=\ln(1+u)+v$ and $b^2 W^{-t}/z=\exp(t[h-\ln(1+u)])$.

Set $x=\ln u-h$. Then $\ln y\ge h+(1-t)x$. When $x\le0$ we have $y\ge u$, and (3) follows from $e^w\ge1+w$. When $x>0$, the slope of $B(e^w)$ lies in $[0,1]$, so $B(u)-B(y)\le tx$. Also $V=t[B(u)+2-h]+32t^2\ge tx$ since $B(u)\ge\ln u$. The estimate
$$
       e^{-V}\ge1-V+\frac{V^2}{2(1+V)}
                 \ge 1-V+t V-t^2 \qquad(V\ge0)
$$
follows by integrating $1-e^{-s}\ge s/(1+s)$ from zero to $V$, and then bounding the fraction below by $V^2/4$ at $V\le1$ and $V/4$ otherwise. Thus the error $t^2 x$ in the tangent estimate is absorbed by $tV$. This proves (3) without a bound on the ratio of two nonzero probabilities.

## 3. Restriction drift

Write $z_S=p_S^{1-1/(2d)}$ for $d\ge1$ and $M_d=\sum_{|S|=d} z_S$. Set
$$
 A_1=\dots=A_7=1,\qquad
 A_d=A_{d-1}\left(1-\frac{17+3\ln d}{(d-1)^2}\right)
                           \quad(d\ge8),\qquad F=\sum_{d\ge1} A_d M_d .
$$
The subtracted factors are positive, decreasing and below $1/2$ starting at eight. Hence $1\ge A_d\ge A_*>0$, where one can take
$$
 A_*=\exp\left(-2\sum_{j=8}^\infty(17+3\ln j)/(j-1)^2\right).
$$
Convergence follows by the integral test and the bound uses $\ln(1-s)\ge-2s$ for $0\le s\le1/2$. For a numerical lower bound, the positive series in this exponent before multiplying by two is at most $\int_6^\infty(17+3\ln(2x))x^{-2}\,dx=(20+3\ln12)/6<5$, so $A_*\ge e^{-10}$.

Put $\mathcal L F=(n-1)F-\sum_j\mathbb E_j F(f_{j})$, where $f_j$ is the sign after a fair fixing of bit $j$. Pairing the coefficients, we obtain exactly
$$
  \mathcal L F=\sum_{d\ge2} (d-1)A_d M_d
              -\sum_{S:\,d\ge2} A_{d-1}\sum_{j\in S}\Delta_{S,j}.   \tag{4}
$$
Here $\Delta_{S,j}$ is as in §2 with $a=\widehat f(S-j), b=\widehat f(S)$, also defined at $d=2$ using exponent one. An absent upper coefficient gives zero change. Each lower label appears $n-|T|$ times before the increments, proving (4). At $d=2$ use only $\Delta=(|b|-|a|)_+\ge0$.

Apply (2) with $r_S=A_{d-1} z_S/[2(d-1)]$ for $d\ge2$. For $d\ge3$ we can take $y=r_{S-j}/r_S$ in (3), since $A_d$ is nonincreasing. There is no charge when $p_S=0$. The term $h$ sums over the $d$ choices of $j$ to exactly $\ell_S$. Thus (2) cancels that part of (3) and (4) gives
$$
 \mathcal L F\le (1+\tfrac12\ln2)M_2+
 \sum_{d\ge3} A_{d-1}M_d\left[
     (d-1)(A_d/A_{d-1}-1)+
      \frac{17+3\ln d}{d-1}\right].
$$
Indeed after extracting the difference of $A$'s, the terms are $-1+2td+33dt^2+6t(1+\ln d)$ for $t=1/[2(d-1)]$. Here $d/(d-1)\le3/2$. This proves
$$
         \boxed{\displaystyle \mathcal L F\le 2 M_2+
            \sum_{d=3}^7\frac{17+3\ln d}{d-1} M_d .}               \tag{5}
$$
## 4. A logarithmic bound

The [fixed-degree argument](../selection/ENDPOINT.md) gives $M_d\le L_d I$ with
$L_d=4+60[15^{8(d-1)}+2(d-1)3^{d-1}15^{4(d-1)}]^{1/5}$ for $d\ge2$. Let $K=2L_2+\sum_{d=3}^7 L_d(17+3\ln d)/(d-1)$. The sum of the $n$ expected child influences equals $(n-1)I$ by the flip convention. In dimension one $F=I$. Hence (5) and induction imply
$$
         F(f)\le \left(1+K\sum_{m=2}^n\frac1{m-1}\right)I(f).
$$
The zero-dimensional sign and all constants give zero. This proves (1) with $C=(1+K)/A_*$. The dimension loss comes **only** from the remaining small degrees in this argument.

More precisely, let $f^{(m)}$ retain a uniformly random $m$-set of coordinates after assigning the others independently and fairly. Iterating (4) gives for $n\ge1$
$$
     F(f)= I(f)+n\sum_{m=2}^n
                 \frac{\mathbb E\mathcal L F(f^{(m)})}{m(m-1)} .    \tag{6}
$$
This follows by dividing the identity at $m$ by $m(m-1)$, averaging, and telescoping. At dimension one $\mathbb E I(f^{(1)})=I(f)/n$.

## 5. Why summing only the positive upper bounds in (5) cannot finish the endpoint

Take odd $n$ and ordinary majority. There is an absolute $c>0$ such that, for all sufficiently large odd $n$,
$$
     n\sum_{m=2}^n\frac{\mathbb E M_2(f^{(m)})}{m(m-1)}
                      \ge c\, I(f)\ln n.                           \tag{7}
$$
This statement concerns the **upper bound used for the drift**, not the original endpoint sum at the root.

Here are elementary binomial estimates used in the proof. Write $Y_l$ for the sum of $l$ independent fair signs. For any fixed $A>0$, all sufficiently large $l$ and every integer $s$ of the correct parity with $|s|\le A\sqrt l$, there are positive constants depending only on $A$ with
$$
     c_A/\sqrt l\le\Pr(Y_l=s)\le C_A/\sqrt l.
$$
Indeed Chebyshev puts at least $3/4$ of the probability in $[-2\sqrt l,2\sqrt l]$, so the largest mass is at least a constant over $\sqrt l$. The largest mass occurs at zero or next to zero. For $s\ge0$ the ratio of successive masses at $s+2,s$ is $(l-s)/(l+s+2)$. At distances at most $(A+2)\sqrt l$ each ratio is at least $1-C'_A/\sqrt l$ for a fixed $C'_A$. A product of at most $(A+2)\sqrt l$ such factors stays bounded below by a positive constant for large $l$ by $\ln(1-x)\ge-2x$ for $0\le x\le1/2$. Summing over $\asymp\sqrt l$ indices in this range also gives the upper bound on the largest mass. Symmetry handles negative indices.

Now let $m$ be sufficiently large and $m\le n/4$. Conditional on the free set, the exterior sum $s=Y_{n-m}$ lies in $[\sqrt m,2\sqrt m]$ with probability at least $c_1\sqrt{m/n}$, by counting the admissible integers and applying the preceding estimates. On this event the signed derivative in any retained direction $i$ is exactly the indicator that the other $m-1$ signs sum to $-s$. This sum has the required parity since $n$ is odd. Its expectation $a$ is at least $c_2/\sqrt m$. The coefficient for $i,j$ is
$$
                   b=-sa/(m-1)
$$
because, conditional on that sum, the exchangeable remaining signs have mean $-s/(m-1)$. Thus $|b|\ge c_2/m$ and $M_2=\binom m2|b|^{3/2}\ge c_3\sqrt m$. Moreover $|b|\le a$, so the corresponding increments from size two to size one in (4) vanish. Averaging gives $\mathbb E M_2(f^{(m)})\ge c_4 m/\sqrt n$. Substitution gives a lower bound of order $\sqrt n\ln n$ on the left of (7), and $I(f)=n\Pr(Y_{n-1}=0)$ is of order $\sqrt n$. This proves (7).

For comparison the same majorities obey a dimension-independent unweighted estimate at the root directly. By Hölder at degree $d\ge2$,
$$
 M_d\le \binom nd^{1/(2d)} W_d^{1-1/(2d)}
       \le \sqrt{en/d}\,W_d^{3/4},\qquad W_d=\sum_{|S|=d}p_S.
$$
The last binomial estimate follows from $d!\ge(d/e)^d$. Summing by Hölder costs at most $\sqrt{en}(\sum W_d)^{3/4}(\sum_{d\ge2}d^{-2})^{1/4}$. The first degree costs at most $I$. This proves an absolute bound by $I$ on this family, and indeed whenever $I\ge c_0\sqrt n$ for a fixed $c_0>0$, with a constant depending on $c_0$.

Consequently the large sum in (7) is an actual loss in replacing the signed expression in (6) by its nonnegative upper bound. A proof by this route must keep additional cancellation or change the potential. Even a dimension-independent result in (1) by itself would still lack the degree weight needed in [the sufficient moment condition](../selection/SPLIT.md).
