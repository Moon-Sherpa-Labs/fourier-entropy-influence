# Replacing the logarithm by squared differences of an absolute value

Use the multilinear extension of a Boolean sign, and the random times $s_i=t_i+U_i$ of [ENVELOPE](ENVELOPE.md), with independent offsets of mean four and exponential distribution. Given these times set $Z_i=e^{s_i/2}D_i X_i$ with independent fair signs $X_i$ and independent masks $\Pr(D_i=1)=e^{-s_i}$. For any real function $u$ of the signs use the uniform half-difference energy
$$
      \mathcal E_i(u)=\tfrac14\mathbb E_X
                [u(X)-u(X^{\oplus i})]^2 .
$$
Here the flip changes $X_i$ and preserves the mask and offsets. Put
$$
         M_i(\boldsymbol t)=\mathbb E_{U,D}
                     \mathcal E_i\big(X\mapsto |f(Z)|\big).
$$
The argument of the energy here is a real-valued modulus. Its total is always at most $I$ pointwise in the time parameters after averaging, by $||x|-|y||\le |x-y|$ and orthogonality.

**Theorem.** Along every increasing path as in ENVELOPE,
$$
       \boxed{\qquad H-20I\ \le \sum_i\int M_i(\boldsymbol t)\,dt_i
                          \ \le H .\qquad}                         \tag{1}
$$
In fact $M_i\le V_i$ at every time vector, so the **total** loss on replacing the noisy information rates by the displayed energies on arbitrary disjoint portions of the path is at most $20I$. Thus it suffices to give each sign even one such path of uniformly bounded integrated energy per influence. This is an equivalent gap. There is no dimension-free estimate for the integral here.

## 1. Single-site computation

For $a,b$ real one has
$$
          (|a+b|-|a-b|)^2/4=\min(a^2,b^2).
$$
If $D_i=0$ the $i$th energy vanishes. Otherwise take $a=A_i(Z_{-i})$, $b=e^{s_i/2}B_i(Z_{-i})$ as in [INTEGRAL](INTEGRAL.md). With the other times and masks fixed write $r=e^{-t_i}A_i^2/B_i^2$. Averaging over the mask and offset at $i$ gives
$$
 B_i^2 m(r),\qquad m(r)=\tfrac14\int_0^1 w^{-3/4}\min(1,rw)\,dw
           =\begin{cases}
                r/5 &0\le r\le1,\\
                1-(4/5)r^{-1/4}&r\ge1 .
             \end{cases}
$$
Take the entire expression to be zero at $B_i=0$. In particular this formula is independent of the logarithmic kernel $\Phi$. The **unshifted** modulus energy vanishes at zero since $f$ is a sign. Its offset average at $t_i=0$ need not vanish. Along the common time path both have limit zero when $t\to\infty$, since the unshifted $i$th energy is at most $e^{-t_i}\mathbb E A_i^2=e^{-t_i}(1-\mu_i)$.

## 2. Two scalar comparisons

For the $J,F$ of ENVELOPE,
$$
             m\le J,\qquad F\le\tfrac15 m+\tfrac45 J.             \tag{2}
$$
At $0<r\le1$ use the bounds there,
$F/r\le14/25+(\ln(1/r))/5$ and $J/r\ge\ln2+(\ln(1/r))/2$. They give both inequalities. At $r\ge1$ put $x=r^{-1/4}\in(0,1]$. Then $1-J\le0.307 x^2$, proving the first inequality. Retain the upper endpoint in the integral in ENVELOPE (4) to obtain
$$
   1-F \ge x\left[\tfrac{11}{25}
                   -\tfrac{2\ln2-1}{3}(1-x^3)\right]
        \ge x(0.31+0.13x^3).
$$
This is at least $x(0.16+0.246x)$ since $0.15+0.13x^3-0.246x>0$ on $[0,1]$. Indeed the possible interior minimum occurs at $x=\sqrt{0.246/0.39}<0.8$ with value $0.15-0.164x>0$. The latter lower bound for $1-F$ dominates $(1-m)/5+4(1-J)/5$, proving (2). Both comparisons include zero by continuity.

## 3. Integration

Apply (2) inside the expectations of [ENVELOPE §2](ENVELOPE.md). The $J$ term, averaged with weight $B_i^2$, is at most $V_i$ by Jensen and by the monotonicity in the other times. Thus
$$
          M_i\le V_i,\qquad
       \partial_i G_*\le M_i/5+4V_i/5 .
$$
Integrate $0\le V_i-M_i\le5(V_i-\partial_iG_*)$ and apply the $4I$ total error there. This proves (1). In particular no sum of per-interval errors is needed.

## 4. A common-time version with one fewer random variable per direction

For the common path use $q=e^{-t}$ and sample the other coordinates with the same offsets. Define $N_i(t)=\mathbb E\min(B_i^2,qA_i^2)$ without an offset in the tested direction. Then
$$
               H-5I\le\int_0^\infty\sum_i N_i(t)\,dt\le H+2I.    \tag{3}
$$
The lower estimate follows directly by integrating the second inequality of ENVELOPE (3), since $J$ averages to at most $V_i$. For the upper estimate use concavity of the minimum to replace $A_i^2,B_i^2$ by their mask-conditional means $\alpha,\beta$. At any fixed other times this gives $\mathbb E_y\beta\min(1,\bar r)$, where $\bar r=q\alpha/\beta$. This is the minimum probability of error when predicting $S_i$ from the noisy output vector. Indeed if the bit itself is absent from the output, its value is certain. Otherwise the two unnormalized weights conditional on the other mask are $q\alpha$ and $\beta$. More information from the other outputs cannot increase the minimum probability of error, by using the coarser decision after simulation. We may therefore replace their times by $t$ as an upper bound.

For $r\ge0$,
$$
            \min(1,r)\le J(r)+2D(r)
$$
with $D(r)=rJ'(r)$. For $r\ge1$ this is in ENVELOPE. Below one it follows from $3\ln(1+1/r)-2/(1+r)\ge3\ln2-1>1$, by differentiation. The own-time negative derivative $-\partial_i V_i$ equals $\mathbb E_y \beta D(\bar r)$, and all other partial derivatives of $V_i$ are nonpositive. Hence the sum over $i$ of the upper bounds is at most $V(t)-2V'(t)$. These derivatives apply at positive finite times since the output probabilities there are smooth on their fixed support. Integrate using $0\le V\le I$ and $\int V=H$ to prove (3).
