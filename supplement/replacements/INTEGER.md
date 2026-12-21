# Substituting an integer table with a degree moment

Use nats. For integer-valued $G\ne0$, write $s_G=\|G\|_2$ under uniform inputs and $D_G$ for the degree under the normalized law $\widehat G(B)^2/s_G^2$. The table need not be bounded by one and need not have small maximum degree. For $k\ge1$ put
$$
       W_k(G)=\sum_B\binom{|B|}k\widehat G(B)^2
                      =s_G^2\mathbb E\binom{D_G}k .
$$
Normalization matters. The expectation alone could come from multiplying a small-coefficient polynomial by an arbitrarily large integer.

### An overlap estimate

Use integers $1\le k\le D$, a sign $f$ and any collection $\Gamma$ with $k\le |s|\le D$ and $p_f(s)\le e^{-L}$ on $\Gamma$. Suppose
$$
              c=\sum_{s\in\Gamma}
                   |\widehat f(s)\widehat G(s)|/s_G>0,\qquad u=\ln(1/c).
$$
Then for every integer $j\ge2$ and $a=1-1/j$,
$$
\boxed{\displaystyle
  a\,\frac{k}{D}\big(L-2u-\ln(D-k+1)\big)
    \le (1+a)\ln W_k(G)-2\ln s_G+
          2u+(D-k)\ln(2j-1)+ak\ln4.}                             \tag{1}
$$
This includes the absolute overlap inside a window with potentially very small signed correlation on the whole cube.

For clarity, sample $s$ with probabilities proportional to the terms in $c$ and then a uniform $k$-subset $T$ with resulting distribution $\nu$. The proof of [the previous correlation bound](../grouping/CORRELATION.md) gives
$$
 H(\nu)\ge(k/D)[L-2u-\ln(D-k+1)],\qquad
 \mathbb E_\nu\ln(1/r_T^*)\le H(\nu)+2u ,
$$
where $r_T^*$ is normalized mass of labels of $G$ containing $T$ of size at most $D$, and $r_T$ is the same without the cutoff. These steps use only relative entropy, Cauchy–Schwarz and the entropy of a uniformly ordered subset. In particular the relative entropy of the reweighted law on $s$ from the normalized law of $G$ is at most $2u$ by the second moment of their density ratio. A uniform $k$-subset map with erasure outside $[k,D]$ gives the second bound.

The full derivative $\mathbb E_{x_T}\chi_T G/s_G$ takes values on the grid $(2^k s_G)^{-1}\mathbb Z$, so its support fraction is at most $4^k s_G^2 r_T$. Taking the normalized degree-at-most-$D-k$ projection as a test, Cauchy–Schwarz and the even moment estimate of that same proof give
$$
        r_T^*\le (2j-1)^{D-k}(4^k s_G^2)^a r_T^{1+a}.
$$
Use $H(\nu)\le\ln(W_k(G)/s_G^2)+\mathbb E_\nu\ln(1/r_T)$ and rearrange to get (1). The full derivative is taken before any projection. At $s_G<1$ the logarithms are signed, and no unproved bound from below on $s_G$ has been used.

### A sufficient uniform estimate and its converse

Suppose there are finite $A\ge0,B\ge1$, $0<\rho\le1$, $0<\theta<1$ such that every nonconstant sign $F$ with $J=I(F)$ sufficiently large has an integer table $G\ne0$ on the same cube with
$$
       |\langle F,G\rangle|\ge\rho\,s_G,\qquad
       \ln s_G\le AJ,\qquad
       \|D_G\|_{\lfloor\theta J\rfloor}\le BJ .                  \tag{2}
$$
The lower threshold on $J$ can be taken above $1/\theta$. Then in nats
$$
        C\le 3\ln(e B/\theta)+\frac{2A}{\theta}
                      +\frac{2(1-\theta)}{\theta}\ln3+\ln4 .    \tag{3}
$$
Indeed take $F$ to be $m$ independent copies of any fixed nonconstant sign $f$ multiplied together. Then $J=mI(f)$. For $\varepsilon>0$ small enough that $1-\varepsilon>\theta$, let $\Gamma$ consist of degrees within $\varepsilon J$ of $J$ and surprises at least $L=m H(f)-\varepsilon J$. The law of large numbers on this fixed seed gives $p_F(\Gamma)=1-o(1)$. Thus $c\ge\rho-o(1)$ by Cauchy–Schwarz. Apply (1) with $D=\lfloor(1+\varepsilon)J\rfloor$, $k=\lfloor\theta J\rfloor$, $j=2$. Since $W_k\le s_G^2(e BJ/k)^k$, its log term combined with $-2\ln s_G$ costs at most $AJ+(3/2)k\ln(e BJ/k)$. Divide by $J$, let $m$ increase first, then send $\varepsilon$ to zero, to get (3). There is no uniform concentration hypothesis on the seed. For sufficiency it is enough to have (2) along arbitrarily many copies of each fixed seed with the same $A,B,\rho,\theta$.

Conversely if $C$ is finite, [integer coefficient rounding](../UNIVERSAL.md) gives a table with correlation at least $1/2$, degree at most $3J$ and norm at most $e^{3H(F)/2}$. Thus (2) holds for $A=3C/2$, $B=3$ and any fixed $\theta$ in $(0,1)$. This is an equivalence only. In particular (2) retains an unproved exponential bound on scaling.

### A replacement that passes the rare-block test

In the setting of [BLOCKS](BLOCKS.md) with no outside factor, set $d=\lceil 36e\lambda\rceil$ and
$$
                 G_d=\sum_{a=0}^d(-2)^a\binom Za .
$$
The binomial polynomial $\binom Za$ is the elementary symmetric function of the $m$ indicators and is zero for $a>m$. Hence $G_d$ is integer valued and has degree at most $rd$. It equals $(-1)^Z$ on $Z\le d$. On the remaining inputs its error in magnitude is at most $3^Z$ by the omitted binomial terms. Therefore
$$
 \|G_d-(-1)^Z\|_2^2
             \le\sum_{z>d}(9 e\lambda/z)^z\le4^{-d}/3 .
$$
Its norm approaches one as $\lambda\to\infty$, and the degree is $O(I)$ even though [BLOCKS (4)](BLOCKS.md) rules out a comparable degree moment for every correlated sign at growing orders there. The same argument works for any sign of these indicators by truncating its multilinear expansion to order $d$. Its coefficient at a set of size $a$ is an alternating sum of $2^a$ signs, so is integral with magnitude at most $2^a$. The resulting degree is bounded in terms of $r\lambda$. For a general sign of the indicators $r\lambda$ need not be bounded by a constant times its own influence.

More generally if an integer replacement for an independent outside sign $U$ is available, multiply it by $G_d$ for the additional parity of rare indicators. The new norm and normalized correlation multiply, and the new degree moment norm increases by at most $rd$ by independence and Minkowski. An additional change of $F$ on a fraction $\delta$ of inputs lowers absolute normalized correlation by at most $2\sqrt\delta$. Thus the modifications in [WINDOW](WINDOW.md) do not introduce a similar obstruction for (2) when the outside signs themselves have controlled replacements.
