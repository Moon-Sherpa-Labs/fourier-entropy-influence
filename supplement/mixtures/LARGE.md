# The single comparison in every dimension from 1,024 onward

We prove (8) in [COMMON](COMMON.md) using nats. Write $L=\ln2$, $n\ge1024$, $0\le r<n/2$, $x=1-2r/n$, $b=\binom nr$. The decimals below are rational bounds. [The scalar checks](large_checks.py) verify the numerical comparisons with integers or rational enclosures. The arguments controlling ranges of parameters are given here.

## 1. A uniform bound for the normalizing sum

Put $z=1-2d/n$ and $B_d=\binom nd (d/n)^d(1-d/n)^{n-d}$ for $d=1,\ldots,n$. Then
$$
 Z=\sum_{d=1}^n B_d\,e^{-.8d z^2},\qquad
 B_d\le1,\qquad B_d\le\frac{.4}{\sqrt{d(1-d/n)}}\quad(d<n).
$$
The first bound follows from the binomial theorem. To prove the second set $s_j=j!e^j/j^{j+1/2}$ for $j\ge1$. With $w=1/(2j+1)$,
$$
 0<\ln(s_j/s_{j+1})
      =\operatorname{atanh}(w)/w-1
      \le w^2/[3(1-w^2)]=1/[12j(j+1)] .
$$
Hence $s_j\ge e^{11/12}>5/2$ since $s_1=e$. Substitution gives $B_d=(s_n/(s_ds_{n-d}))/\sqrt{d(1-d/n)}$, and $s_n\le s_{n-d}$.

* For $1\le d\le n/64$, $B_d\le .404/\sqrt d$ and $.8z^2\ge.75$. The sum is at most $.404[.473+.708(.473)^2/(1-.473)]<.313$, using $e^{-.75}<.473$ and $1/\sqrt2<.708$.
* For $n/64<d<n/8$, $B_d\le .43$ and $.8z^2\ge.45$. Even starting at $d=16$ the geometric sum $.43e^{-7.2}/(1-e^{-.45})$ is below $.001$.
* For $n/8\le d\le3n/4$ with $|z|\le.15$, $B_d\le .81/\sqrt n$ and $.8d z^2=.4n(1-z)z^2\ge.34n z^2$. Summing the Gaussian along a grid of spacing $2/n$ costs at most one plus $n/2$ times its integral on the real line. Indeed for each height in $(0,1)$ its superlevel interval contains at most one plus the length divided by the spacing in grid points. Integrate over heights, valid for both parities. The result is at most
$$
        .81\left(\frac1{32}+\frac12\sqrt{\frac{\pi}{.34}}\right)<1.257.
$$
Here the Gaussian integral follows by squaring and using polar coordinates, and $\pi<22/7$ follows by integrating $x^4(1-x)^4/(1+x^2)>0$ on $(0,1)$.
* On the remainder of that third range $B_d\le1.21/\sqrt n$. For $z\in[-.5,-.15]\cup[.15,.75]$, $(1-z)z^2\ge .85(.15)^2$ by checking endpoints and the stationary point $2/3$, which is a local maximum. The contribution is at most $1.21\sqrt n e^{-.00765 n}<.016$.
* For $d>3n/4$, $\lvert z\rvert>1/2$ and $B_d\le1$, so $n e^{-.15 n}<.001$ suffices. Both this bound and the preceding one decrease in the stated dimension range.

The sum of the five bounds is $1.588<1.60$. Thus $Z_*\le1.60$ and $\ln Z_*<.48$. The estimate uses the cubic adjustment in COMMON. The untilted binomial sum is not uniformly bounded by this argument.

## 2. Threshold ingredients and the endpoint

Set $D(x)=L-h((1-x)/2)$ and
$$
           F=4L-M(f_r)/I_r-(v_r/I_r)(1+\ln Z_*-\ln v_r).
$$
From [SQUARE](SQUARE.md) and the threshold definition we have
$$
 \frac{v_r}{I_r}\le\min\left(\frac2{nx},\frac{1.64}{\sqrt n}\right),
 \qquad v_r\ge 2^{1-n}b,\qquad
                 -\ln v_r\le nD(x)+\ln(2\sqrt n).                \tag{1}
$$
Indeed the lower tail of the fair binomial has probability at most $1/2$. The binomial law with success probability $r/n$ has a mode at $r$ by consecutive ratios, with the case $r=0$ immediate. By variance at most $n/4$, at least $3/4$ lies within $\sqrt n$ of the mean, giving mass at least $1/(4\sqrt n)$ at the mode. This proves the last bound by substitution.

At $r=0$, use $v_0=4(1-2^{-n})/2^n$, $v_0/I_0\le2/n$ and (7) of COMMON. Then
$$
          nF/2\ge .1-1-\ln Z_*+2L+\ln(1-2^{-n})>.005 .
$$
Here $.693<L<.694$ and $-\ln(1-2^{-n})\le1/(2^n-1)<.001$. In particular $F>L/(10000n)$.

## 3. Outer range with at least one layer inside the cut

For $1\le r\le n/32$ use $-\ln v_r\le(n-1)L-\ln b$. The upper bound on $M(f_r)/I_r$ in COMMON is at most
$$
        2L+\left[8(1-L)(r+1)+.8(1+2r)\right]/n .
$$
Thus
$$
  (n-2r)F/2\ge\ln b-(4-2L+.8)r-4(1-L)-.4-1-\ln Z_*+L
              \ge\ln b-3.414 r-2.415 .
$$
Each factor $(n-r+i)/i$ for $1\le i\le r$ is at least $n/r$. For $i\le r/2$ it is at least $(31/16)n/r$. Since $\ln(31/16)>.66$,
$$
    \ln b-3.414r-2.415
           \ge r[\ln(n/r)-3.414]+.33(r-1)-2.415 .
$$
The last expression is concave in $r$ and exceeds one at both $1$ and $n/32$, using $\ln1024=10L$ and $\ln32=5L$. This proves (8) of COMMON in the outer range.

## 4. The rest of the cuts

For all these cuts (6) of COMMON gives
$$
 \frac{M(f_r)}{I_r}\le
   2L+2(1-L+.2)(1-x^2)+[8(1-L)+.8]/n .
$$
Use $(r+1)(n-r-1)\le r(n-r)+n$ and $r(n-r-1)\le r(n-r)$ here. For $0<x\le1.7/\sqrt n$ the original bound on the first moment cost $A_r/I_r$ is at most 2. The series $D(x)=\sum_{k\ge1} x^{2k}/[2k(2k-1)]$ gives $nD(x)\le nx^2/[2(1-x^2)]<1.46$. Therefore
$$
 F\ge4L-2-.4-.8/n-\frac{1.64}{\sqrt n}
                         (1+.48+1.46+\ln(2\sqrt n))>.007 .
$$
The subtracted terms decrease starting at $n=1024$.

For $1.7/\sqrt n\le x\le15/16$ set
$$
 G(x)=L-D(x)/x-(1-L+.2)(1-x^2).
$$
By (1),
$$
 \frac{nxF}{2}\ge nx G(x)-[1+.48+\ln(2\sqrt n)+1.628].
                                                                  \tag{2}
$$
Here $4(1-L)+.4\le1.628$, and $x\le1$. From the series for $D$, keep the first two terms and bound all later powers in $D(x)/x$ by $x^5$. The resulting polynomial factors to give
$$
 \begin{split}
 G(x)&\ge(1-x)\big[(2L-1.2)+(2L-1.7)x
                 +(L-.5)x^2+(L-7/12)x^3(1+x)\big]\\
     &\ge(1-x)[Q(x)+.109 x^3(1+x)],\\
 Q(x)&=.186-.314x+.193x^2>.058 .
 \end{split}
$$
The last inequality follows by completing the square. The following lower bounds for $nxG(x)$ follow by bounding the bracket and $x(1-x)$ separately on each interval.

| Range of $x$ | Lower bound |
|---|---|
| $[1.7/\sqrt n,1/8]$ | $1.7(15/16)(.146)\sqrt n$ |
| $[1/8,1/4]$ | $(7/64)(.107)n$ |
| $[1/4,3/4]$ | $(3/16)(.058)n$ |
| $[3/4,15/16]$ | $(15/256)(.138)n$ |

In the first row the minimum of $x(1-x)$ is at $1.7/\sqrt n$ and $1-1.7/\sqrt n\ge15/16$. In the last row use the increasing extra cubic term. Every lower bound exceeds $7.44$ at $n=1024$, where the bracket subtracted in (2) is below $7.28$. The bracket divided by $\sqrt n$ is decreasing, so the difference stays above $.16$. This finishes (8), with the endpoints covered. The finite proof and the exact multi-transition step appear in [COMMON](COMMON.md).
