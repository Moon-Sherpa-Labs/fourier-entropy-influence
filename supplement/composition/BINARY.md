# The sharp threshold for a weighted estimate on binary formulas

Use the [notation and tests](GATES.md) for a formula of Boolean signs with pairwise disjoint sibling inputs and fair leaves. For $1<s<2$ ask whether a fixed $z>0$ exists such that
$$
   F=\sum_{d>0}|\widehat f(S)|^s z^{d-1}\le V,\qquad
   G=\sum_{d>0}d|\widehat f(S)|^s z^{d-1}\le I
$$
for every such **binary** formula. The answer is yes exactly for
$$
                 s>s_0=\ln2/\ln((1+\sqrt5)/2) .
$$
Below and at this threshold even $G/I$ is unbounded for every fixed positive $z$. This is a threshold for fixed coefficient powers with exponential damping in degree. It does not describe the optimal constant for ordinary Fourier entropy.

## 1. An inequality on a triangle

Put $a=(\sqrt5-1)/2$, so $a+a^2=1$ and $s_0=\ln2/\ln(1/a)$. Define
$$
 \gamma=s_0/(1+2a),\qquad \beta=a\gamma,\qquad
 \alpha=\gamma+\beta,\qquad s_0=\alpha+\beta .
$$
We have $1<s_0<3/2$ because $1/a<2$ and $(1/a)^3=2/a+1>4$. Also $\alpha>1$. Indeed $(1+2a)/(1+a)=1+a^2$ and $(1+a^2)\ln(1/a)$ is the entropy in nats of $(a,a^2)$, strictly below $\ln2$.

On $0\le X,Y\le1$, $X+Y\ge1$ we have
$$
           X^\gamma(1-Y)^\beta+Y^\gamma(1-X)^\beta\le1.              \tag{1}
$$
On the sloping boundary this is $X^\alpha+Y^\alpha\le1$, and on $X=1$ or $Y=1$ it is immediate. Let $A,B$ be the two terms in order. At any interior maximum, setting the partial derivatives to zero gives
$$
  A/B=aX/(1-X)=(1-Y)/(aY).
$$
Hence $(1-X)(1-Y)/(XY)=a^2$. Along this curve parameterize $X=1/(1+ae^t)$ and $Y=1/(1+ae^{-t})$, with $t\ge0$ after exchanging $X,Y$ if needed. At $t=0$ the sum is $2a^{\gamma+2\beta}=1$ and its limit at infinity is one.

For completeness, along the curve the derivative of $A+B$ has sign opposite to that of $\ln(A/B)+t$. In fact the partial derivative in $X$ has the sign of $A/B-e^{-t}$ and that in $Y$ the opposite sign, with $X'<0<Y'$. Also
$$
 \ln(A/B)+t=(1-2\beta)t-(\gamma-\beta)
                     \ln\left(\frac{1+ae^t}{1+ae^{-t}}\right).
$$
The logarithm on the right vanishes at zero and has strictly increasing derivative for $t>0$. To see this, write it as $L(t)$ and note
$$
 L''(t)=\frac{ae^t}{(1+ae^t)^2}
                   -\frac{ae^{-t}}{(1+ae^{-t})^2}>0,
$$
since $e^u/(1+e^u)^2$ is even and decreasing for $u>0$, and $|\ln a+t|<|\ln a-t|$. Thus $L(t)/t$ strictly increases for $t>0$. Since $\gamma>\beta$, the sign of the derivative of $A+B$ can only change from negative to positive on this half-curve. No value exceeds the larger endpoint value. This rules out an interior maximum above one and proves (1).

## 2. Gate inequalities

For $s_0<s<2$ use the above $\alpha$ and
$$
                  z=(s-s_0)2^{s-2\alpha} .
$$
In particular $0<z<1$. Constant gates, single inputs and negations satisfy the tests directly, since nonconstant single-input gates are signed projections. Reversing signs of inputs or outputs preserves the tests after reversing the corresponding means. Of the remaining binary truth tables, a single exceptional point gives AND up to these reversals. Two exceptional points give either a projection or parity.

**AND.** Let $p,q$ be the probabilities of the two distinguished input values triggering the exceptional output. The output variance is $4pq(1-pq)$, singleton derivative magnitudes are $q,p$, mixed derivative magnitude $1/2$, and pivotal probabilities $q,p$. Put
$$
 X=\frac{1-p}{1-pq},\quad Y=\frac{1-q}{1-pq},\quad
 T=X+Y-1=\frac{(1-p)(1-q)}{1-pq}.
$$
We may take $0<p,q<1$ by substitution of deterministic inputs. In (4) of GATES, dividing by $V_g^\alpha$, the linear terms are
$$
 q^{s-\alpha}X^\alpha+p^{s-\alpha}Y^\alpha .
$$
At $s=s_0$ these are the terms of (1) since $qX=1-Y$ and $pY=1-X$. As $T\le1-\max(p,q)$, for larger $s$ their sum is at most $(1-T)^{s-s_0}\le1-(s-s_0)T$. The mixed term in this normalization is $z 2^{2\alpha-s} T^\alpha\le(s-s_0)T$. This proves the first test. For (5), the first direction needs
$$
                     q^s+z2^{-s}[4q(1-q)]^\alpha\le q.
$$
Indeed $q-q^s\ge (s-1)q(1-q)$ by concavity of $q^{s-1}$. The other term is at most $z2^{2-s}q(1-q)$, and $z2^{2-s}\le s-s_0<s-1$. The other direction is identical with $p$ in place of $q$.

**Parity.** For means $x,y$ put $p=x^2,q=y^2$ in the preceding $X,Y,T$. Then $V_g=1-pq$ and the normalized linear terms are $q^{s/2}X^\alpha+p^{s/2}Y^\alpha$. They are no larger than for AND since $s/2\ge s-\alpha$. The mixed term is $z T^\alpha$, also no larger. Powers with positive exponent at zero are zero. For the directional inequality, $q^{s/2}+z(1-q)^\alpha\le1$ since $z\le s-s_0\le s/2$. Both pivotal probabilities equal one. This completes both tests for all binary gates.

In particular $s=3/2$ gives $D=2$ in [GATES §5](GATES.md), so
$$
   \sum_{S\ne\emptyset}d p_S^{1-1/(2d)}
           \le (1+2/z^2) I,\qquad
   z=(3/2-s_0)2^{3/2-2\alpha}.
$$
Numerically the displayed multiplier is approximately $1268.045$. The formulas define the constants.

## 3. A counterexample at and below the threshold

Fix $1<s\le s_0$ and any $z>0$. Consider a complete binary NAND tree of height $h$ with independent inputs at its bottom. We will **implement** each bottom input using private fair bits. An idealized probability $a$ of the positive input would give the same probability after each step since $1-a^2=a$.

Take $L=3h+4$ independent fair bits for each bottom input and let it be positive if their binary integer is less than $\lfloor 2^L a\rfloor$. This can be implemented by a binary formula reading each of those bits at most once. At a leading zero of the threshold require a zero input bit and the comparison on the rest. At a leading one accept a zero input bit or the comparison of the rest. Terminate with a constant at the end. The probability $p_0$ is between $a-2^{-L}$ and $a$. Its leading bit has linear Fourier coefficient of magnitude $2(1-p_0)>1/2$, by conditioning on that bit. Thus $F_0,G_0\ge1/4$ and $I_0\le L$.

At each height $j$ write $p_j$ for the output probability, and $F_j,G_j,I_j$ for the corresponding quantities. The exact disjoint recurrences are
$$
 \begin{aligned}
 p_{j+1}&=1-p_j^2,\qquad I_{j+1}=2p_j I_j,\\
 F_{j+1}&=2p_j^s F_j+z2^{-s} F_j^2,\\
 G_{j+1}&=(2p_j^s+2z2^{-s}F_j)G_j .
 \end{aligned}
$$
As $|p_j-a|\le2^j 2^{-L}$ and $2a^s\ge1$, the factors $2p_j^s$ are at least $1-4\cdot2^{h-L}$ uniformly through height $h$. Put $c=z2^{-s}$. For sufficiently large $h$ the small error is at most $c/8$. Inductively $F_j\ge(1/4)(1+c/8)^j$ for $0\le j\le h$. Indeed $cF_j\ge c/4$. The product formula then gives
$$
          G_h\ge \tfrac14 (c/2)^h (1+c/8)^{h(h-1)/2},
                  \qquad I_h\le L 2^h .
$$
Their ratio tends to infinity. This verifies the obstruction with fair leaves, including at $s=s_0$. It addresses (2) of GATES at a fixed power. The degree-dependent moment (1) of GATES remains bounded on the same family.

## 4. A separate entropy estimate with a simpler choice

For $3/2<s<2$ take $\alpha=1$ and $z=(2s-3)2^{s-2}$. The normalized AND inequality in §2 follows from
$$
 \frac{1-pq-q^{s-1}(1-p)-p^{s-1}(1-q)}{(1-p)(1-q)}
     =\frac{1-p^{s-1}}{1-p}+\frac{1-q^{s-1}}{1-q}-1\ \ge 2s-3 .
$$
For parity use the same comparison. The directional inequalities follow as before since $2s-3\le s-1$ and $z\le s/2$. With $\delta=2-s$ this gives $-\ln z=-\ln(1-2\delta)+\delta\ln2$. Taking $\delta$ down to zero in the last paragraph of GATES gives
$$
 \sum_{S\ne\emptyset}p_S\ln(1/p_S)\le (4+2\ln2)(I-V),\qquad
 H_{\rm bits}(f)\le (2+4/\ln2) I .
$$
Here the remaining entropy is at most $V$ in nats. This constant is restricted to independent binary formulas. It is included to distinguish the ordinary entropy cost from the stronger fixed-parameter estimates.
