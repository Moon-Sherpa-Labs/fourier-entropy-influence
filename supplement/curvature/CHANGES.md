# A general comparison for changes to a sign

Use nats. Let $f,g$ be signs on the fair cube and $\epsilon=\Pr(f\ne g)>0$. Put $z=\widehat{(g-f)}/(2\sqrt\epsilon)$, a unit vector. Let $D=\{S:z_S\ne0\}$, $p^h_S=\widehat h(S)^2$, and $M=(p^f(D)+p^g(D))/2$. Define
$$
       c=\max_{u\ge0}u/\cosh u.
$$
It is attained at the unique positive root of $u\tanh u=1$, by differentiation. In particular $c<1$. Then
$$
 \left| H(g)-H(f)-\sum_{S\in D}(p^g_S-p^f_S)\ln(1/z_S^2)\right|
                  \le 8c\sqrt{\epsilon(M-2\epsilon/3)}.             \tag{1}
$$
The subtracted term is a signed difference in the cost of using the **same** probabilities on the labels that can change. If $z_S^2$ is constant over $D$ this term vanishes. This covers flipping a single vertex and changing a constant sign on an affine subspace to its negative. It also covers flipping any sign that agrees on that subspace with a signed character.

## 1. Proof

On $D$ set $a_S(t)=(1-t)\widehat f(S)+t\widehat g(S)$. The total squared norm there, integrated on $[0,1]$, is $A=M-2\epsilon/3$. This follows by subtracting $4t(1-t)\epsilon$ from the linear interpolation of the endpoint squared norms and integrating. Also $M\ge\epsilon$ by the parallelogram identity. Outside $D$ there is no change, so $\sum_{S\in D}(p^g_S-p^f_S)=0$.

For any $\lambda>0$ integrate the derivative of
$-\sum_{S\in D}a_S(t)^2\ln(a_S(t)^2/(\lambda^2 z_S^2))$.
The endpoint difference is the expression inside the absolute value of (1), independent of $\lambda$. The contribution from differentiating only the logarithm integrates to zero by the equal endpoint masses. The remainder is
$$
           -8\sqrt\epsilon\int_0^1\sum_{S\in D}
                       a_S(t) z_S\ln|a_S(t)/(\lambda z_S)|\,dt .
$$
The full derivative extends continuously through each zero. Use $2|x\ln|x||\le c(1+x^2)$, immediate on writing $|x|=e^u$, with zero by continuity. The absolute integral without its prefactor is bounded by $c(A+\lambda^2)/(2\lambda)$. Set $\lambda=\sqrt A$ to obtain (1). If $\epsilon=0$ the entropy change is zero without needing $z$.

## 2. A family showing the square root order is necessary

For a single vertex (1) gives $|H(g)-H(f)|\le8c/\sqrt N$ where $N=2^n$. We construct a family along which
$$
                 \sqrt N\,[H(g)-H(f)]\to \frac{15}{8}\ln 15 .      \tag{2}
$$
The vertex is constant in sign with all its neighbors before the change, so the added influence is exactly $2n/N$. The signs here need not be symmetric. For a symmetric obstruction see [INCREMENTS](INCREMENTS.md).

Take $m$ a positive multiple of four and $x,y\in\mathbb F_2^m$, with a selector $s\in\mathbb F_2^4$. Thus $N=16L^2$ with $L=2^m$. Identify each group of four bits with the field $\mathbb F_2[t]/(t^4+t+1)$. The polynomial has no binary root and is not divisible by the sole monic irreducible quadratic $t^2+t+1$ since the remainder is one. Let $P_s$ act on each group by multiplication by $s$. This is linear in $s$ and invertible for $s\ne0$. Use the ordinary binary coordinate dot product. Put
$$
 f(x,y,s)=\begin{cases}1&s=0,\\
               (-1)^{x\cdot P_s^{-1}y}&s\ne0 .
              \end{cases}
$$
Let $g$ flip only the origin. The stated condition on the neighbors holds since $f$ is positive whenever $x$ or $y$ vanishes.

At a data frequency $(u,v)$ the Fourier coefficient of the section at $s\ne0$ is $L^{-1}(-1)^{v\cdot P_su}$ by summing in $x$ first. This phase is a character of $s$. For each $(u,v)\ne(0,0)$ the data coefficient at $s=0$ is zero. Taking the selector transform gives one coefficient $15/(16L)$ and fifteen coefficients $-1/(16L)$ at that data frequency. At $(u,v)=(0,0)$ the same values each receive an additional $1/16$ from the constant section.

Apply the linearization [INCREMENTS (1)](INCREMENTS.md), whose proof only uses a sign positive at the origin. The sum of $A\ln|A|$ over the first group of frequencies is $(L^2-1)\cdot15\ln(15)/(16L)$ since the common logarithms cancel within each group of sixteen. The other sixteen terms are bounded. Multiplying by $8/\sqrt N$ proves (2), with remainder $O(n/\sqrt N)$. This determines the order of the worst change, without identifying the exact leading constant.

More generally (1) and Cauchy give an upper bound by $8c\sqrt{\epsilon M}+4\sqrt{\epsilon M}\operatorname{sd}_{z^2}(\ln(1/z^2))$ on $|H(g)-H(f)|$. Indeed $p^g-p^f=2\sqrt\epsilon\,z(\widehat f+\widehat g)$ and a constant may be subtracted from the price. The variance term can be large. Even when it vanishes, adding one cut at a time and paying a separate square root can greatly overcharge the total influence.
