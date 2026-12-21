# Even optimally rounded integer filters can lose the entropy

This extends the obstruction for [unrounded filters](../channels/FILTERS.md). All logarithms are natural. Rounding Fourier coefficients separately can remove an arbitrarily large charge in [integer interpolation](INTERPOLATION.md). The following example treats **all** translation filters guaranteed to give a lattice value on every sign assignment, with arbitrary nonzero response at their target and optimal individual subtraction of lattice multiples elsewhere.

## 1. The bound being tested

Rescale the lattice to $\mathbb Z$. Take real weights $m_y$ such that $\sum_y m_y\epsilon_y\in\mathbb Z$ for every choice of signs $\epsilon_y$. This is equivalent to $2m_y\in\mathbb Z$ for all $y$ and $\sum_y m_y\in\mathbb Z$, by changing one sign at a time. Define the integer responses
$$
             b_t=\sum_y m_y(-1)^{t\cdot y}.
$$
For a sign with Walsh coefficients $a_t$ and a target $s$ of positive probability $p_s=a_s^2$, suppose $K=|b_s|\ge1$. With $\|u\|_\mathbb Z$ the distance to a nearest integer let
$$
   A_b(s)=Kp_s+\frac1K\sum_{t\ne s}\|a_t b_t\|_\mathbb Z^2,
   \qquad B(s)=\sup_b \ln(1/A_b(s)).
$$
Then $0\le B(s)\le\ln(1/|a_s|)$. The unshifted point filter gives $A_b(s)\le1$. In general $\sum_y m_y f(x+y)$ is an integer table of coefficients $a_tb_t$. Subtract a nearest integer from each coefficient except that at $s$, retaining an integer table $g$. The elementary bound
$K|a_s|\le\mathbb E|g|\le\mathbb E g^2=K A_b(s)$ proves the assertion. In particular every individual polynomial test of INTERPOLATION is allowed by dividing its multiplier by $\Delta$. The class here permits any target response $K$, with no requirement to interpolate a family or have bounded degree.

**Theorem.** For every nonconstant sign $f$ there is a sequence of signs with $H/I\to H(f)/I(f)$ and
$$
                        \mathbb E B(S)/I\longrightarrow0.           \tag{1}
$$
Thus for any fixed $\gamma>0$ the suprema of $(H-\gamma\mathbb E B(S))/I$ and of $H/I$ over nonconstant signs are equal, including when infinite. This rules out a fixed proportional recovery of entropy from this statistic on all signs of high ratio, should the ratios be unbounded. It does not address a strategy restricted to exact maximizers, or joint conditions beyond these individual bounds.

## 2. An affine slice lemma

Use label coordinates $(u,v)$ of dimensions $h,d$, with $d\ge1$. Let $s=(u_0,0)$. For any integer $M\ge d$, every filter as above with $K\le2^{d-2}$ satisfies
$$
             \frac1{2^{h+d}}\sum_{u,\ v\ne0}
                   \operatorname{dist}(b_{(u,v)},2^M\mathbb Z)^2
                   \ \ge\ K/4 .                                   \tag{2}
$$
Take a uniform binary linear map $T:\mathbb F_2^d\to\mathbb F_2^h$ and restrict $b$ to the affine slice $(u_0+Tv,v)$. In the ordinary expectation-normalized Walsh basis of $v$, every coefficient of this restriction is a half-integer. Indeed each term $m_y$ times a character restricts to a signed $m_y$ times one character. Reduce each value on the slice to a nearest signed remainder modulo $2^M$, obtaining $r(v)$. Each modification changes a coefficient by a multiple of $2^{M-d}$, preserving the half-integer property. At zero $|r(0)|=K$. By Parseval and the half-integer property,
$$
         2^{-d}\sum_v r(v)^2=\sum_z\widehat r(z)^2
                  \ge\tfrac12\sum_z|\widehat r(z)|\ge K/2.
$$
Subtract $2^{-d}K^2\le K/4$ for zero. Average over $T$, since for each fixed $v\ne0$ the value $Tv$ is uniform. This proves (2). The lower bound is for a sum normalized by the **full** ambient cube size.

## 3. The sequence

Reuse the sign of [FLAT](../channels/FLAT.md). For $m\ge1$ copies of a base sign of dimension $a\ge1$ put $d=ma$, form their product $F(x)$ on $d$ bits, and append $d$ dummy bits $y$. With $r=\lceil 4\log_2(m+1)\rceil$ selector bits $z$, set $D(z)=\mathbf1_{\{z=0\}}$, $\delta=2^{-r}$ and take
$$
        g=(1-D)F+D(-1)^{x\cdot y},\qquad n=2d+r,\qquad M=d+r.
$$
Group the frequency coordinates as $u$ for $(x,z)$ and $v$ for $y$. On every label outside $V=\{v=0\}$ the coefficient has absolute value exactly $\delta\,2^{-d}=2^{-M}$. This follows by summing the bent sign in $x$ and using the constant magnitude $\delta$ of the selector coefficients. Thus the mass outside $V$ is at most $\delta$.

For a target $s\in V$ with $K\le2^{d-2}$, use only terms outside $V$ in $A_b$. By (2),
$$
                     A_b(s)\ge4^{-M}2^n/4=\delta/4 .
$$
For $K>2^{d-2}$ just keep $Kp_s$. Hence on $V$,
$$
                    B(s)\le \ln(4/\delta)
                              +\ln\big(1+2^{2-d}/p_s\big).
$$
Use Jensen on the full probability space, taking the second logarithm to be zero outside $V$. Its expectation is at most $\ln(1+2^{2-d}|V|)=\ln(1+2^{r+2})$. Outside $V$ use $B(s)\le M\ln2$. We have proved
$$
            \mathbb E B(S)\le (r+2)\ln2+\ln(1+2^{r+2})
                                           +\delta(d+r)\ln2=o(m).
$$
Changing the padded sign on at most a $\delta$ fraction of inputs changes total influence by at most $2n\delta$ using both endpoints. By Parseval and Cauchy–Schwarz the label laws have total variation at most $2\sqrt\delta$. Couple them with that upper bound on disagreement. Revealing disagreement and then at most $n$ bits when different bounds the absolute entropy change by $h(2\sqrt\delta)+2\sqrt\delta\, n\ln2$ for large $m$, with $h$ binary entropy. Thus $I(g)=m I(f)+o(1)$ and $H(g)=m H(f)+o(1)$, proving (1).

This argument controls the average best log estimate. The distinction from a maximum over targets is necessary. Taking $b_t=2^M$ constant gives integer products $a_t b_t$ for this entire sign, and achieves the exact magnitude on $v\ne0$. Those labels carry at most $\delta$ total mass.
