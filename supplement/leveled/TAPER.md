# A test with uniform control on both kinds of edges

Use the notation of [REGULAR](REGULAR.md) and [SPECTRAL](SPECTRAL.md), including natural logarithms. This gives an alternative to the spectral cutoff. Its additional pointwise conclusions are for a different choice of approximant. We have no reason to impose both sets of conditions simultaneously.

For large integral $d$ let $n=d^2$, $M=\lceil\sqrt d\rceil$, $w=M\ln d$, $\epsilon_d=\exp(-(\ln d)^{3/2})$. On the cube choose a $d$-regular spanning edge set $A$ and its complement $B$. Test mean-zero real functions with values in $[-1,1]\cap M^{-1}\mathbb Z$, with $\Pr(|g|<1)\le\epsilon_d$, satisfying **at every vertex**
$$
 \sum_{y:\,xy\in A}|g(x)+g(y)|
       +\sum_{y:\,xy\in B}|g(x)-g(y)|\le 20w,\qquad
 \max_{y:\,xy\in B}|g(x)-g(y)|\le\ln d/M .                        \tag{1}
$$
We may require $\big||g(x)|-|g(y)|\big|\le\ln d/M$ on every edge as well. For $p_s=\widehat g(s)^2$ and $m_g=\mathbb E g^2$ put $T(g)=\sum_s p_s\ln(m_g/p_s)$. Then
$$
                        C=\lim_{d\to\infty}\max_{A,g} T(g)/d.       \tag{2}
$$
As before this allows infinity. The same holds for $P_3$ from SPECTRAL. In particular **an absolute bound on this more uniform class would suffice**.

For the upper limit, the unordered variation $J=N^{-1}\sum|g(x)-g(y)|$ is at most $d+10w$ since each $A$ edge costs at most 2, and the vertex sums count $B$ edges twice. Apply $T\le P_3\le C J$ as in SPECTRAL. Also (1) implies
$$
       \|Lg-2d g\|_\infty\le20w,\qquad
       \max_x\frac12\sum_{y\sim x}|g(x)-g(y)|\le d+10w .
$$
These follow by using $d$ summands $2g(x)$ on the $A$ edges and zero on the others. The first statement is an absolute deviation in the sup norm. It gives no exact Walsh degree restriction.

## 1. The amplitude construction

Fix any nonconstant seed on $k$ bits with influence $I_0$ and entropy $H_0$. Form the balanced product $F$ of [REGULAR §1](REGULAR.md) with
$$
 m=\lfloor(d-4w-1)/I_0\rfloor,\qquad s_*=\mathbb E s=1+mI_0,
$$
where $s(x)$ is its sensitivity. Its mean lies in $(d-4w-I_0,d-4w]$, and $s$ changes by at most $k$ on any single edge, since it is one plus a sum of independent block sensitivities. Take
$$
       a(x)=\frac{\max(0,M-\lceil(|s(x)-s_*|-w)_+\rceil)}{M},
                      \qquad g(x)=a(x)F(x).
$$
The extra parity bit leaves $a$ unchanged, so $g$ is mean zero. The tail estimate of REGULAR in both directions gives
$$
              \Pr(a<1)\le 2\exp(-2w^2/(mk^2))\le\epsilon_d
$$
eventually for each fixed seed, because $w^2/m$ grows at least as a positive seed-dependent constant times $(\ln d)^2$. On every original edge $|a(x)-a(y)|\le k/M$ by the integer bound on the sensitivity change. On dummy edges the difference is zero. If $a(x)>0$ then $s_*-w-M<s(x)<s_*+w+M$. In particular $s(x)\le d-k$ and $d-s(x)\le 7w$ for large $d$.

Keep the changing edges of $F$ with both endpoint sensitivities at most $d$ and use the same $d$ unused directions as in REGULAR to complete to $A$, padding the cube to $d^2$. If an endpoint has positive amplitude, **all** its changing edges have been kept, since its neighbors have sensitivity at most $d$. Consequently on a $B$ edge the difference of $g$ has magnitude $|a(x)-a(y)|$, including if both amplitudes vanish. On a kept changing edge $|g(x)+g(y)|=|a(x)-a(y)|$. The sum of these contributions at any input is at most $(1+mk)k/M=O_{\rm seed}(\sqrt d)$ since all additional directions have constant amplitude. On added edges of $A$ at a vertex with positive amplitude we pay at most $2(d-s(x))\le14w$ in total. At a zero-amplitude vertex the added edges contribute zero. This proves all of (1) eventually with the stated absolute constants.

Finally $\|g-F\|_2\le\sqrt{\epsilon_d}$ in uniform norm of order two. The entropy comparison from SPECTRAL §2 gives $T(g)=H(F)+o(1)=mH_0+o(1)$ since $\epsilon_d$ decays faster than any power of $d$. Thus every fixed ratio $H_0/I_0$ is attained in the limit. This proves (2).

The tolerance on $B$ in this construction is pointwise, and $J_B(g)\le n\,\epsilon_d$ because a nonzero difference needs an endpoint of amplitude below one and costs at most one. However the sign of $g$ at zero is unspecified. An edgewise estimate on $g$ does not automatically give one on any Boolean rounding.

## 2. Two stronger replacements

**Exact signed relations.** Replacing the first right hand side of (1) by zero forces a significant loss. Then $|g|$ is constant by connectedness and is one by the mass condition. We have $Lg=2d g$. Thus $g$ is a sign supported in Walsh degree $d$. Every coefficient of a Boolean sign of real degree at most $d$ lies in $2^{1-d}\mathbb Z$ for $d\ge1$. Write $(1-g)/2$ as a multilinear polynomial in the input bits. Its coefficients are integer alternating sums of indicator values and its degree is at most $d$, by the affine bit-to-character substitution. Substituting $(1-\chi_i)/2$ back proves the assertion. Therefore $H(g)\le 2(d-1)\ln2$, far below the limiting $4\ln2$ already given by one-point signs as $k\to\infty$ in [POINT](POINT.md). Even exact Walsh degree at most $d$ for the indicated grid would give $T(g)\le 2d\ln2+2\ln M$ by the same denominator proof on $Mg$, as $m_g\le1$. Neither exact replacement can preserve the supremum in (2).

**A hard gate.** Trying to suppress all high counts by a sign-valued gate with few changes at every vertex has a simple obstruction. If a nonempty set of $m$-bit words contains only weights at most $b$, then at a word of its maximum weight all additions leave the set. The indicator sensitivity there is at least $m-b$. This includes gates without any symmetry. For a fixed positive fractional gap from $m$, no such gate has maximum sensitivity $o(m)$. This is an obstruction to that gating rule, not to every extension of a partially specified sign.
