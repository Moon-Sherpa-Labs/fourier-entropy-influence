# Varying the two amplitude tolerances separately

Let $U_d(\alpha,\beta)$ denote [the amplitude maximum](../leveled/LIMITS.md) with the two errors separated. In detail, $d\ge2$, $n=d^2$, $M=\lceil\sqrt d\rceil$, $\epsilon_d=e^{-(\ln d)^{3/2}}$. On the fair cube take a spanning $d$-regular subset $A$ of its unordered edges, $B$ the complement, and a mean-zero real function $g$ on the grid $[-1,1]\cap M^{-1}\mathbb Z$ with $\Pr(|g|<1)\le\epsilon_d$. Require at each vertex $x$
$$
 \sum_{xy\in A}|g(x)+g(y)|+\sum_{xy\in B}|g(x)-g(y)|\le\alpha d.
$$
Require $|g(x)-g(y)|\le\beta$ individually on $B$ and $||g(x)|-|g(y)||\le\beta$ on all edges. Maximize $T(g)/d$ over both choices, with $T(g)=\sum_{p_s>0}p_s\ln(m_g/p_s)$, $p_s=\widehat g(s)^2$, $m_g=\mathbb E g^2$. Write $U_d(\rho)$ for $U_d(\rho,\rho)$.

For signs $f$ let $s_f$ be sensitivity, $s_-,s_+$ its minimum and maximum, $I$ its mean, $H=T$. Over nonconstant signs in all finite dimensions put
$$
  C=\sup H/I,\qquad
  C_t=\sup\{H/s_+:s_-\ge t s_+\}\qquad(0\le t\le1).
$$
These are extended real numbers. $C_0$ is the earlier maximum-sensitivity constant, $C_1=2\ln2$ by [the homogeneous calculation](../leveled/ZERO.md), and $C_0\le C$. No equality between $C_0$ and $C$ is assumed.

## 1. Three regimes

For **fixed** $\alpha>0$ and an arbitrary sequence $\beta_d\ge0$ satisfying the indicated condition eventually,
$$
 \boxed{\displaystyle
 \lim_{d\to\infty} U_d(\alpha,\beta_d)=
 \begin{cases}
    C_{\max(0,1-\alpha/2)}&\beta_d<1/M,\\
    C &1/M\le\beta_d<2,\\
    (1+\alpha/2)C &2\le\beta_d .
 \end{cases}}                                                     \tag{1}
$$
For $\alpha=0$ the limit is always $2\ln2$. Thus on the original common-tolerance line the fixed-$\rho$ limit is
$$
  2\ln2\quad(\rho=0),\qquad C\quad(0<\rho<2),\qquad
                   (1+\rho/2)C\quad(\rho\ge2).                  \tag{2}
$$
In particular the last regime gives $2C$ at $\rho=2$. This is a strict change from the left if $C$ is finite. For infinite $C$, both expressions are infinite. There is no assertion of strict separation between the first two regimes of (1) at every positive $\alpha$.

**Upper bounds.** For $\beta<1/M$ the grid forces constant magnitude, then the mass condition forces magnitude one. There are no changing edges on $B$. Thus $s_+\le d$ and $s_-\ge (1-\alpha/2)d$. This proves the first upper bound. For $\alpha=0$ the exact signed relations imply $s_-=s_+=d$ even without an individual cap. For $\beta<2$ one has the bound, simultaneous in $\alpha$ and $\beta$ for all large $d$ and finite $C$,
$$
 U_d(\alpha,\beta)\le C(1+2(d-1)\epsilon_d)+R_d/d,\qquad R_d=o(1)
$$
by [LIMITS (3)–(5)](../leveled/LIMITS.md). Indeed any sign completion of the saturated values can only have a changing heavy edge touching an exceptional vertex. The $L^2$ entropy comparison is uniform. The strict condition $\beta<2$ requires no quantitative distance from two.

Finally write $J(g)=2^{-n}\sum_{xy}|g(x)-g(y)|$ over unordered edges. On $A$ the contribution is at most $d$ and on $B$ at most $\alpha d/2$ by the vertex sum. The [variance and threshold comparison](../variance/BONUS.md) gives $T(g)\le C J(g)$ in nats if $C<\infty$, as in [SPECTRAL](../leveled/SPECTRAL.md). Consequently
$$
               U_d(\alpha,\beta)\le C(1+\alpha/2)                \tag{3}
$$
for every $d,\alpha,\beta$. This is an additional direct uniform upper bound for the original order of limits. The argument does not supply a numerical $C$.

**First lower bound.** Take any sign seed in the defining class of $C_t$ for $t=\max(0,1-\alpha/2)$. Put $j=\lfloor(d-1)/s_+\rfloor$. Multiply $j$ disjoint copies by the parity on $d-js_+\ge1$ new sites. This balanced sign has maximum sensitivity $d$ and minimum at least $td$. Keep all changing edges and complete to degree $d$ by $d$ unused directions as in [REGULAR](../leveled/REGULAR.md). Explicitly, at each original input of sensitivity $s$, add the first $d-s$ unused directions on its whole fiber. This choice agrees at both endpoints. The input count is $O_f(d)$ and fits in $d^2$ eventually by padding. The entropy divided by $d$ tends to $H(f)/s_+$. Now take the supremum in the seed. The same proof works for $\alpha=0$ with $t=1$.

## 2. Fitting the taper into a single grid step

Fix any nonconstant seed on $k$ bits with influence $I_0$ and entropy $H_0$. Set $w=\sqrt d\ln d$ and $j=\lfloor(d-4w-1)/I_0\rfloor$. Use the balanced product of $j$ copies and one fresh parity bit, called the first product. Let $s$ be its sensitivity of mean $\mu=1+jI_0$. In the middle regime use only this product. In the last regime also use a second, independent product of
$$
                      l=\left\lfloor
                        \frac{\alpha d/2-20w}{I_0}\right\rfloor
$$
copies of the seed. This is eventually positive for fixed $\alpha>0$. Call its sensitivity $s'$ of mean $\mu'=l I_0$. In the middle regime put $l=s'=\mu'=0$. Let $F$ be the product of all signs, including the parity bit. It uses $1+(j+l)k=O_{f,\alpha}(d)$ sites.

Use the amplitude
$$
  D(x)=\max\{|s(x)-\mu|,|s'(x)-\mu'|\},\quad
  a(x)=\max\{0,1-M^{-1}\lceil (D(x)-w)_+/k\rceil\},
            \qquad g(x)=a(x)F(x).
$$
Flipping a site changes $D$ by at most $k$. Hence the ceiling changes by at most one and $|a(x)-a(y)|\le1/M$. Dividing the deviation by $k$ before rounding makes the single-step constraint possible. The amplitude is independent of the fresh parity bit, so $g$ is mean zero. The [bounded product estimate](../leveled/REGULAR.md) gives
$$
       \Pr(a<1)\le 4\exp[-c_{f,\alpha}(\ln d)^2]\le\epsilon_d
$$
eventually, using deviations $w$ from both means, with any deterministic components handled directly. Only the onset for this fixed seed and $\alpha$ is needed.

Keep the changing edges of the **first** product with both endpoint values of $s$ at most $d$. As above complete to degree $d$ by unused directions on each fiber and pad. At a vertex with $a>0$ we have $D<w+kM$ and therefore, eventually,
$$
                     d-7w\le s\le d-k .
$$
Here $kM=o(w)$ for every fixed seed. All first-product changing edges at such a vertex have been kept, even if the other amplitude is zero. On a heavy edge in those directions the difference of $g$ has magnitude at most $1/M$, also if both amplitudes vanish. A kept light edge costs $|a(x)-a(y)|$ in the vertex sum. Added light directions cost at most $2(d-s)\le14w$ in total at positive amplitude, and cost zero at zero amplitude.

In the middle regime these are all possible costs except amplitude differences, whose sum is bounded by $(1+jk)/M=O_f(\sqrt d)$ because unused directions are constant. The per-vertex sum is eventually below $\alpha d$ and the individual bound holds even for $\beta_d=1/M$. This proves feasibility. The entropy comparison of LIMITS gives $T(g)=H(F)+o(1)$ by $\|g-F\|_2\le\sqrt{\epsilon_d}$. Thus $T(g)/d\to H_0/I_0$.

## 3. Spending the remaining vertex budget

In the last regime all second-product edges are heavy. For an incident changing edge in that product its contribution is at most $|a(x)-a(y)|+2a(x)$, valid also at a zero endpoint. When $a(x)>0$,
$$
            s'\le\mu'+w+kM\le\alpha d/2-18w
$$
eventually. Therefore the full per-vertex sum at positive amplitude is at most
$$
       [1+(j+l)k]/M+14w+2s'\le\alpha d.
$$
At a zero vertex only the first term is needed. All individual bounds hold for $\beta_d\ge2$. Balance, mass and the entropy comparison are unchanged. Now
$$
               T(g)/d=(j+l)H_0/d+o(1)
                       \longrightarrow (1+\alpha/2)H_0/I_0 .
$$
Taking the seed supremum after the lower limit gives (1), even if $C=\infty$.

## 4. Remaining boundaries

The proof in the middle regime also allows varying $\alpha_d$ with $\alpha_d\sqrt d/(\ln d)^{3/4}\to\infty$. Take $w=\sqrt d(\ln d)^{3/4}L_d$ with $L_d\to\infty$ slow enough that $w=o(\alpha_d d)$ and $w=o(d)$. The same proof has exceptional probability bounded by $4\exp[-c_f L_d^2(\ln d)^{3/2}]$. Thus the individual cap can be exactly one grid step throughout this range.

For completeness $C_t$ is nonincreasing, with
$$
      C_v\ge\frac{1-v}{1-t}\,C_t\qquad(0\le t<v<1).
$$
Indeed take many copies of a seed with minimum at least $t s_+$, adding $\lceil j s_+(v-t)/(1-v)\rceil$ parity bits for $j$ copies. The new minimum is at least $v$ times the new maximum, and the entropy is unchanged by the added parity. Divide and let $j$ increase. There is no conclusion here on continuity at $t=1$. For the original common tolerance of fixed order $1/\sqrt d$, the vertex-budget lower construction above does not give the general answer. The [earlier bounds and failed degree inference at $4/d$](../leveled/WINDOW.md) remain relevant.
