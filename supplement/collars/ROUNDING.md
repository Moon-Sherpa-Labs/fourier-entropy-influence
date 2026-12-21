# Maximum sensitivity forced by fixed values at amplitude one

This strengthens the common-threshold obstruction in [the cutoff audit](../leveled/LIMITS.md). The completion can be completely arbitrary where the input is unsaturated. The loss is sharp in scale and leading constant, even while retaining every limiting ratio of a fixed Boolean seed.

Use exactly [the tapered tests](../leveled/TAPER.md). In dimension $n=d^2$ let $M=\lceil\sqrt d\rceil$, $w=M\ln d$, $\epsilon_d=\exp(-(\ln d)^{3/2})$. The grid is $[-1,1]\cap M^{-1}\mathbb Z$. The real function $g$ has mean zero and $\Pr(|g|<1)\le\epsilon_d$. A spanning edge set $A$ has degree $d$ everywhere and $B$ is the complement. At each $x$ require
$$
 \sum_{xy\in A}|g(x)+g(y)|+\sum_{xy\in B}|g(x)-g(y)|\le20w .
$$
Require $|g(x)-g(y)|\le\ln d/M$ on $B$, and allow also the stronger test with magnitude increments at most $\ln d/M$ everywhere. The sums are over neighbors of $x$. A completion $b$ is any Boolean sign agreeing with $g$ where $|g|=1$. Write $s_b(x)$ for the number of changing edges incident to $x$, $s_{\max}(b)=\max_x s_b(x)$, $I(b)=\mathbb E s_b(x)$.

Define the worst minimum sensitivity
$$
             R_d=\max_{A,g}\ \min_{b\ {\rm completion}} s_{\max}(b).
$$
For either choice regarding the stronger test,
$$
                  \boxed{\lim_{d\to\infty} R_d/(d\ln d)=20.}       \tag{1}
$$
At the same time **every completion** on every such test has $I(b)\le d+2(n-d)\epsilon_d$, since two saturated endpoints on a heavy edge must agree for large $d$. Thus the two costs behave differently.

## 1. All completions

For the upper bound just take a common interior threshold, assigning the same sign to equal values. Each changing heavy edge has a grid jump of at least $1/M$. Thus $s_{\max}\le d+\lfloor20Mw\rfloor$.

For the lower bound take $A$ to be $d$ coordinate directions and let $\chi$ be their parity sign. Use $r=\lfloor20Mw\rfloor$ of the remaining directions, possible for all sufficiently large $d$. Let $j$ count the ones in those positions and put
$$
                   a(j)=\min(1,-1+j/M),\qquad
                   g=\chi a(j).
$$
Every light edge has zero error. On the $r$ directions each jump costs at most $1/M$, so the whole sum costs at most $r/M\le20w$. The exceptional probability is at most $2^{-r}(2M+1)r^{2M}=o(\epsilon_d)$, and the function is balanced and on the grid.

Fix the light bits and all unused bits. Up to a common sign the completion on this $r$-cube must be negative at $j=0$ and positive at every $j\ge2M$. At a negative word of **largest** weight there are at least $r-2M+1$ single additions, all positive. This applies to every completion regardless of its symmetry, behavior at zero or dependence on the fixed bits. Since $Mw/(d\ln d)\to1$ the bounds prove (1).

The constant 20 comes from the allowed vertex sum. It is unrelated to a proposed FEI constant. Leaving a tiny set of saturated values unspecified changes the problem. For example $\chi$ itself only disagrees with saturated values on the center layer here.

## 2. Simultaneous preservation of an arbitrary seed ratio

Fix **any** nonconstant sign $f$ on a fixed $k$-cube with $I_0=I(f)$, $H_0=H(f)$ in nats. We construct tests such that, simultaneously,
$$
 \frac{T(g)}d\longrightarrow H_0/I_0,\quad
 \frac{\min_b s_{\max}(b)}{d\ln d}\longrightarrow20,\quad
 \sup_b|H(b)-T(g)|\longrightarrow0,\quad
 \sup_b|I(b)/d-1|\longrightarrow0.                              \tag{2}
$$
Here $T(g)$ is the entropy of the normalized squared Walsh law multiplied by $\mathbb E g^2$. No division by zero occurs for these tests.

Use the amplitude construction in [WINDOW §2](../leveled/WINDOW.md) with $w_0=\sqrt d(\ln d)^{7/8}$ in place of $w$. In detail use $m=\lfloor(d-4w_0-1)/I_0\rfloor$ disjoint copies in product with a fresh parity bit, giving a balanced sign $F$ of entropy $mH_0$ and influence $1+m I_0$. Write $s$ for its sensitivity. Set
$$
 u=F\left(1-M^{-1}\left\lceil(|s-\mathbb E s|-w_0)_+\right\rceil\right)_+ .
$$
Use all changing edges with both endpoint sensitivities at most $d$. Complete to degree $d$ in $A$ with $d$ dummy directions as in [REGULAR](../leveled/REGULAR.md), leaving all further directions in $B$. On the original and dummy directions the signed error sum is at most $20w_0$ eventually. Indeed at positive amplitude $d-s\le7w_0$ and all changing edges are kept, so added edges cost at most $14w_0$. All original directions together cost at most $(1+mk)k/M=o_f(w_0)$ because sensitivity changes by at most $k$. Any discarded changing edge has both amplitudes zero. The amplitude jumps and individual heavy differences are at most $k/M$. Also
$$
        \Pr(|u|<1)\le 2\exp(-2I_0(\ln d)^{7/4}/k^2)=o_f(\epsilon_d).
$$
The estimates are eventual for the fixed seed. There is room for $r=\lfloor20M(w-w_0)\rfloor$ additional heavy bits since $1+mk+d+r=o(d^2)$.

Let $a(j)$ be as in §1 on these new bits. Use the odd, separately 1-Lipschitz operation
$$
         G(t,v)=\operatorname{sign}(tv)\min(|t|,|v|),
           \qquad G(t,v)=0\ \text{if }tv=0.
$$
For fixed nonzero $v$ this clips $t$ to $[-|v|,|v|]$ and multiplies by the sign of $v$. Define $g=G(u,a(j))$. This keeps the grid, which simple multiplication need not do. It preserves mean zero by oddness and the extra parity bit. Oddness and contraction imply
$|G(t,v)+G(t',v)|\le|t+t'|$ as well as the analogous difference bound. Thus on the old coordinates the signed costs do not increase, and the new coordinates cost at most $r/M$. Their sum is at most $20w$. All individual caps hold eventually. The exceptional mass is at most $\Pr(|u|<1)+\Pr(j<2M)=o_f(\epsilon_d)$.

Fix any input where $|u|=1$. The argument of §1 on the $r$ new bits forces $s_{\max}(b)\ge r-2M+1$ for every completion. This still gives leading constant 20. Outside an event of probability $\beta_d=o_f(\epsilon_d)$ both $g$ and every completion are $F$. The uniform $L^2$ errors are at most $2\sqrt{\beta_d}$ and all influence errors for the signs at most $2n\beta_d$ by a union bound on the endpoints. [The entropy comparison (4)](../leveled/LIMITS.md) implies errors $o(1)$ even before dividing entropy by $d$. This proves (2).

Thus it would not help to apply a uniform completion argument just to tests retaining an arbitrarily high attained entropy ratio. In taking a lower limit, the seed is fixed before increasing $d$, and its ratio can then approach the supremum. The obstruction does not exclude choosing different representatives, allowing some saturated errors, or estimating $T$ directly.
