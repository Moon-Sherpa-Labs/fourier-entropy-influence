# Three distinct tests at zero error

Let $C_{\max}$ be the supremum of $H(f)/s_{\max}(f)$ over nonconstant signs on all finite cubes, with $s_{\max}$ their **maximum** sensitivity. Clearly $C_{\max}\le C$ as extended numbers. This does not give a numerical upper bound. Use natural logs.

For the graph spectral tests of [LIMITS §3](LIMITS.md) one has
$$
                         \lim_{d\to\infty}V_d(0)=C_{\max}.          \tag{1}
$$
The same holds for the maximum of $H(f)/d$ on balanced signs with $I_B=0$ on the same graphs, without the optional saturation window. For any fixed seed $f$ of maximum sensitivity $s>0$, take $m=\lfloor(d-1)/s\rfloor$ copies in product with a fresh parity bit. Every input has sensitivity at most $ms+1\le d$. Put every changing edge in $A$, add $d$ unused directions to complete the degrees as in [REGULAR](REGULAR.md), then pad to $d^2$. This fits eventually for each seed. The sign is balanced and has $H/d=mH(f)/d\to H(f)/s$, proving both lower limits. For each sign fixed on $B$, its maximum sensitivity is at most $d$, giving the upper bound for the sign test.

For real $g=\Pi_0g$, its squared difference sum on $B$ is zero. Every common threshold sign is then fixed on every $B$ edge and has maximum sensitivity at most $d$. Using [LIMITS (6)](LIMITS.md) up to the threshold average gives $T(g)\le C_{\max}d+3$ if $C_{\max}$ is finite. This proves (1). It does not settle the finite-dimensional supremum of $V_d(0)$, nor whether $C_{\max}=C$.

By contrast, imposing **both** exact signed edge relations in [TAPER](TAPER.md) gives at most $2\ln2$ for the normalized entropy by the homogeneous polynomial argument. This bound is sharp in the supremum over $d$. To see this, start with a dictator $F_1$. Given a balanced homogeneous sign $F_j$ of degree $j$, take two disjoint copies $G,H$ and two new independent signs $x,y$, and set
$$
             F_{j+1}=\tfrac{x+y}{2}G+\tfrac{x-y}{2}H .
$$
At each input exactly one coefficient is nonzero, equal to a sign. In Walsh space the four contributions have disjoint supports because $G,H$ use distinct blocks and have no constant term. Hence all coefficients have degree $j+1$ and entropy increases by $2\ln2$. Inductively $H(F_j)=2(j-1)\ln2$. The sign has sensitivity exactly $j$ at each point because $LF_j=2jF_j$ and $(LF_j)(x)=2s(x)F_j(x)$. Although the input count can grow exponentially in $j$, for each fixed $j$ one may use $\lfloor d/j\rfloor$ copies and parity on $d-j\lfloor d/j\rfloor$ new bits, padding with unused bits to $d^2$ eventually. This product has exactly $d$ changes at every input. Take its changing edges as $A$. This yields
$$
                  \lim_{d\to\infty}U_d(0)=
               \sup_{d\ge2} U_d(0)=2\ln2.                          \tag{2}
$$
The limit follows by first holding $j$ fixed and then taking $j$ arbitrarily large. The one-point family gives the larger lower bound $4\ln2$ for $C$ and does not supply equality in (2).

There is a further useful separation. For a balanced sign with $I_B=0$ and $I_A$ **near** $d$, only the upper bound $C_{\max}$ above follows immediately. Tensor powers of the seed in (1) have $I_A/d\to I(f)/s_{\max}(f)$, so they need not meet a vanishing relative slack. Thus no identification of this last near-saturated exact-kernel limit is claimed.
