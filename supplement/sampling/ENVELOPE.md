# A dimension-dependent bound with restrictions on near equality

All quantities here apply to an arbitrary nonconstant sign on $n$ fair bits. Use nats, $L=\ln2$, $S$ with its ordinary Walsh law $p$, $d=|S|$, $I=\mathbb E d$, $v=\Pr(d>0)$ and $D=I-v$. The law $\nu(S)=d p_S/I$ is supported on positive degrees. Define the probability vector $w_i=I_i/I$ and
$$
                Z=\ln n/3,\qquad X=\mathbb E_\nu\ln d .
$$
We give two bounds. The first keeps track of correlations within the label and across restriction scales. The second locates the degrees which could approach the common leading term. Both bounds still grow logarithmically with dimension.

## 1. A restriction cost and a counting cost

For a fair sign $g$ define, on its own Walsh label $T$,
$$
              \Delta(g)=H(T)-\sum_i H(T_i\mid T_{-i})\ge0 .
$$
Leave bits free with probability $t$ as in [TWISTS](TWISTS.md) and set
$$
              J=\frac1I\int_0^1\frac{\mathbb E\Delta(g_t)}{t^2}\,dt .
$$
The integral is finite since zero and one free bit have zero entropy. For fixed degree $d\ge1$ of positive mass let $P_d$ be the law of an ordering, chosen uniformly among the $d!$ possibilities, of $S$ given that degree. Use
$$
              K=\mathbb E_\nu\frac{\mathrm{KL}(P_d\Vert w^{\otimes d})}{d}.
$$
All directions which can occur have positive $w_i$. Then
$$
 \boxed{\quad \frac{H(f)}I+\frac{J+2K}{3}
            \le\frac23 H(w)+\frac{20}3+2L
            \le\frac23\ln n+\frac{20}3+2L .\quad}                  \tag{1}
$$
For the first estimate, retain $-\Delta$ in the derivative computation of TWISTS. With the same $W_1,R,m$ as there, the contribution of a restricted sign to the numerator $t^2 B'(t)$ is at most
$$
     2(I(g_t)-m(g_t))-\Delta(g_t)
     \le2(I(g_t)-W_1(g_t))+16 R(g_t)-\Delta(g_t).
$$
For each nonempty initial label the expected first difference of energies is $d t[1-(1-t)^{d-1}]$ per unit mass, and the expected nonlinear mass is $1-(1-t)^d-dt(1-t)^{d-1}$. Integrating after division by $t^2$ gives respectively $d\mathcal H_{d-1}$ and $d-1$, by a geometric sum and integration by parts. Here $\mathcal H_j$ is a harmonic number and $\mathcal H_0=0$. As $B(0)=0$ and $\mathcal H_{d-1}\le1+\ln d$,
$$
               H(f)/I+J\le 2 X+2+16D/I .                           \tag{2}
$$
For a second estimate, the degree entropy $H(d)$ is at most $3L I$. In fact $H(d)\le h(v)+L I$ by the code with masses $2^{-d}$ for positive degrees. To see $h(v)\le2L I$, let $p\le1/2$ temporarily denote the minority probability. If $p\ge1/4$, $I\ge v\ge3/4$ suffices. Otherwise $v=4p(1-p)\ge3p$ and $h(v)\le v\ln(e/v)\le4p\ln(1/p)$. Tensorize the relative entropy of the minority indicator as in [BLOCKS §3](BLOCKS.md). A bit contributes $L/2$ exactly when its edge crosses the boundary, zero otherwise. This gives $p\ln(1/p)\le LI/2$.

By expanding relative entropy and averaging the directional counts,
$$
     \frac{H(f)}{I}=\frac{H(d)}I+H(w)-K-\mathbb E_\nu\frac{\ln d!}{d}
                 \le 3L+H(w)-K-X+1 .                               \tag{3}
$$
Here $H(P_d)=H(S\mid |S|=d)+\ln d!$ and $\ln d!\ge d\ln d-d$. Use (2) once and (3) twice, then divide by three to get (1).

## 2. Where influence would have to concentrate

A simultaneous cost bound for each label gives
$$
 \boxed{\quad H(f)/I+
   \mathbb E_\nu\!\left[2(Z-\ln d)_++(\ln d-Z)_+\right]
              \le 2Z+19+3L .\quad}                               \tag{4}
$$
For a proof, [the positive-part estimate](../splitting/LOCALIZED.md) and $\mathcal H_{d-1}\le1+\ln d$ give
$$
 \sum_{d>0} p_S[\ln(1/p_S)-2d\ln d]_+\le17 I .
$$
At fixed positive degree, comparison to the uniform law costs at most $1/e$ for the positive part of the excess over its log cardinality, since each term $x\ln_+(1/(Nx))$ is at most $1/(Ne)$ on $N$ points. Thus, using $\ln\binom nd\le d(1+\ln(n/d))$ and paying the entire degree entropy,
$$
 \sum_{d>0}p_S[\ln(1/p_S)-d\ln(n/d)]_+ + \eta(p_\emptyset)
                    \le H(d)+I+v/e .
$$
The positive part of the excess over the smaller of the two costs is at most the sum. Finally
$\min(2\ln d,\ln(n/d))=2Z-2(Z-\ln d)_+-(\ln d-Z)_+$,
which proves (4). This use of the smaller cost works because both positive-part estimates hold on arbitrary subsets. Taking a termwise minimum of two estimates on whole profiles alone would not suffice.

For example if $H/I\ge(2/3)\ln n-b$ with fixed $b\ge0$, then $\ln n-H(w)$, $J$ and $K$ are all bounded by constants depending only on $b$. Moreover the influence weight outside $n^{1/3} e^{-s}\le d\le n^{1/3}e^s$ is at most $(b+19+3L)/s$ for $s>0$. This does not imply that any sign is close to the envelope. Unbounded ratios far below it would also disprove FEI.

As an application, (1) allows $C_r$ in [RADIAL](RADIAL.md) to be replaced by $(2/3)\ln r+20/3+2L$. In particular the limit of four bits there still holds whenever
$\limsup \rho_m[(2/3)\ln r+20/3+2L]\le 4L-2$.
This includes some exponentially many blocks in $\sqrt m$, for example $\ln r\le(2/3)\sqrt m$, by the upper bound on $\rho_m$ in that note.
