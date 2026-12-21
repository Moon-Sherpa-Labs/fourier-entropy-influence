# A conditional Fourier calculation for a rare event

The estimates here apply to **every** sign $g$ on $n$ data bits. They compare the whole curve of expected restriction entropies. Write $\ell=\ln2$. Take $2r$ address bits $y$, $r$ further bits $b$ and one bit $z$, all fair and independent of the data $x$, with $r\ge1$. Fix any linear maps $L_y:\mathbb F_2^n\to\mathbb F_2^r$ and put
$$
 V=\mathbf1_{\{L_y x=b\}},\quad U=Vg(x)(-1)^z,\quad
 f=1-V+U,\qquad p=2^{-r}.
$$
Here $\mathbb EV=p$ even for zero maps. For a free mask $A$ let $F^f_A$ denote mean spectral entropy over uniform outside bits, in nats. Write $D$ for the free data positions. Then
$$
 \boxed{\qquad
   |F^f_A-pF^g_D|\le64\,p r\ell .
 \qquad}                                                     \tag{1}
$$
This holds for every mask, including an empty mask or one that fixes $z$. Averaging over independent free decisions gives the same bound for the curves $F_1(t)$ of [RESTRICTIONS](RESTRICTIONS.md). At the full mask one also has
$$
                         H(f)\ \ge\ p[H(g)+r\ell].
                                                                  \tag{2}
$$
The maps in (1) and (2) need no rank condition. The bound on influence used for [a particular family](VARIATION.md) will require extra hypotheses.

## 1. Interference with the constant part

Fix a mask and an exterior word. Suppress restriction marks. Write $a=\mathbb E V$ on the restricted cube. When $a=0$ the output is constant and the normalized $U$ terms below are assigned zero weight. Otherwise $a\ge2^{-3r}$. Indeed $V$ is a disjoint sum over at most $2^{2r}$ addresses of indicators of nonempty affine sections of codimension at most $3r$ after empty sections are discarded. A section of codimension $k$ has Walsh support of size $2^k$, by summation on the underlying linear subspace. Thus $K=\operatorname{supp}\widehat V$ contains the empty label and has size at most $M=2^{5r}$.

Put $q_s=\widehat U(s)^2/a$. This is a probability law by Parseval. Outside $K$ the true squared coefficients of $f$ equal $a q_s$. In particular we do not drop a signed interference term on $K$. For $\eta(u)=-u\ln u$, with $\eta(0)=0$, we have
$$
 \left|H(f)-a H(q)\right|\le48\,a r\ell .                       \tag{3}
$$
To check it, the sum of $\eta(aq_s)$ over all labels equals $aH(q)+a\ln(1/a)$. Its portion on $K$ is at most $a\ln(M/a)$ since $v\ln(M/v)$ increases for $0\le v\le a\le1$. On $K$ the entropy contribution from $f$ is at most
$$
             h(v)+v\ln M,\qquad v=\operatorname{Var}(f)
                          \le \mathbb E(f-1)^2\le4a ,
$$
by allowing the entire mass $v$ of nonempty labels, with the fraction outside $K$ charged its own nonnegative conditional entropy contribution. More explicitly, each nonempty term is its mass times $-\ln v$ plus its conditional entropy contribution times $v$. The conditional entropy **on the subset** of at most $M$ entries, without renormalizing that subset, is at most $\ln M$ by the same monotonicity. Also $h(v)\le4a(1+\ln(1/a))$ by $h(v)\le v\ln(e/v)$ for $4a\le1$ and $h(v)\le\ln2$ otherwise. The two contributions on $K$ have opposite signs in the difference. For (3) an upper bound uses only $3+12+20+4/\ell<41$, and a lower bound only $8$, in units $a r\ell$.

## 2. Averaging with the right weights

Fix all exterior data values, so $g_0$ is a fixed sign on $D$. Let $O$ be the exterior address, $b$ and $z$ values. Reweight the uniform law of $O$ by $a/p$, where $a$ is the conditional density above. This is a probability law since $b$ is uniform after averaging both free and fixed positions. Given $O$, draw the full free label $S$ from $q$. Write $S_D$ for its data part.

Under this law $S_D$ has the distribution
$$
       R+(L_Y|_D)^{\mathsf T}B,\qquad
    R\sim \widehat g_0^{\,2},\quad Y\text{ uniform on addresses},
                  \quad B\text{ uniform on }\mathbb F_2^r,       \tag{4}
$$
with independent draws. Here $L_Y|_D$ is the restriction of the linear map to vectors supported on $D$. To see this, sum the squared coefficients over all free auxiliary frequencies using partial Parseval. The average over $O$ then becomes an average over **all** $y,b,z$, since the factor $a$ cancels the normalization of $q$. For fixed $y,b$ the data transform of $Vg_0$ at $s$ is
$$
   p\sum_{\beta\in\mathbb F_2^r}
    (-1)^{\beta\cdot(b+L_y x_{\rm fixed})}
    \widehat g_0(s+(L_y|_D)^{\mathsf T}\beta),
$$
where $x_{\rm fixed}$ has zeros in the free positions. Squaring and averaging $b$ kills precisely the unequal-$\beta$ products. The factor $1/p$ from the reweighting gives (4), with repeated shifts allowed. The factor $(-1)^z$ has square one.

Conditioning on the shift and then encoding the shift in (4) yields
$$
 H(g_0)\le H(S_D)\le H(g_0)+3r\ell .
$$
Passing to $H(S\mid O)$ can lose at most $(3r+1)\ell$ from conditioning or gain at most $(3r+1)\ell$ from the other frequency positions. Consequently
$$
 \left|\mathbb E_O^{\rm uniform}[a H(q)]-pH(g_0)\right|
                          \le 7pr\ell .
$$
Average (3) and then the exterior data. This proves (1). For the full mask the two terms $1-V$ and $U$ have disjoint $z$ frequencies. The component $U$ of mass $p$ has a uniform $b$ frequency $B$, and the conditional data frequency given $B$ has the shift law in (4) with that $B$ fixed. This follows by taking the transform in $b$ first and summing over $y$ frequencies by Parseval. Its conditional entropy is at least $H(g)$, proving (2).

For example, averaging the normalized spectra of the restricted $U$ with **equal** weights instead would generally be incorrect. When $n=r=1$, all maps are zero, $g=1$ and only $z$ is free, half of the exterior words have $a=0$ and the others have $a=1$. The expectation in (1) is over restrictions of the sign, with $a$ included when comparing with $q$.
