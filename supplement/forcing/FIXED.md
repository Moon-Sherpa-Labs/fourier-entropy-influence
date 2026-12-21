# A fixed positive spectral gap at asymptotically minimal distance from signs

Let $q=1/32$, $b=2q=1/16$, $a=1/(1-q)$ and $R=2\sqrt{q(1-q)}=\sqrt{b(2-b)}$. Use the $n=d^2$ cube and [the conventions of SWITCH](SWITCH.md). For every $d\ge2$ take the maximum $X_d$ of $H(\widehat v^2)/d$ in nats over all connected $(n-d)$-regular spanning cube subgraphs $B$ satisfying
$$
 \begin{gathered}
    \beta=\lambda_2<\lambda_3,\qquad \lambda_3\ge1/6,\qquad
    |n(b-\beta)-R^2/a|\le d^{-1/2},\\
    \|v\|_2=1,\quad L_Bv=\beta v,\qquad
    |n\sqrt{2-2\mathbb E|v|}-R/a|\le d^{-1/2}.                   \tag{1}
 \end{gathered}
$$
Use zero if empty. Eigenvalues are for the counting Laplacian. Both window centers are fixed, with $R^2/a=4q(1-q)^2$ and $R/a=2\sqrt q(1-q)^{3/2}$.

**Theorem for review.** With $C=\sup H(f)/I(f)$ over nonconstant Boolean signs on all finite cubes, allowing infinity,
$$
                        \boxed{\lim_{d\to\infty} X_d=C.}           \tag{2}
$$
Thus the second eigenvalue can tend to a fixed strictly positive value. The last window in (1) requires asymptotic attainment of the lower bound [DISTANCE (1)](DISTANCE.md). This is a reduction. The entropy upper bound below still uses $C$.

## 1. Uniform upper estimate by rounding

For any eligible eigenvector take $g$ to be its pointwise sign, with arbitrary ties. The distance $\delta=\|v-g\|_2$ is at most $(R/a+d^{-1/2})/n$. By the eigenvector equation,
$$
 I(g)\le d+I_B(g),\qquad
 2 I_B(g)=\beta+\langle g-v,(L_B-\beta)(g-v)\rangle
                      \le \beta+2n\delta^2 .
$$
This is a bound on average sensitivity. The sign need not satisfy (1) and is not assumed balanced. As in SWITCH, the squared spectra have total variation at most $\delta$, so $|H(\widehat v^2)-H(g)|\le\ln2+n\delta\ln2$. For finite $C$ this yields $X_d\le C+O((C+1)/d)$, uniformly over the entire class. A constant $g$ has zero entropy. Only the lower construction is needed when $C=\infty$.

## 2. A common set of marker bits

Fix a nonconstant seed sign $f$ on $r$ bits with influence $I_0>0$ and entropy $H_0$. Set
$$
        j=\lfloor(d-2-d^{3/4})/I_0\rfloor,\quad
        P=z\prod_{i=1}^j f_i .
$$
Use two separate copies and a selector $t$ to form $F=P_t$ as in SWITCH, with $d$ dummy sites per copy. There are $1+2(1+rj+d)=O_f(d)$ sites so far. Take
$$
       \ell=\left\lfloor\frac{n-d\lceil\ln d\rceil}{31}\right\rfloor
$$
and allocate $31\ell$ further sites as **common** markers, independent of the selector. These sites fit eventually for each fixed seed. Put any remaining sites into a copy as unused padding. Exactly $\ell$ of the marker sites receive each nonzero vector in $\mathbb F_2^5$. The sum of all labels times their input bits, in this vector space, is the syndrome $y$. It is uniform since the labels include a basis.

Use the construction of SWITCH §2 except that the matching of active $z$-flips is designated whenever $y=0$, independently of which copy is active. Its endpoint fraction is $q$. All marker edges belong to $B$. The filling uses the first needed dummy directions of the active copy, never markers. Conditional on each marker word, the internal Poincaré inequality SWITCH (3) holds because the proof uses just the inactive directions and the equal-sign selector edges. For a fixed sign, the variance of the slice means is at most half the conditional marker energy by the full marker cube inequality and Jensen, since the sign is independent of markers. Adding this to the mean of the within-slice variances proves the same global (3). Hence $\lambda_3\ge1/6$ and the matching makes $B$ connected.

The total fraction of changing incidences in $B$ outside the matching is at most
$$
       \Delta\le 2(2+rj)\exp[-2d^{3/2}/(jr^2)].
$$
This is [PROFILE §3](PROFILE.md) with margin $d^{3/4}$. It beats every inverse power of $d$ for each fixed seed. No bound on the maximum seed sensitivity divided by its influence is imposed.

## 3. An exact calculation before restoring exceptional edges

Delete only the changing edges of $B$ outside the matching to get $B_0$. It may be irregular. Every remaining edge other than marker flips and the matching preserves both $F$ and $y$. A function $F u(y)$ has
$$
   L_{B_0}(F u)=F\big[M(u-\mathbb E_y u)+2\mathbf1_{\{y=0\}}u\big],
                    \qquad M=32\ell .
$$
For each distinct target syndrome exactly $\ell$ single-site flips reach it. Every matching edge flips $F$ and preserves the syndrome. In the orthonormal basis $1,\psi=(\mathbf1_{\{y=0\}}-q)/\sqrt{q(1-q)}$ the operator in brackets preserves their span and has matrix
$$
        \begin{pmatrix} b & R\\ R & M+2(1-q)\end{pmatrix}.
$$
For its smaller eigenvalue $\beta_*$ and associated slope $u_*$,
$$
  \beta_*= b+Ru_*,\qquad
  u_*=\frac{-R}{M+2(1-q)-\beta_*},\qquad
  w=F\,\frac{1+u_*\psi}{\sqrt{1+u_*^2}} .
$$
The determinant is $bM>0$ and $0<\beta_*<b$. Thus $w$ has mean zero and unit norm, sign $F$ eventually and $\|w\|_\infty\le2$ eventually. As $M=an+O(d\ln d)$,
$$
    n(b-\beta_*)=R^2/a+O(\ln d/d),\qquad
    n\|w-F\|_2=R/a+O(\ln d/d).
$$
Use $\|w-F\|_2^2=2-2/\sqrt{1+u_*^2}$ in the last line.

## 4. Restoring all rare changes

Let $e_x$ count the extra edges at $x$, so $\mathbb E e_x\le\Delta$ and $e_x\le n$. Even if these edges concentrate,
$$
     \|(L_B-\beta_*)w\|_2^2
         \le 16\,\mathbb E e_x^2\le16n\Delta .
$$
The mean-zero space has just one possible eigenvalue below $1/6$. Expanding $w$ in its orthonormal eigenbasis shows some eigenvalue is within $4\sqrt{n\Delta}$ of $\beta_*$. Eventually this must be $\beta$ and is simple. The squared norm off its eigenvector is at most $16n\Delta/(1/6-b)^2$. With orientation chosen appropriately, $\|v-w\|_2=O(\sqrt{n\Delta})$. Distance to the sign set is 1-Lipschitz, so the two windows of (1) hold eventually. In particular no exact pointwise rounding through the exceptional set is asserted. The $O(\ln d/d)$ errors are $o(d^{-1/2})$.

Finally $\|v-F\|_2=O(1/n)$ gives $H(\widehat v^2)=H(F)+O(1)=jH_0+\ln4+O(1)$. Divide by $d$, take the lower limit for each fixed seed, **then** take the supremum over seeds. This proves (2). The dimension needed for the construction may depend on the seed. There is no exchange of this order.

## 5. Dropping the amplitude restriction

Even discarding the last window in (1), a finite dimension-free bound on the same maximum is equivalent to finiteness of $C$. The lower construction still applies. For the reverse implication, if $C<\infty$ use [COAREA (1)](COAREA.md) with $n=d^2$, bounded $\beta$ and $\beta/\lambda_3\le 1/2$ eventually. The resulting bound is a constant times $C+1$. It need not give the sharp asymptotic constant $C$ in this larger class. Every fixed dimension is finite. This implication is conditional and supplies no numerical FEI constant.
