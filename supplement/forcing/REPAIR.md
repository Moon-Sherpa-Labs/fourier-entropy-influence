# Recovery of a maximum-sensitivity sign at very small eigenvalues

Let $d\ge2$. Work on the $n$-cube, missing graph $A$ of degree at most $d$, with $B$ its complement. Let $v$ be a probability-unit mean-zero second eigenvector of $L_B$ with $0<\beta=\lambda_2\le1/12$ and $\lambda_3\ge1/6$. Write $s_+(f)$ for maximum sensitivity in the **full** cube. With $K,\alpha,R,J$ as in [LOCALIZATION](LOCALIZATION.md), there is an absolute constant $C_1$ such that, if
$$
                 \beta\le \exp(-C_1 d^3),
$$
there is a sign $b$ depending just on $J$, with $s_+(b)\le d$, satisfying
$$
       z=\frac{b-\mathbb E b}{\sigma},\qquad
       \sigma=\sqrt{1-(\mathbb E b)^2}>0,\qquad
       \|v-z\|_2^2\le e^{C_1 d^3/2}\beta .                       \tag{1}
$$
There is no dependence on $n$ in this threshold. None of these assertions is made at merely subexponentially small $\beta$ in $d$.

## 1. A finite repair lemma on an l-cube

Suppose $b_0$ is a sign and $\epsilon=\Pr(s_{b_0}>d)$ there. Put $D=d^2$, $r=2D+1$, $V=\sum_{i=0}^{\min(l,r)}\binom li$ and $w=(2l+1)V\epsilon$. If
$$
                (l+2)w<2^{-(d+1)D},
$$
there is a sign $b$ of degree at most $D$ with $s_+(b)\le d$ differing from $b_0$ on at most a fraction $w$.

Call a center good when its radius $r$ ball has no vertex of sensitivity above $d$. The fraction of other centers is at most $V\epsilon$. On a good ball express values in binary coordinates flipped from the center. Any face fully contained in the ball has maximum sensitivity at most $d$ in its own directions, hence Walsh degree at most $D$ by [RESET §2](RESET.md). Ordinary multilinear degree equals Walsh degree by affine substitution. Fit the unique multilinear polynomial of degree at most $D$ to the values at weights at most $D$, determining coefficients by increasing support size. For a word of higher weight in the ball, its entire face from the origin lies in the ball. On that face the same uniqueness shows agreement there. The polynomial squared minus one, multilinearized, has degree at most $2D$ and vanishes through weight $2D$. Therefore the polynomial is a sign everywhere. Polynomials for adjacent good centers agree on a radius $D$ ball and hence everywhere.

Label each good center by its whole polynomial and all other centers by a dummy label. Take distinct orthonormal vectors for the labels. The vector field has variance $1-\sum p_i^2$, where $p_i$ are the label probabilities. Its cube energy is at most $2l V\epsilon$ since edges between distinct labels have a bad endpoint. By the full-cube Poincaré inequality the variance is at most $lV\epsilon$, so a largest label has mass at least $1-lV\epsilon$. It is not the dummy by the hypothesis. Its sign $b$ thus differs on at most $w$ of the cube. The same reasoning includes $l=0$ directly.

Vertices of $b$ with sensitivity above $d$ have fraction at most $\epsilon+(l+1)w$ by accounting also for neighbors of disagreements. If one such vertex existed, the product of the $d+1$ nonzero first differences there in distinct directions would give a nonzero polynomial of degree at most $(d+1)D$ supported on this exceptional set. A nonzero multilinear polynomial of degree $j$ is nonzero on at least a $2^{-j}$ fraction: fix the variables off a highest monomial arbitrarily, so its coefficient survives and there is a nonzero evaluation on the remaining $j$ bits. This contradicts the assumed bound and proves the lemma.

## 2. A sign on the small set of directions

By [CLIPPING (3)](CLIPPING.md), for a sign $f$ and $\sigma_0=\sqrt{1-(\mathbb E f)^2}$ there is $z_0=(f-\mathbb E f)/\sigma_0$ with $\|v-z_0\|_2^2\le12\beta$. No balance assumption is needed. Let $l=|J|\le R=\exp(O(d))$ and choose a sign $b_0$ on $J$ by taking the majority of $f$ conditional on $x_J$ (arbitrary ties). From LOCALIZATION (1),
$$
     \Pr(f\ne b_0)
      \le\tfrac12\|f-P_J f\|_2^2
      \le \sigma_0^2(\|z_0-v\|_2^2+\|v-P_Jv\|_2^2)
      \le14\sigma_0^2\beta .
$$
Here a binary conditional distribution of smaller mass $p$ has variance $4p(1-p)\ge2p$.

Call an input unreliable if $|v(x)-z_0(x)|>1/(2\sigma_0)$ or $b_0(x)\ne f(x)$. Its measure is at most $62\sigma_0^2\beta$. When $b_0$ changes between two reliable endpoints, $v$ differs by at least $1/\sigma_0$. If $s_{b_0}(x)>d$, some changing edge in the $l$ directions must lie in $B$. Thus
$$
     \Pr(s_{b_0}>d)\le [62(l+1)+2]\sigma_0^2\beta ,
$$
using the energy $\mathcal E_B(v)=\beta$ for edges with both endpoints reliable, and counting both endpoints. This is valid even when the actual graph depends on every outside bit.

Since $\ln V\le (2D+1)\ln(l+1)$ by encoding each subset as a padded list, the finite repair lemma applies for $\beta\le e^{-C_1d^3}$ with an absolute $C_1$ large enough. It yields a sign $b$ with $\Pr(f\ne b)\le e^{O(d^3)}\sigma_0^2\beta$. Centering is contractive in $L^2$, so $\|(b-\mathbb E b)/\sigma_0-z_0\|_2^2\le e^{O(d^3)}\beta$. In particular $b$ is nonconstant once $C_1$ is chosen large enough. Rescaling to unit norm multiplies the distance bound in norm by at most two. Increasing $C_1$ if necessary gives (1). The factor $\sigma_0^2$ before rescaling is essential for rare sides.

## 3. The remaining energy vanishes relatively

For fixed $d$ as $\beta\to0$, or along any sequence $\ln(1/\beta)/d^3\to\infty$, the same $z$ satisfies
$$
          \mathcal E_B(z)=(1+o(1))\beta,\qquad
       \|v-z\|_2^2+\mathcal E_B(v-z)=o(\beta) .                    \tag{2}
$$
The estimates are uniform over $n$. Write $z=cv+u$ with $u\perp1,v$, $c\to1$, and $E=\mathcal E_B(z)\ge\beta$. A vertex supporting a changing $B$ edge either has $|z-v|\ge 1/(2\sigma)$, has such a neighbor on a changing edge, or has an incident $B$ edge with $|v(x)-v(y)|\ge1/\sigma$. The number of changing neighbors of any vertex is at most $d$. Thus the set $M$ of all such vertices has probability
$$
      p\le 4(d+1)\sigma^2\|z-v\|_2^2+2\sigma^2\beta
            \le e^{O(d^3)}\beta.
$$
In particular $\ln(1/p)\gg d^3$ along these sequences. It is nonempty by connectedness.

The gap gives $\|u\|_2^2\le6\mathcal E_B(u)\le6 E$. By the cube logarithmic Sobolev inequality in [LOCAL §2](../collars/LOCAL.md),
$$
     \operatorname{Ent}(u^2)\le\mathcal E_{\square}(u)
           \le 2d\|u\|_2^2+\mathcal E_B(u)\le(12d+1)E.
$$
The entropy on the partition into $M$ and its complement is at least $\mathbb E[\mathbf1_M u^2]\ln(1/p)-(\ln2)\|u\|_2^2$, by the binary entropy bound and omission of the nonnegative complementary log term. It does not exceed the full entropy by convexity. Hence the energy of $u$ on the changing edges is at most
$$
          2d\,\mathbb E[\mathbf1_M u^2]
                       \le O(d^2/\ln(1/p)) E=o(E).
$$
The triangle inequality for the gradient restricted to these edges gives $\sqrt E\le\sqrt\beta+o(\sqrt E)$. Therefore $E\sim\beta$. Orthogonality yields $\mathcal E_B(u)=E-c^2\beta=o(\beta)$, so $\|u\|_2^2=o(\beta)$ and $1-c=\|u\|_2^2/(1+c)$. This proves (2).

## 4. Consequences for entropy

If also $\beta\ln n=O(d)$, then
$$
                H(\widehat v^2)= H(\widehat z^2)+o(d).           \tag{3}
$$
For the upper bound use the norm $\mathcal N_{\rm ent}(w)=\sqrt{T(w)+2\|w\|_2^2}$ of [COAREA](COAREA.md) on $r=v-z$. The homogeneous local inequality of [LOCAL](../collars/LOCAL.md) gives $T(r)=o(d)$ as follows. First $\|\mathcal N r\|_2^2=O((d+1)^2)$ since $\|\mathcal N v\|_2\le d+\beta/2$ and $\|\mathcal N z\|_2^2=\mathbb E s_b^2/\sigma^2$. To justify the latter bound even for an unbalanced sign, $I(b)\le 2d\min(\Pr(b=1),\Pr(b=-1))\le d\sigma^2$ by charging each changing edge to its minority endpoint. Thus $\mathbb E s_b^2\le d^2\sigma^2$. The unnormalized first spectral moment of $r$ is at most $d\|r\|_2^2+\mathcal E_B(r)/2=o(d\beta)$. Its logarithmic moment-ratio charge is bounded by $O(d\beta)\ln(1+O(d/\beta))$ using monotonicity of $x\ln(1+y/x)$. The local cost on $A$ is at most $d\|r\|_2^2/e$. On $B$ it is at most $x\ln(n/x)$ for $x=\mathcal E_B(r)/2=o(\beta)$, by Jensen and $\|r\|_2\le1$ eventually. This is $o(d)$.

For the two-sided entropy comparison, the triangle inequality bounds the absolute difference of the square roots of the two unit entropies plus two by $\sqrt{T(r)+2\|r\|_2^2}$. For fixed $d$ this tends to zero and $H(\widehat z^2)\le d^2\ln4$ since $\deg b\le d^2$ and its nonempty coefficients have magnitude at least $2^{1-d^2}$ when nonzero, by the integer expansion in binary coordinates. When $d$ varies, to keep the error after squaring small one needs more care. From the proof in §3 the energy ratio $\mathcal E_B(u)/E$ is at most $O(d/\sqrt{\ln(1/p)})+O(\|z-v\|_2^2)$. A stronger estimate follows by pairing $z$ with $u$:
$$
      \mathcal E_B(u)=\langle L_B z,u\rangle
       \le\sqrt E\left(\frac{O(d^2)}{\ln(1/p)}\mathcal E_B(u)\right)^{1/2}.
$$
Use exactly the local entropy and gap argument of §3 with $\mathcal E_B(u)$ in place of $E$. Thus $\mathcal E_B(u)=o(E/d)$, $\|u\|_2^2=o(E/d)$ and $\mathcal E_B(r)=o(\beta/d)$. Repeating the preceding cost bounds gives $T(r)=o(1)$, since $d\beta\ln(d/\beta)\to0$ and $\beta\ln n=O(d)$. The triangle estimate now proves (3) even with the crude $d^2\ln4$ bound. A nonzero coefficient of degree at most $D$ in a sign has the stated spacing because its multilinear coefficients on binary inputs are integers, and each monomial on at most $D$ sites expands into characters on the grid $2^{-D}\mathbb Z$ with an extra factor two for nonconstant monomials of a sign.

## 5. The two iterated limits with an inner supremum over ambient dimensions

For $Y_d$ of [ADDITION](ADDITION.md), put $C_0=\sup_f H(f)/s_+(f)$ over nonconstant signs on finite cubes. Then
$$
 \boxed{\displaystyle
   \lim_{d\to\infty}\lim_{\tau\downarrow0}Y_d(\tau)=C_0,\qquad
   \lim_{\tau\downarrow0}\lim_{d\to\infty}Y_d(\tau)=C .}          \tag{4}
$$
Both use a supremum over all $n\ge d$ **before** either limit. Equality or strict inequality between $C_0$ and $C$ is not established.

Indeed fix $d$. Then $\beta\le 2\tau d/\ln d$ tends to zero uniformly, and $\beta\ln n\le 2\tau d$. Take $z$ from (1). The sign approximation in ADDITION (2) implies $\mathbb E|v|\ge1-1/(2d^2)$ since the best squared distance to a sign is $2-2\mathbb E|v|$. Hence $\sigma=\mathbb E|z|\ge1-1/(2d^2)-o(1)$. The squared Fourier law of $z$ is the law of $b$ conditioned on a nonempty label, so
$$
 H(\widehat z^2)\le H(b)/\sigma^2\le C_0 d/\sigma^2 .
$$
For finite $C_0$ this and (3) bound $\lim_{\tau\downarrow0}Y_d(\tau)$ by $C_0/(1-1/(2d^2))^2$. The inner limit exists by monotonicity. The estimates are uniform along the supremum, including arbitrarily large $n$.

For the lower bound fix a seed $f$, put $j=\lfloor(d-2)/s_+(f)\rfloor$ and use two copies of $P=z_1\prod_{i=1}^j f_i$ with a selector, parity bit $z_1$ and active dummy sites as in SWITCH. Then $s_+(F)\le d$. Add $l$ common markers and retain the active parity flip on one prescribed marker word, deleting all other changing edges. Complete with active dummies. The graph is connected, $\lambda_3\ge1/6$, $0<\beta\le2^{1-l}$ and $\|v-F\|_2^2\le24\cdot 2^{-l}$ for one orientation, by SWITCH with the common-marker argument of FIXED. For fixed $d,f$, $n=l+O_f(d)$, so $(1+n)\|v-F\|_2\to0$, $\beta\ln n\to0$ and $H(\widehat v^2)\to H(F)$. Thus (2) of ADDITION holds eventually with $g=F$ for each fixed $d$. Let $l$ grow without bound at any $\tau>0$, then let $\tau$ decrease, then $d$ grow, then take the supremum over seeds. This gives $C_0$ as a lower bound, including infinity. The second equality of (4) is ADDITION (3).

The very small eigenvalue regime also gives a diagonal comparison. For any fixed $\tau>0$ and $a_d/d^3\to\infty$, further require $\beta\le e^{-a_d}$ in $Y_d(\tau)$. Its limit in $d$ is $C_0$ by the same proof using (3). This differs from the merely polynomial requirement $\beta\le d^{-10}$, where ADDITION gives $C+\tau$. The comparison is of expressions in extended reals. These do not prove different finite numerical values unless finiteness is established.

The finite repair proof uses no projection of a real eigenvector directly onto signs at every vertex. Its sign is constructed separately. The larger-ambient examples of [SEPARATION](SEPARATION.md) have $\ln(1/\beta)$ of order $\sqrt d$ and are outside this repair regime.
