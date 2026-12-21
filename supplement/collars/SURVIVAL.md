# A separate optimum at each time fails even with exact signed edge relations

Use the notation of [the heat estimate](../leveled/HEAT.md). We sharpen [the first address obstruction](../leveled/ADDRESS.md) to the class with **every** light edge changing and **every** heavy edge unchanged. For all sufficiently large $d$ and all $0\le t\le(\ln d)/192$ there is such a sign on $n=d^2$ with a $d$-regular set of light edges, for which
$$
           \frac1d\sum_s p_s b_s'(t)\ge \frac1{4000(1+t)} .         \tag{1}
$$
Here $L_B$ is the unweighted Laplacian on the heavy edges $B$, $q_s(t)=\langle\chi_s,e^{-tL_B}\chi_s\rangle$, $b_s=-\ln q_s$, $p_s=\widehat f(s)^2$ and the inner product here uses **uniform probability**. Logs are natural. By the spectral expansion, each $b_s$ is increasing and concave, with derivative a tilted eigenvalue mean and second derivative minus the tilted variance.

Consequently the integral of the pointwise supremum over this class is unbounded as $d\to\infty$. For each fixed example the integral of the normalized derivative even to infinity is at most $2\ln2$. Nothing here rules out controlling the area separately for each graph.

## 1. One block with exactly constant sensitivity

Take an even $r\ge2$, $M=2^r$, $r$ pairs of bits $y_i,z_i$, one more pair $u,v$, and $M+1$ independent data signs $w,x_0,\ldots,x_{M-1}$. The address $a=y+z$ is a binary word, added modulo two, and $c=u+v$ modulo two is a selector. Index data by those words. Set
$$
 B_0(a)=(-1)^{\sum_{\nu=1}^{r/2}a_{2\nu-1}a_{2\nu}},\qquad
 f=(-1)^{u+\sum_i y_i}
       \begin{cases}
          B_0(a)w &c=0,\\
          x_a &c=1 .
       \end{cases}                                                 \tag{2}
$$
Every coefficient of $B_0$ in the address has absolute value $M^{-1/2}$ by taking the product of the two-bit transform of $(1,1,1,-1)$. In a control pair the two possible flips give opposite values of $f$, because they change the same address or selector bit and only the first also changes the prefactor. Thus exactly one edge per pair changes, and exactly the currently selected data edge changes. Take the changing edges as the light ones. This gives light degree $D=r+2$ at every input.

The sign is balanced. Every supported character can be written as
$$
       \chi_s=(-1)^{u+\sum_i y_i}\,\chi_L(a)(-1)^{e c}\,\xi
$$
for a control label $L$, $e=0,1$, and $\xi=w$ or $x_j$. These are all degree $D$ because each control pair contributes exactly one occupied position. Expanding (2), there are $2M$ labels with $\xi=w$ of mass $1/(4M)$ each and $2M^2$ labels with $\xi=x_j$ of mass $1/(4M^2)$ each. The total entropy is $\ln4+\tfrac32\ln M$.

## 2. The walk seen from a data label

Multiplication by $f$ is an orthogonal operator commuting with $L_B$ since $f$ is fixed on every heavy edge. Compute $q_s$ with the vector $f\chi_s$ instead. It depends only on $a,c$ and the data. On functions of these variables the heavy walk flips each address and selector bit at rate one, and flips each **unselected** data bit at rate one. Indeed one edge in each pair preserves $f$, and both choices change the same projected bit. These variables are jointly uniform. This is an invariant function space for $L_B$.

Expand on the data in the Walsh basis. For each fixed data monomial indexed by $J$ its coefficient is acted on by
$$
          L_J=L_{a,c}+2\big(|J|-\mathbf1_{\text{selected data site}\in J}\big),
                                                                    \tag{3}
$$
where $L_{a,c}$ is the full Laplacian on $r+1$ bits and the second term is a multiplication operator. This follows by checking a data flip at each $(a,c)$. Distinct monomials evolve orthogonally, including the empty one.

For $\xi=x_j$, the part at $c=0$ is
$\mathbf1_{c=0} B_0(a)\chi_L(a)w x_j$. At $c=1$ the parts are
$(-1)^e\mathbf1_{c=1,a=i}\chi_L(i)x_i x_j$ over all $i$. The latter has one empty monomial at $i=j$ and all the others have size two. Every size-two operator in (3) is at least $2\,{\rm Id}$. The empty part is a point indicator, up to sign. Using the full-cube return probability gives
$$
 q_s(T)\le e^{-2T}+
           \frac{1}{2M}\left(\frac{1+e^{-2T}}2\right)^{r+1}
               \le 2/M^2\qquad(T=\ln M).                           \tag{4}
$$
Indeed $(1+M^{-2})^{r+1}\le e^{(r+1)/M^2}<4$ for $r\ge2$. The factor $1/(2M)$ is the squared norm of the point indicator.

## 3. A lower estimate before the drop

Fix $j$ and work in the $w x_j$ component. Let $P$ project onto eigenvalues at most $R=48$ of its operator (3) on the address and selector. Put
$$
              v_0=\sqrt2\mathbf1_{c=0},\qquad
              u_L=v_0 B_0(a)\chi_L(a).
$$
The $M$ vectors $u_L$ are orthonormal and $|\langle v_0,u_L\rangle|=1/\sqrt M$. The Rayleigh quotient of $v_0$ is $1+2=3$, one from crossing the selector and two from the single unselected bit of $J$ when $c=0$. Thus $\|({\rm Id}-P)v_0\|^2\le3/R$. By Bessel at most $12M/R=M/4$ of the labels $L$ have
$|\langle({\rm Id}-P)v_0,u_L\rangle|>1/(2\sqrt M)$. For every remaining $L$,
$$
                \|P u_L\|\ge|\langle v_0,P u_L\rangle|
                           \ge1/(2\sqrt M).
$$
Since the actual component is $u_L/\sqrt2$ and the other monomials contribute nonnegatively,
$$
                 q_s(t)\ge e^{-Rt}/(8M).                          \tag{5}
$$
This is uniform in time on at least three quarters of these labels for each $j$ and both $e$. They have total Walsh mass at least $3/8$. Estimating a single component by an average energy without this projection step would not justify (5) on a fixed proportion of the labels.

For $T=\ln M\ge4\ln16$ and $0\le t\le T/(2R)$, (4) and (5) give
$$
         b_s(T)-b_s(t)\ge T-Rt-\ln16\ge T/4,\qquad b_s'(t)\ge1/4.
$$
The derivative inequality follows by concavity and $T-t\le T$. Therefore the whole mean derivative is at least $3/32$ on that initial interval.

## 4. Filling the prescribed dimension

For each requested $d,t$, take $r$ the smallest even integer at least $\max(16,96t/\ln2)$. Then $M\le\max(2^{16},4\sqrt d)$ for $t\le(\ln d)/192$ and $r+2\le150(1+t)$. Use $k=\lfloor d/(r+2)\rfloor$ disjoint copies of (2) in product, add parity on $d-k(r+2)$ more bits, and pad by unused sites to $d^2$. There is room uniformly for large $d$ since each block has $M+2r+3$ sites. The set of changing edges has degree $d$ exactly. Both Walsh laws and heavy walks factor, so the mean derivatives add. Since $k/d\ge1/(2(r+2))$ eventually, the derivative divided by $d$ is at least $3/(64(r+2))\ge1/(4000(1+t))$. This proves (1).

For a fixed sign here, $f$ is a unit vector in the kernel of $L_B$. Therefore $q_s(t)\ge p_s$ at every time. The normalized area is at most $H(f)/d\le 2\ln2$ by the explicit block entropy, or by the degree denominator bound in [TAPER](../leveled/TAPER.md). The lower bound (1) uses a different choice of block size according to time. The obstruction to exchanging supremum and integration persists even in the regime where a separate proof already bounds the total entropy.
