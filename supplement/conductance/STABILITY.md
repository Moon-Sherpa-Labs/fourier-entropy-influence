# What approaching the projection factor would require

Use [SHIFT](SHIFT.md), [THREE](THREE.md) and nats. These results restrict near equality in the comparison with Boolean constants. They do not restrict a Boolean FEI counterexample to satisfy near equality in that comparison.

## 1. Necessary conditions for the comparison

Write $M_n=C_n^{(13/3)}$, $p=q_1$, $a=\beta_*/2$, $b=(1-\beta_*)^2/6$, $\sigma=3.3-\ln27>0$. For a nonconstant field assign each input edge probability $\nu(e)=\|v_x-v_y\|/(N V)$. Write $R_*(\theta)=R_{\beta_*}(\tan(\theta/2))$ for the exact factor in SHIFT (3). Then
$$
\begin{split}
 \kappa M_n V-H(p)
 \ \ge\ &M_n V\,\mathbb E_\nu[\kappa-R_*(\theta_e)]\\
        &+a H(q_2)+b H(q_3)+\sigma(1-p_0).                      \tag{1}
\end{split}
$$
Indeed the last comparison in THREE §3 used $22.5 Z_c<27<e^{3.3}$. Keeping the slack $\sigma$ adds $\sigma\sum_{j=1}^3 c_j(1-q_j(0))$ on the right of THREE (1). Retain just the $j=1$ extra term, use $P_1(q_j)\ge H(q_j)$ and use the actual expected edge cost in place of the maximum. Divide by $c_1$. All quantities on the right are nonnegative.

Consequently a sequence with $H(p)/(M_n V)\to\kappa$ must have $H(q_2)+H(q_3)+1-p_0=o(H(p))$. Its chord-weighted angles must concentrate at $\theta_*=2\arctan u_*$ by continuity, compactness and uniqueness of the maximum. In particular no fixed output dimension can suffice along such a sequence by the trace inequality of THREE. We have no proof that such a sequence exists.

## 2. Recovering a frequency coset from the second power

A quantitative restriction also holds away from extremality. Declare an edge **good** if its inner product is in
$$
                [-.82,-.75]\ \cup\ [.97,1].
$$
This includes both coincident vectors and the angle $\theta_*$, since $\cos\theta_*=(1-u_*^2)/(1+u_*^2)$. Any two good inner products $r,r'$ satisfy $|r+r'|\ge\delta=.15$. Let $G$ be the number of remaining undirected edges divided by $N$. Such edges have length at least $\sqrt{.06}$, so for the sequences of §1 we have $G=o(V)$, which need not imply $G=o(1)$.

For any binary linear subspace $L$ of the frequency cube,
$$
  1-\max_t p(t+L)
     \ \le\ 8G+
            \left(2+\frac{72(\sqrt n+1)}{\delta^2}\right)q_2(L^c). \tag{2}
$$
Thus if **all** edges are good and $q_2$ is supported in $L$, the original spectrum is supported in a single coset of $L$. If the right side is at most $\epsilon\le1/2$ then
$$
          H(p)\le(\dim L)\ln2+h(\epsilon)+\epsilon n\ln2,
$$
by coding the event of missing the largest coset and using its size and the ambient size. This last continuity estimate can lose a further dimension factor.

### A vertex and edge separator lemma

Let $A,B$ be disjoint sets of vertices of the $n$-cube, with densities $x,y$ and leftover density $z$. Write $g$ for the number of edges between $A$ and $B$ divided by $N$. Then
$$
                          xy\le\sqrt n\,z+g.                       \tag{3}
$$
For $n=0$ at least one density vanishes. In higher dimension we may assume $z<1/(4\sqrt n)$, or the bound follows from $xy\le1/4$. Split on one bit and use subscripts for the two halves with their normalized densities. Write $g_*$ for the crossing edges between $A$ and $B$ in that direction divided by the **full** size $N$. The mean of $g_0,g_1$ is $g-g_*$. By induction
$$
 xy\le\sqrt{n-1}\,z+g-g_*-(x_0-x_1)(y_0-y_1)/4.
$$
Only a negative product requires attention. By relabeling let $x_0>x_1,y_1>y_0$. Matching opposite vertices gives $x_0+y_1\le1+2g_*$. Thus $x_0-x_1\le z_1+2g_*$ and $y_1-y_0\le z_0+2g_*$. The correction is at most
$$
 (z+2g_*)^2/4\le (\sqrt n-\sqrt{n-1})z+g_* .
$$
Indeed $z/4\le1/(16\sqrt n)$ and $z+g_*\le1/4+1/2$. This proves (3).

### Applying the separator

Fix an input displacement $h$. Write $r_x=\langle v_x,v_{x+h}\rangle$, $s_x=\operatorname{sgn}r_x$ with either sign at zero and $\tau_h=\mathbb E_x(1-r_x^2)$. Remove vertices where $1-r_x^2>\delta^2/18$. The removed density is $z\le18\tau_h/\delta^2$. At remaining vertices $\|v_{x+h}-s_x v_x\|^2=2(1-|r_x|)\le\delta^2/9$. Take $A,B$ to be the two signs on these vertices. For any edge $xy$ joining them, the inner products on $xy$ and $(x+h)(y+h)$ have sum of magnitude at most $2\delta/3$ by the triangle inequality on unit vectors. They cannot both be good, so $g\le2G$.

By (3), $\operatorname{Var}(s_x)\le4(xy+z)\le4(\sqrt n+1)z+8G$ where $x,y$ in this expression are the two remaining densities. Restoring the removed vertices can increase their density product by at most $z$. Also $|\mathbb E r_x-\mathbb E s_x|\le\tau_h$. The difference between the squares of these means is at most $2\tau_h$. Now
$$
         \mathbb E r_x=\mathbb E_{s\sim p}\chi_s(h),\qquad
         1-\tau_h=\mathbb E_{s\sim q_2}\chi_s(h)
$$
by Parseval. Average $1-(\mathbb E r_x)^2$ over uniform $h\in L^\perp$. This gives $1-\sum_{T}p(T)^2$ over distinct cosets $T$ of $L$ by orthogonality. It is at least $1-\max_T p(T)$. The average $\tau_h$ is $q_2(L^c)$. This proves (2).

## 3. Why the square root cannot be removed

Even if **every nonzero edge has exactly angle $\theta_*$**, no $o(\sqrt n)$ coefficient on $q_2(L^c)$ can work generally in (2). Take $L=\{0\}$ and odd $n=2m+1\to\infty$. On layers of Hamming weight at most $m-2$ put the vector $e_1$. On layers at least $m+4$ put $-e_1$. Join these by six steps as follows, using the coordinate plane with perpendicular $e_3$.

Let $\gamma=\pi-\theta_*$ and $a=\cos\gamma/\cos(\pi/6)\in(0,1)$ by the bounds on $\cos\theta_*$. For $j=0,1,2,3$ let $w_{2j}$ be the unit plane vector at angle $j\pi/3$. For $j=0,1,2$ take $w_{2j+1}$ equal to $a$ times the unit plane vector at angle $(j+1/2)\pi/3$ plus $\sqrt{1-a^2}e_3$. Consecutive $w$ have inner product $\cos\gamma$. On weight $m-2+j$ use $v=(-1)^j w_j$ for $0\le j\le6$. This has the prescribed endpoints and nonzero edge angle exactly $\theta_*$. For $m\ge3$ every such layer occurs.

The field $v^{\otimes2}$ is constant except on at most five layers. Hence $1-q_2(0)\le\mathbb E\|v^{\otimes2}-e_1^{\otimes2}\|^2=O(n^{-1/2})$, using the maximum binomial mass bound as in [OBSTRUCTION §3](OBSTRUCTION.md). The original field agrees with a balanced majority sign times a fixed vector except on these layers, so $p_0=O(n^{-1})$. Every nonempty $p_s$ is at most the inclusion probability of any one site in $s$. That probability is the directional mean squared half-length, bounded by the probability of one of six boundary weights on $n-1$ sites, hence $O(n^{-1/2})$. Thus $\max_s p_s\to0$. This proves the claimed failure of a smaller coefficient.

This sequence need not approach equality in (1). It tests only the geometric implication (2). In particular $H(v)$ here is bounded by a constant times $V(v)$ since Gaussian threshold projections remain symmetric signs, to which the [symmetric upper estimate](../shattering/SURVIVAL.md) and [PROJECTION (2)](PROJECTION.md) apply. The angle condition alone gives no proof of the entropy conditions in §1.
