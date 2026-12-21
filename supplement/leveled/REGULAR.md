# A regular graph test that retains every Boolean ratio

Work on the $n$-cube with $N=2^n$ vertices. Each edge is unordered and differs in one bit. Use expectation-normalized Walsh coefficients $\widehat f(s)$ for a sign $f$, probability $p_s=\widehat f(s)^2$, entropy $H=\sum p_s\ln(1/p_s)$ in nats and influence $I=\sum |s|p_s$. For a set of edges $B$ put
$$
 I_B(f)=\frac{2}{N}\#\{xy\in B:f(x)\ne f(y)\}.
$$
Thus $I$ is this number for the full edge set. Both endpoints count on changing edges and neither counts on an internal edge. Write $C$ for the supremum of $H/I$ over all nonconstant signs, allowing infinity.

For each sufficiently large integer $d$ use just the following instances.

* Take $n=d^2$. Choose a spanning $d$-regular subgraph $A$ of the cube. Its edge complement $B$ is $(n-d)$-regular.
* Test balanced signs such that $I_B(f)\le e^{-d^{2/3}}$. They need not change on every edge of $A$. The set of changing edges itself is not required to be regular.

Then
$$
              \boxed{\quad C=\lim_{d\to\infty}
                        \max_{A,f}\frac{H(f)}d .\quad}             \tag{1}
$$
One can additionally require $I_A(f)\ge d-3d^{9/10}$, so almost every edge of $A$ changes the sign. The stated error on $B$ is absolute in units of influence. Replacing that error by **zero** has not been justified.

## 1. The construction, including the tail estimate

Fix an arbitrary sign $g$ on $k$ bits with $I_0=I(g)>0$ and $H_0=H(g)$. For all sufficiently large $d$ take
$$
             m=\left\lfloor\frac{d-d^{9/10}-1}{I_0}\right\rfloor,
 \qquad F(x,z)=(-1)^z\prod_{j=1}^m g(x_j).
$$
There are $m$ disjoint $k$-bit words and one parity bit $z$. Thus $F$ is exactly balanced, has entropy $mH_0$ and influence $1+mI_0$. Indeed its Walsh law is a product with a deterministic occupied parity bit. Its sensitivity $s(X)$, the number of changing neighbors of the input $X=(x,z)$, is one plus a sum of $m$ independent variables in $[0,k]$ of mean $I_0$. Consequently
$$
 \Pr(s>d)\le\exp\{-2d^{9/5}/(mk^2)\}.                             \tag{2}
$$
For a centered summand the log moment generating function has value and slope zero at zero and second derivative at most $k^2/4$, since it is the variance under exponential tilt on an interval of length $k$. Apply the exponential Markov inequality to the sum at $4d^{9/10}/(mk^2)$. This bound concerns the product for a **fixed seed**. No uniform convergence over seeds is required.

Keep a changing edge only if **both** endpoints have sensitivity at most $d$. The resulting set $A_0$ has degree $d_X\le d$ at every vertex. The number of discarded edges is at most the sum of sensitivities at bad vertices. Thus their contribution to influence is at most
$$
              2(1+mk)\exp\{-2d^{9/5}/(mk^2)\}
                         \le e^{-d^{2/3}}                         \tag{3}
$$
eventually, since $m/d\to 1/I_0$ and $4/5>2/3$. Counting a discarded edge twice in the upper bound if both endpoints are bad is harmless.

Pad by $d$ new unused bits and then by as many further unused bits as needed to reach $d^2$, possible since $1+mk+d=O_g(d)$. Lift $A_0$ to every copy. At each original vertex $X$, add all edges in the first $d-d_X$ of the new directions. This prescription agrees at the two ends of each added edge since both have the same $X$. The resulting graph $A$ is exactly $d$-regular and all added edges have identical sign at the endpoints. Nothing changes in the entropy, influence or discarded cost. Thus $I_B\le e^{-d^{2/3}}$ and $I_A\ge d-d^{9/10}-I_0-e^{-d^{2/3}}$. In particular $I_A/d\to1$. The ratio $H(F)/d$ converges to $H_0/I_0$ along **all** large integers $d$.

For the other direction, $I_A(f)\le d$ by regularity. If $C<\infty$, every tested ratio $H(f)/d$ is at most $C(1+e^{-d^{2/3}}/d)$. The lower construction for each fixed $g$ proves (1) also for $C=\infty$. Nonempty test classes eventually follow from the construction or a parity on $d$ directions.

The test is different from [equalization of individual influences](../vector/REGULAR.md). Regularity refers to a graph of allowed edges at **each input**, not a common influence in each direction.

## 2. A single pair of conductances

Give weight $1$ to edges in $A$ and $h_d=e^{\sqrt d}$ to edges in $B$. Use [the weighted test](../conductance/DUAL.md) with these weights. Then
$$
 \begin{split}
 R&=\tfrac12(d+(d^2-d)/h_d)\sim d/2,\\
 \operatorname{Tr}(L_cK_f)&=2I_A(f)+2h_d I_B(f)
 \end{split}
$$
for the sign Gram matrix $K_f=ff^{\mathsf T}/N$. If $D_{\pm}(c)$ is the maximum of $H-\operatorname{Tr}(L_cK_f)$ just over signs, including constants, then
$$
     \lim_{d\to\infty}\max_A D_{\pm}(c)/d=(C-2)_+.                \tag{4}
$$
For the upper bound when $C$ is finite use
$(C-2)I_A+(C-2h_d)I_B\le (C-2)_+d$ eventually. For the lower bound use (3), $h_d e^{-d^{2/3}}\to0$ and the constant sign. This argument gives the infinite case too.

The unrestricted vector maximum $D(c)$ on these same weights therefore satisfies
$$
   (C-2)_+\le\liminf_d\max_A D(c)/d
      \le\limsup_d\max_A D(c)/d\le\kappa C ,
                                                                    \tag{5}
$$
where $\kappa<1.2851927208$ is from [SHIFT](../conductance/SHIFT.md). Indeed in the finite case $H\le\kappa C V$ and the light-edge contribution to $V$ is at most $d$. With $E_B$ the weighted squared energy on the heavy edges, their contribution to $\kappa C V-E_B$ is at most $(\kappa C)^2(d^2-d)/(8h_d)$ by Cauchy–Schwarz and maximization. This gives (5). Rounding $h_d$ upward to the next power of two preserves all limits, including the lower construction.

In particular **a certificate for just these regular, two-valued assignments would suffice for FEI**. For example $D(c)\le K R(c)$ for all large $d$ would give $C\le 2+K/2$ by (4), and conversely finiteness of $C$ implies a uniform bound by (5). A finite absolute estimate for this family is still missing.

## 3. Uniformity and scope

The dimensions $d^2$ may be replaced by any prescribed integers $n(d)$ with $n(d)/d\to\infty$ and $n(d)=o(d h_d)$. The first condition makes room for each fixed seed and the second keeps the heavy-edge reciprocal sum negligible. More generally in (4) and (5) one may take other large weights with $n(d)=o(d h_d)$ and $h_d e^{-d^{2/3}}\to0$. In (1) the testing tolerance can be strengthened to $e^{-d^\gamma}$ for any fixed $0<\gamma<1$ by replacing $9/10$ in the construction and optional influence window by any $\lambda$ between $(1+\gamma)/2$ and one. No exact Boolean maximum-sensitivity approximation has been used.
