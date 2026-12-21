# A weighted Laplacian test for the unrestricted conjecture

This is an equivalence and a route to upper certificates. The uniform bound in (5) is open here. Use natural logs, $N=2^n$ vertices of the binary cube, $n\ge1$. Each edge below is **undirected** and used once. Vectors in $\mathbb R^N$ have the ordinary sum inner product. Put
$$
 w_s(x)=N^{-1/2}(-1)^{s\cdot x},\quad P_s=w_sw_s^{\mathsf T},
 \quad L_c=\sum_{e=\{x,y\}}c_e(e_x-e_y)(e_x-e_y)^{\mathsf T},
 \qquad R(c)=\frac1N\sum_e\frac1{c_e}.
$$
Here $e_x$ is the unit vector at $x$ and $c_e>0$. Throughout, $A\preceq B$ means positive semidefinite order.

Let $v_x$ be real unit vectors, $K_{xy}=\langle v_x,v_y\rangle/N$. Equivalently $K\succeq0$ and $K_{xx}=1/N$. Put
$$
 p_s=\operatorname{Tr}(P_sK)=\|\mathbb E_x v_x\chi_s(x)\|^2,\quad
 H(p)=\sum_s p_s\ln(1/p_s),\qquad
 V(v)=\frac1N\sum_{e=\{x,y\}}\|v_x-v_y\|.
$$
This gives a probability by the orthonormal basis identity. For scalar signs the cost is exactly $I(f)$, since a changing edge costs $2/N$ and an internal edge zero. Zero terms in entropy vanish. Let $A_n=\sup H(p)/V(v)$ over nonconstant fields on this cube. Padding by unused bits costs nothing. With $A=\sup_n A_n$ and $C$ the sought supremum for signs, [the tensor projection calculation](../vector/ROUNDING.md) gives
$$
                      C\le A\le(\pi/2)C .                          \tag{1}
$$
For the second inequality its mixture formula gives at least $(2/\pi)H(p)$ from the first power, while the angular cost is at most $V$. The result refers to the supremum over all dimensions. No equality of the two constants is used.

## 1. The exact dual formula

For any positive conductances define
$$
 D(c)=\max_{K\succeq0,\;K_{xx}=1/N}
           \{H(p)-\operatorname{Tr}(L_cK)\}.
$$
Then
$$
 \boxed{\quad
 D(c)=\min_{\substack{b\in\mathbb R^N,\ m\in\mathbb R^N,\ \sum_x m_x=0\\
            \sum_s b_sP_s\preceq L_c+\operatorname{diag}m}}
                   \ln\sum_s e^{-b_s} .\quad}                       \tag{2}
$$
All $N$ labels, including zero, occur. There is a fixed optimal price vector $b$ for each $c$. The diagonal correction $m$ acts in the input basis. A single pair $(b,m)$ works simultaneously on all fields when bounding the maximum at those conductances.

Indeed the maximum exists by compactness. The inequality from any feasible pair follows by taking the trace against $K$ and using
$H(p)\le\sum p_s b_s+\ln\sum e^{-b_s}$ by relative entropy. Conversely at a maximum $K_*$, every $p_s^*>0$. Mixing in $\epsilon\,\mathrm{Id}/N$ in the convex combination with weights $1-\epsilon,\epsilon$ would gain a positive multiple of $\epsilon\ln(1/\epsilon)$ at any zeros, with changes of order $\epsilon$ on the existing positive entries and in the energy. The maximizing probability law is unique by strict concavity of entropy and linearity of the energy, even if the matrix is not unique.

By differentiating along segments of feasible matrices, $K_*$ also maximizes the linear form with matrix
$$
                 T=\sum_s\ln(1/p_s^*)P_s - L_c .
$$
The missing multiple of the identity in the derivative gives zero on any variation of trace zero. The linear maximum is $D(c)$ by evaluation on $K_*$. There exists a diagonal $\operatorname{diag}a\succeq T$ with $\bar a=N^{-1}\sum_x a_x=D(c)$. Here are finite-dimensional details. On vectors $u\ge0$ define
$\Psi(u)=\max_{K\succeq0,\ \operatorname{diag}K=u}\operatorname{Tr}(TK)$.
This function is finite by $|K_{xy}|\le\sqrt{u_xu_y}$, homogeneous and concave by matrix mixing. Its hypograph is closed by the same bound and subsequences. A supporting hyperplane there at the positive vector $u_*=\mathbf1/N$ gives a supergradient $a$. The supporting coefficient of the value coordinate is nonzero since $u_*$ is interior to the domain, and has the required sign since values extend downwards. Testing $0$ and $2u_*$ gives $a\cdot u_*=\Psi(u_*)$. Testing all rank-one positive matrices now gives the diagonal domination. Set $b_s=\ln(1/p_s^*)-D(c)$ and $m_x=a_x-D(c)$. This attains (2). Any minimizer has precisely that $b$ by equality in the entropy comparison and the prescribed value of the log sum.

The following conditions therefore suffice to certify an exact fixed-weight solution for a proposed $K,b,m$,
$$
     p_s=\frac{e^{-b_s}}{\sum_t e^{-b_t}},\qquad
     M=L_c+\operatorname{diag}m-\sum_s b_sP_s\succeq0,\quad MK=0    \tag{3}
$$
with the diagonal and centering constraints above. They are necessary too, since trace zero for two positive matrices implies their product is zero by factoring their square roots.

## 2. Quantifiers and constants

We have the **fixed dimension identity**
$$
            \boxed{\quad A_n^2=4\sup_{c>0}D(c)/R(c).\quad}         \tag{4}
$$
For every $v$, write $d_e=\|v_x-v_y\|$. By Cauchy–Schwarz,
$$
           V(v)^2\le R(c)\operatorname{Tr}(L_cK)
                        =R(c)\frac1N\sum_e c_e d_e^2 .
$$
Thus $D(c)\le A_n^2 R(c)/4$ by maximizing $A_n\sqrt{R(c)E}-E$ over $E\ge0$. For the reverse inequality fix any field with positive $V$ and $H$. Choose $c_e=H/(2Vd_e)$ on positive lengths, and let $c_e\to\infty$ on zero lengths. The cost in the primal is $H/2$, and $R(c)\to2V^2/H$. This proves (4), including the factor four. At a constant field the entropy and cost vanish. Testing a constant always gives $D(c)\ge0$.

The remaining matrix question has no unknown sign or field in its formulation. Is there a numerical $B<\infty$ such that for **every** cube and every positive assignment $c$ there are $b,m$ with
$$
 \sum_xm_x=0,\qquad \sum_s b_sP_s\preceq L_c+\operatorname{diag}m,
                  \qquad \sum_s e^{-b_s}\le \exp(B R(c))?          \tag{5}
$$
Any such $B$ gives Boolean FEI with constant $2\sqrt B$ nats. A Boolean bound $C$ gives (5) with $B=\pi^2 C^2/16$ by (1) and (4). This is a test for finiteness. Proving it on a subclass of conductances is insufficient without an extension argument.

## 3. Restricting the conductances being tested

We may require that all $c_e\ge1/4$ in (4). Indeed for unit fields $\mathbb E_p|s|=\sum_e d_e^2/(2N)\le V(v)$, and there are fields with $H/V>1$ **in nats** for $n\ge2$, witnessed by the two-bit sign with one exceptional value ($H=2\ln2$, $I=1$). The reciprocal assignment in §2 therefore suffices for all fields approaching the supremum when $n\ge2$. For $n=1$ the vectors of inner product $1/2$ have $V=1/2$ and $p=(3/4,1/4)$ with $H>1/2$. In both cases $d_e\le2$ implies the claim.

One can also restrict to dyadic weights, losing at most a factor of two on $D/R$. If $c'_e$ is rounded down so $c_e/2<c'_e\le c_e$, then $D(c')\ge D(c)$ and $R(c')\le2R(c)$. The assignment arising directly from a field has the stronger property that $1/c_e$ is proportional to a Euclidean edge length. For zero lengths one can use the unit vectors $\sqrt{1-\epsilon}\,v_x\oplus\sqrt\epsilon\,e_x$ to approximate any nonconstant field with all lengths positive and keep this geometric condition.
