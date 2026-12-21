# Eigenvalue entropy, translation averaging and the missing term

Use nats. On a cube with $N=2^n$ vertices, a positive semidefinite matrix $K$ with diagonal $1/N$ is a scaled Gram matrix of unit vectors $v_x$, so $K_{xy}=\langle v_x,v_y\rangle/N$. Let $S(K)$ be the entropy of its eigenvalues and let $H(p)$ be the entropy of its diagonal in the orthonormal Walsh basis. These generally differ. For unoriented edges $e=xy$ set
$$
       a_e=(1-\langle v_x,v_y\rangle)/2=\|v_x-v_y\|^2/4 .
$$
Set $E_c(K)=\operatorname{Tr} L_c K=(4/N)\sum_e c_e a_e$ as in [DUAL](../conductance/DUAL.md). We allow zero weights when no reciprocal is used.

## 1. The part that can be bounded for every assignment

For every assignment $c_e\ge0$,
$$
 \begin{split}
 Q(c)&=\max_K\{S(K)-E_c(K)\}\\
     &\le\frac2N\sum_e\ln(1+e^{-2c_e})
       \ \le\ \frac{R(c)}{e_{\rm nat}}\quad (c_e>0),             \tag{1}\\
 R(c)&=\frac1N\sum_e1/c_e,\qquad e_{\rm nat}=\exp(1).
 \end{split}
$$
Indeed the [two-row entropy proof](../matrix/SQUARES.md) uses only unit vectors for the first inequality there. Applied in natural logs, it gives
$$
                        S(K)\le\frac2N\sum_e h(a_e) ,               \tag{2}
$$
where $h$ denotes binary entropy. To recall the proof, $K$ and $\mathbb E_x v_xv_x^{\mathsf T}$ have the same nonzero eigenvalues. Reveal the coordinates of $x$ in order. Each step decreases the expected entropy by the average entropy gain of mixing the two conditional states. This gain is jointly convex by the positive-resolvent proof in the linked file. Hence the decrease is at most the average gain with all remaining bits fixed identically on both branches. The two pure states then mix to eigenvalues $a_e,1-a_e$ up to order. Sum the decreases, using entropy zero at a fully specified vertex. Now maximize $h(a)-2c_e a$ over $0\le a\le1$ and use $2x\ln(1+e^{-2x})\le2xe^{-2x}\le1/e_{\rm nat}$. Equality in the first bound in (1) holds for weights constant in each coordinate direction. Use the tensor product of two-by-two matrices with diagonal $1/2$ and off-diagonal $(1-2a_i)/2$, $a_i=(1+\exp(2c_i))^{-1}$. This matrix is already diagonal in the Walsh basis.

For the walk on **any** set of retained edges $B$, apply this to $c=t\,\mathbf1_B$. Write $\bar d=2\#(B^c)/N$, the average missing degree. Thus
$$
  S(K)\le t\operatorname{Tr} L_B K+
               \bar d\ln2+(n-\bar d)\ln(1+e^{-2t}).               \tag{3}
$$
At $t\to\infty$ on matrices of zero energy, the maximum is the Shannon entropy of the component probabilities. Indeed zero edge cost makes the rows of the unit field identical within each component. The resulting mixture of pure states has entropy at most that of their weights by taking the diagonal of the smaller Gram matrix, with equality for orthogonal component vectors. Formula (3) uses average missing degree and requires the uniform input diagonal. It does not give the trace bound of [HEAT](HEAT.md) under an average degree hypothesis.

## 2. A certificate allowing translations that do not preserve every edge

For a shift $u$ let $T_u$ permute vertices by adding $u$ modulo two, and let $\mu$ be any fixed probability law on shifts. Define
$$
 K_\mu=\sum_u\mu(u)T_u K T_u^{\mathsf T},\qquad
 (\mu*a)_e=\sum_u\mu(u)a_{e+u},\qquad \Delta_\mu=\ln N-H(\mu).
$$
The Walsh diagonal stays $p$. Uniform averaging $K_U$ gives the matrix diagonal in the Walsh basis with diagonal $p$ by character orthogonality. We have
$$
 \boxed{\quad H(p)\le S(K_\mu)+\Delta_\mu
       \le \Delta_\mu+\frac2N\sum_e h((\mu*a)_e).\quad}             \tag{4}
$$
Indeed the matrix relative entropy of $K_\mu$ with respect to $K_U$ is $H(p)-S(K_\mu)$, since the log of $K_U$ is diagonal on its Walsh support. Its support contains that of every summand. By joint convexity this relative entropy is at most $\sum_u\mu(u)\ln(N\mu(u))$. For detail, use the integral proof in SQUARES on the pairs $(\mu(u) T_u K T_u^{\mathsf T}, T_u K T_u^{\mathsf T}/N)$, sum using homogeneity, first adding $\epsilon\,{\rm Id}$ to both members of each pair, then let $\epsilon$ decrease to zero. The null eigenspaces give zero in the limit, since the first support is contained in the second. Apply (2) to $K_\mu$. For a sign, $a_e$ is just the indicator of a changing edge.

Let $D(c)=\max_K[H(p)-E_c(K)]$. For **arbitrary** nonnegative $b,c$ and any $\mu$, (1) and (4) imply
$$
 D(c)\le\Delta_\mu+\frac2N\sum_e\ln(1+e^{-2b_e})
                         +\frac4N\sum_e[(\mu*b)_e-c_e]_+.          \tag{5}
$$
Indeed $E_b(K_\mu)=E_{\mu*b}(K)$ by changing the summation variable, and $0\le a_e\le1$. The prices $b_e$ in (5) are auxiliary **edge weights**, unrelated to the Walsh prices of HEAT.

In particular, if $c$ is invariant under all shifts in a subspace of codimension $r$, taking $\mu$ uniform on it and $b=c$ gives
$$
           D(c)\le r\ln2+Q(c)\le r\ln2+R(c)/e_{\rm nat} .           \tag{6}
$$
These periods can be noncoordinate directions. More generally use a $b$ invariant under those shifts and charge only its positive excess over $c$. For instance (6) proves a uniform bound on $D/R$ whenever $r\le K R(c)$ for a fixed $K$. At $r=0$ we recover equality in the first bound of (1) for $D$ too.

Here is a version adapted to [the regular tests](REGULAR.md). Use $n=d^2$, and let $A'$ be any edge set invariant under the codimension $r$ period space. Take $b=(\ln d)\mathbf1_{(A')^c}$. For every sign,
$$
 H(f)\le (r+2\# A'/N)\ln2+1
             +2\ln d\left(I_B(f)+2\#(A\setminus A')/N\right).     \tag{7}
$$
This follows directly by (4), (1), $E_b(K_\mu)=E_b(K)$ and $n\ln(1+d^{-2})\le1$. Thus regular tests admitting $r=O(d)$, $\#A'=O(Nd)$ and $\#(A\setminus A')=O(Nd/\ln d)$ with common constants have bounded entropy per $d$ even with extra edges in the comparison set. We do not know such approximations for all tests. In fact the method has a quantitative obstruction in [POINT](POINT.md).

## 3. Localizing the translation charge to spectral pieces

There is also a refinement of the first inequality in (4). Partition the Walsh support into nonempty pieces $P_j$ of probabilities $w_j$. For each choose a coset $s_j+V_j$ containing $P_j$, with $V_j$ a linear space of dimension $r_j$. Let $\mu_j$ denote the law of the restriction $s\mapsto(-1)^{s\cdot u}$ to $V_j$ when $u\sim\mu$. Then
$$
 H(p)-S(K_\mu)
       \le H(w)+\sum_j w_j
            \min\{\ln |P_j|,\ r_j\ln2-H(\mu_j)\}.                 \tag{8}
$$
To see this, compress $K_\mu$ to piece $j$ and divide by $w_j$. This normalized state is the corresponding average of compressed translates since the projections commute with the shifts. On a coset the action by conjugation depends only on the character restricted to $V_j$, since the common sign cancels. Uniform characters on $V_j$ dephase all distinct labels within the piece. The same argument as in (4) bounds the remaining entropy increase there by $r_j\ln2-H(\mu_j)$, and $\ln|P_j|$ is automatic. Before these operations, discarding cross terms between pieces increases the entropy by at most $H(w)$. Indeed in a factorization $K_\mu=XX^{\mathsf T}$, use the row blocks $X_j$ in Walsh coordinates. The mixture $\sum_j X_j^{\mathsf T}X_j$ has entropy at least the weighted average of the entropies of $X_j^{\mathsf T}X_j/w_j$ by concavity. This follows also by summing their relative entropies to the mixture, nonnegative by the scalar log inequality applied to the squared overlaps of the two eigenbases. Each summand has the nonzero spectrum of the normalized compression after division by $w_j$. Adding the piece entropy gives the claimed charge. Empty pieces and zero masses need no conditional laws.

For example isolating the zero label gives $h(v)+v\Delta_\mu$ in place of $\Delta_\mu$ for $v=1-p_0$. Neither this refinement nor (1) controls $H(p)$ by the desired absolute constant on arbitrary tests. The difference $H(p)-S(K)$ alone equals the entire sought entropy for a pure sign matrix. Treating the eigenvalue bound as a bound on its Walsh diagonal would discard precisely this difference.
