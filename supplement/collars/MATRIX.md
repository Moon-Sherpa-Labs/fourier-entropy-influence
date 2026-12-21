# Scalar, vector and edge-weight versions of the strengthened question

Use [LOCAL](LOCAL.md), with $L=\sum_i\mathbb E q_i\ln(w_i/q_i)$ and nats. Define $K^{\rm sc}_n$ and $K^{\rm vec}_n$ as the suprema of $(H_Z-L)/I$ for unit scalar and unit vector-valued tables of positive energy respectively. Unit means **mean squared norm one**, with no pointwise constraint. In dimension one both suprema equal one, by taking $p\downarrow0$ in $-(1-p)\ln(1-p)/p$. At each fixed $n\ge1$ the constants are finite by LOCAL (2) since $D\le(n-1)I$. Put $K$ equal to the scalar supremum over all dimensions. We show
$$
   C\le K=\sup_n K^{\rm vec}_n .                                 \tag{1}
$$
Equality between the two right-hand quantities includes $+\infty$. A universal upper bound here is sufficient for sign FEI. This note does **not** identify $K$ with $C$.

## 1. Passing to scalars without loss in the dimension supremum

For an unnormalized table $z$, use $\mathcal H(z)=\sum_s p_s\ln(m/p_s)$ with $m=\mathbb E\|z\|^2$ and Walsh masses $p_s$, zero at $m=0$. The energy and $L$ are homogeneous of degree two as well. Take any unit field $u$ and a standard Gaussian vector $g$ in its real span. Set $z(x)=\langle g,u(x)\rangle$. Then
$$
 \mathbb E_g I(z)=I(u), \qquad
 \mathbb E_g L(z)\le L(u), \qquad
 \mathbb E_g\mathcal H(z)\ge H_Z(u)-\ln 3 .                      \tag{2}
$$
The first follows by covariance. For the second, in every pair the means of $(q,w)$ are the original masses, so use concavity from LOCAL (1). For the third, the new mass on a label of original mass $p_s>0$ is distributed as $p_s G^2$ for a scalar standard normal $G$. The zero labels stay zero. We have $\mathbb E_g m\ln m\ge0$ by convexity and $\mathbb E G^2\ln G^2\le\ln\mathbb E G^4=\ln3$ by Jensen under density $G^2$ (the fourth moment follows by integration by parts). Summing gives the claim without independence of the projected coefficients.

For finite $K$, apply (2) to $u^{\otimes m}$ on $m$ disjoint blocks and use $\mathcal H\le L+K I$ on the projected scalar table, including the constant and zero cases. The original Walsh law is a product, and $H_Z,I,L$ are additive on unit tensors. For $L$, a pair in one block has both masses scaled by the product of squared norms in the other blocks, of mean one. Thus
$$
                    m H_Z(u)-\ln3\le m L(u)+m K I(u).
$$
Divide by $m$ and take it to infinity. The remaining comparisons in (1) follow by inclusion and vanishing of $L$ on signs. We have not equated the two suprema in each fixed dimension.

## 2. A matrix question with no free input correction

Use ordinary Euclidean coordinates on $N=2^n$ input words, orthonormal Walsh vectors $v_s=\chi_s/\sqrt N$ and projectors $P_s=v_sv_s^{\mathsf T}$. For each unordered edge $e=\{x,y\}$ let $E_e$ be the diagonal projector onto its endpoints and $P^-_e=(e_x-e_y)(e_x-e_y)^{\mathsf T}/2$ in the input coordinate basis. Thus $\sum_e P^-_e=\mathcal N$. For finite $y_e\ge0$ and a trial constant $k\ge1$ set
$$
 B_k(y)=\sum_e[e^{-y_e} E_e+(y_e+k-1)P^-_e] .
$$
Then
$$
 \boxed{\quad K^{\rm vec}_n\le k
 \ \Longleftrightarrow\
 \forall y\ge0\ \exists\text{ probability }\pi_s>0:\quad
          \sum_s\ln(1/\pi_s)P_s\preceq B_k(y) .\quad}             \tag{3}
$$
The only input diagonal added to the weighted Laplacian is the prescribed sum of incident exponentials. This differs from [the earlier conductance problem](../conductance/DUAL.md), which fixes a uniform input diagonal on the primal matrix and uses a reciprocal-weight budget. The full list $y$ may be used in choosing $\pi$.

Every real positive semidefinite trace-one matrix $\rho$ is a Gram matrix $\rho_{xy}=\langle u(x),u(y)\rangle/N$ of such a field. Set $m_e=\operatorname{Tr} E_e\rho$ and $q_e=\operatorname{Tr} P^-_e\rho$. Then $m_e$ is the sum of input probabilities at the endpoints and $q_e=\|u(x)-u(y)\|^2/(2N)$ is the antisymmetric mass. Thus $0\le q_e\le m_e$, $I=\sum_e q_e$, $L=\sum_e q_e\ln(m_e/q_e)$ and $p_s=\operatorname{Tr}P_s\rho$. On a sign a changing edge contributes $2/N$ to $I$ and zero to $L$. The identity
$$
        q\ln(m/q)=\inf_{a\ge0}\{m e^{-a}+q(a-1)\}
$$
follows by minimization, using a limit at $q=0<m$, and includes $m=0$. Consequently $L+kI=\inf_{y\ge0}\operatorname{Tr}B_k(y)\rho$.

A feasible $\pi$ in (3) gives $H_Z\le\operatorname{Tr}B_k(y)\rho$ by relative entropy. Conversely if that entropy inequality holds for fixed $y$ on all $\rho$, maximize $H_Z-\operatorname{Tr}B_k(y)\rho$ on the compact trace-one set. Every Walsh mass of an optimizer is positive since mixing with a small amount of the normalized identity would otherwise give an entropy gain of order $\epsilon\ln(1/\epsilon)$ against a linear cost. Let $\pi$ be the spectral law of the optimizer $\rho_*$. The one-sided derivative toward any $\rho$ gives
$$
   \operatorname{Tr}\big[(\sum_s\ln(1/\pi_s)P_s-B_k(y))\rho\big]
                 \le H(\pi)-\operatorname{Tr}B_k(y)\rho_*
                 \le0 .
$$
Testing rank-one matrices proves the order. Using all $y$ finishes (3).

## 3. The weaker trace test always passes

For **every** $k\ge1$ and $y\ge0$,
$$
                         \operatorname{Tr} e^{-B_k(y)}\le1.        \tag{4}
$$
The order in (3) implies this by eigenvalue comparison, but the converse fails.

Write $S(\rho)$ for the entropy of the eigenvalues. In fact
$$
                  S(\rho)+T\le A\le L+I                         \tag{5}
$$
where $T=n\ln2-H(X)$ and $A$ is defined in LOCAL (1). To see it, successively dephase each input bit, meaning set to zero the entries between its two possible values. Write $\sigma$ for the matrix just before step $i$ and $\mathscr D_i$ for this dephasing. Its entropy increase equals
$$
 S(\mathscr D_i\sigma)-S(\sigma)
        ={\rm KL}(\sigma\Vert\mathscr D_i\sigma).
$$
Indeed the second logarithm is block diagonal and dephasing preserves trace against it. Support inclusion follows from $\sigma\preceq2\mathscr D_i\sigma$. Now dephase both arguments in the input basis on all other bits and the Walsh basis on $i$. This can only decrease the divergence since dephasing is an average of conjugations by diagonal signs in the indicated basis, by joint convexity as in [the inverse integral proof](../matrix/SQUARES.md). The resulting laws are $(Z_i,X_{-i})$ and a uniform independent bit together with the same $X_{-i}$. The divergence is $\ln2-A_i$. Earlier input dephasings on other coordinates have no effect on these laws. Summing the increases gives $H(X)-S(\rho)\ge n\ln2-A$, proving (5).

In particular $S(\rho)\le\operatorname{Tr}B_k(y)\rho$. Apply this to $\rho=e^{-B_k(y)}/\operatorname{Tr}e^{-B_k(y)}$ to obtain (4). One cannot infer $H_Z\le\operatorname{Tr}B_k(y)\rho$. For example take $n=2$, $k=1$, the sign negative only at the origin and $y_e=0$ on the two changing edges, $y_e=2$ on the other two. Then $p$ is uniform on four labels and the matrix cost on that sign is $1+e^{-2}<2\ln2=H_Z$. Indeed $e^2>4$ and $\ln2>2/3$ by the positive series for $2\operatorname{atanh}(1/3)$. This rules out (3) for those data despite (4).

For comparison, (5) can also be attempted by conditioning on all other input bits and bounding the one-bit matrix entropy by $A_i$. Using just that bound on the entropy increases leaves an extra $H(X)-\sum_i H(X_i\mid X_{-i})$ on the right. The direct dephasing in the mixed basis above avoids that loss.
