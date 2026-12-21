# A product-bias variational problem with the zero-influence boundary resolved

Use independent signs $X_i$ with means $x_i\in[-1,1]$. A sign $f$ has multilinear extension $f(x)$, coefficients $b_S(x)=\partial_S f(x)$ and $u_i=1-x_i^2$, $u_S=\prod_{i\in S}u_i$. Put
$$
 \phi(b)=-b^2\ln b^2,\qquad
 p_S=u_S b_S^2,\qquad G=\sum_S u_S\phi(b_S),\qquad
 I=\sum_S |S|p_S=\sum_i u_i\pi_i ,
$$
where $\phi(0)=0$ and $\pi_i=\Pr(f(X_{-i},1)\ne f(X_{-i},-1))$. All logs are natural. The centered expansion $f(X)=\sum b_S\prod_{i\in S}(X_i-x_i)$ gives $\sum p_S=1$, and differentiating before squaring gives the formula for $I$ since the one-site derivative is a signed indicator. Ignore deterministic coordinates, substituting their fixed values first. These conventions agree at endpoints by continuity. We use $G,I$ on indicators too, by the formulas involving $b_S$. On arbitrary real tables $I$ means the squared derivative energy. For a sign
$$
              G=H(p)+\sum_{i:u_i>0}u_i\pi_i\ln u_i .
$$
In particular this is the raw entropy of [BIASES](../curvature/BIASES.md). At zero bias it is the requested Fourier entropy and $I$ counts changing edges at both endpoints.

Let $K_n$ be the supremum of $G/I$ for all signs in up to $n$ variables and all product biases with $I>0$. Let $C_n$ be the fair version. Set $K_0=0$. Then
$$
       C_n\le K_n\le C_n+6.4+\ln4 .                                \tag{1}
$$
Indeed, on nondegenerate inputs, the quantity of [HALVES (1)](../sampling/HALVES.md) subtracts from $H(p)$ the sum of $u_i\pi_i k(t_i)$ with $t_i=(1+x_i)/2$ and $k(t)=(1-2t)\ln((1-t)/t)$. This follows by weighting the binary law by its squared normalized centered character, which interchanges the probabilities. The difference to the present $G$ adds $\sum_i u_i\pi_i(\ln4-2h(t_i))$ using $\ln u_i+k(t_i)=\ln4-2h(t_i)$ with $h$ binary entropy. This proves (1). No bound on $C_n$ independent of $n$ is used.

**Boundary theorem.** In fixed dimension $n$, any sequence with $0<I\to0$ satisfies
$$
       \boxed{\displaystyle\limsup G/I\le
             \max\{K_{n-1},\ 1+\ln4+1/e\}.}                       \tag{2}
$$
In particular if $K_n$ exceeds the right side it is attained on a nonconstant sign at a fully interior bias, and every input is essential. This prevents the search for large ratios at new records from escaping merely by letting the influence go to zero. The statement is for each finite $n$. No uniform convergence rate in $n$ is asserted.

## 1. Simultaneously rare directions

Pass to a subsequence realizing the upper limit, with one fixed sign and convergent biases, using finiteness of the sign set. Delete any coordinates fixed throughout the subsequence, after choosing their values consistently. Let $D$ be the remaining coordinates tending to endpoints and $J$ the rest. The limiting law on $J$ has full support. Negating coordinates if necessary write $\delta_j=\Pr(X_j=-1)\to0$ on $D$, with each $\delta_j>0$. Since $I\to0$ the section with no negative sites in $D$ is constant. Negate $f$ if needed to make it $1$. In particular $D$ cannot be empty for a nonconstant remaining sign. Write
$$
          f=1-2\sum_{A\subseteq D}\mathbf1_{\{X_D^-=A\}} g_A(X_J),
$$
where $X_D^-$ denotes the set of negative sites in $D$, $g_A$ are indicators and $g_\emptyset=0$. Take the inclusion-minimal sets with $g_A\ne0$ to form $\mathcal M$. Put
$$
 \delta_A=\prod_{j\in A}\delta_j,\quad
 \Delta=\sum_{A\in\mathcal M}\delta_A,\quad
       m_A=\mathbb E g_A,\quad r_A=|A|.
$$
Each $m_A$ in the sum stays bounded below by a positive number for this sequence. All terms on $J$ may use its current biases. In particular $\Pr(f=-1)=\sum_{\mathcal M}\delta_A m_A+o(\Delta)$ because every nonminimal active set strictly contains a minimal one. We claim
$$
 \begin{aligned}
 G&=4\sum_{A\in\mathcal M}\delta_A
       [G(g_A)+m_A(1+(r_A-1)\ln4)]+o(\Delta),\\
 I&=4\sum_{A\in\mathcal M}\delta_A
       [I(g_A)+r_A m_A]+o(\Delta).                              \tag{3}
 \end{aligned}
$$
The site probabilities need not tend to zero at comparable rates.

For $S\subseteq D$, $U\subseteq J$ and $S\cup U\ne\emptyset$, the coefficient $b_{S\cup U}$ is
$$
   -2^{1-|S|}\sum_A(-1)^{|S\cap A|}
       \delta_{A\setminus S}\prod_{j\in D\setminus(A\cup S)}
                   (1-\delta_j)\, b_U(g_A).
$$
For $S\in\mathcal M$ only $A=S$ contributes to the leading coefficient. Since $u_S=(4^{|S|}+o(1))\delta_S$, the entropy contribution from this $S$ is
$4\delta_S[G(g_S)+(|S|-1)m_S\ln4]+o(\delta_S)$ by continuity and Parseval. Its energy is the corresponding term of (3).

For all other $S$ and nonempty $S\cup U$, use $t^2+|\phi(t)|=O(|t|^{3/2})$ on a bounded interval and the finite number of summands. The weighted contributions are bounded by a dimension-dependent multiple of
$$
             \sum_{A:g_A\ne0}\delta_S\,\delta_{A\setminus S}^{3/2}.
$$
If $A\not\subseteq S$ this summand is at most $\delta_A\delta_{A\setminus S}^{1/2}=o(\Delta)$. If $A\subseteq S$, then $S$ strictly contains a minimal set, giving $\delta_S=o(\Delta)$. Finally $b_\emptyset=1-2\Pr(f=-1)$, so its entropy contributes $4\Pr(f=-1)+o(\Delta)$ and it has zero energy. This proves (3).

## 2. Reducing the coefficients to signs

For any one of these indicators $g$ on $J$, write $m=\mathbb E g$, $F=1-2g$. Then $I(F)=4I(g)$ and
$$
          4G(g)=G(F)-\phi(1-2m)+4\phi(m)+4m(1-m)\ln4 .
$$
Indeed only the constant coefficient needs separate treatment. By the sign definition and $\phi(1-2m)\ge0$,
$$
       G(g)\le K_{n-1} I(g)+m[(1-m)\ln4-2m\ln m]
              \le K_{n-1} I(g)+m(\ln4+1/e).
$$
The maximum of the bracket is at $m=1/(2e)$. This covers $g=1$ as well. Inserting in (3) and using $r_A\ge1$ proves (2), since the leading denominator is bounded below by a positive multiple of $\Delta$.

## 3. Attainment and scope

If $K_n$ exceeds the boundary in (2), take a maximizing sequence. Compactness supplies a limit and (2) forces its denominator to be positive. Any remaining endpoint, inessential input or lower-dimensional choice would give at most $K_{n-1}$. Thus every such strict record has an interior maximizer using all $n$ inputs.

In particular unbounded fair ratios would force arbitrarily large strict records of this type by (1). Conversely an absolute bound at these interior maxima bounds all fair ratios by induction with the floor $1+\ln4+1/e$. This conclusion is a reduction to a class of actual optimizers. No attainment of a maximum over all dimensions and no absolute upper bound for the interior maxima is implied.
