# Repeated increases survive independent random biases

We test whether smoothing each restriction with arbitrary symmetric biases can justify summing positive increments only. The answer below is uniform over the laws for the entropy after subtracting the known single-parity cost. For a fixed mixture as in [BIASES](BIASES.md) the same conclusion holds for the raw curve.

Use [PARITY](PARITY.md) and nats. At every $q>0$ choose any independent symmetric laws with $\mathbb E(1-X_i^2)=q$ for every coordinate. Choices may differ between coordinates and vary arbitrarily with the sign, dimension and rate. Set
$$
                 B_f(q)=T_f(X)/q .
$$
In particular $B_f(1)=H(f)$. No regularity is required. Positive variation means the supremum over finite increasing lists of rates of the sum of the positive increments. Negative variation uses the drops.

**Theorem.** For every $m\ge1$ there is a quadratic sign on $n=2^{80m+1}$ bits with $I=n/2$ and $H\le2(\ln2)I$ such that, simultaneously for all these choices, positive variation on the dyadic rates divided by $I$ exceeds $m/600$. Negative variation divided by $I$ is at least $(m-1)/600$. For a fixed $\nu$ in BIASES use only rates $q=s q_0\le q_0$ and discard the finitely many larger intervals. The obstruction still diverges as $m$ grows, and adding $c_\nu I$ leaves all increments unchanged. This also holds for deterministic magnitudes $\sqrt{1-q}$ in the sense that the added term $\eta(1-q)I/q$ has total variation at most $I$.

## 1. Graph and low values

Use the [graph construction](../splitting/OSCILLATIONS.md) with $R=2^{80}$ and half-block lengths $L_j=R^j$ for $1\le j\le m$. The dimension is $2L_m$. In each consecutive block of length $2L_j$ connect every vertex of its first half to every vertex of its second half. Take $f(x)=(-1)^{\sum x_i x_k}$ over these edges in bit notation. The scales are edge-disjoint. A quadratic sign with adjacency matrix $A$ over $\mathbb F_2$ has spectral entropy $\operatorname{rank}(A)\ln2$ even after adding any affine term. Indeed the autocorrelation vanishes off the kernel and is a character there, so the squared spectrum is uniform on a coset of the annihilator. Every nonisolated vertex has influence $1/2$ because the derivative of the exponent is nonconstant affine.

At the low rate $s_j=2^{-16}/L_j$, [PARITY (1)](PARITY.md) gives
$$
   B_f(s_j)/n\le F_f(s_j)/(n s_j)
     \le(\ln2)\sum_k\min\{s_j L_k,1/(s_j L_k)\}<.00002 .         \tag{1}
$$
Each block of a given scale contributes rank two precisely when both halves are hit, with probability at most $\min(1,s_j^2 L_k^2)$. Use subadditivity of rank for the sum over scales. The sum is bounded by $(2^{-16}R+2^{16})/(R-1)$ before multiplying by $\ln2$.

## 2. One high rate

Fix $j$, let $L=L_j$, $q=t_j=64/L$, $h=n/L$ the number of length-$L$ halves and $\delta=2^{-24}$. By [PARITY (4)](PARITY.md) replace the biases by laws with probability of being live $p_i\le q/\delta$, paying at most
$$
               \epsilon_\delta q I=32\epsilon_\delta h<.0001h .  \tag{2}
$$
Here $\ln2<.694$. Reveal the live set and the signs at all other sites. The following argument is conditional on this information until taking the indicated averages. Each live site's remaining bias has second moment $1-q/p_i$.

Call a live vertex bad if incident to any smaller-scale edge with both ends live. Write $b$ for their number. A vertex has at most $\sum_{k<j}L_k\le L/(R-1)$ smaller-scale neighbors. Hence
$$
                   \mathbb E b\le n(q/\delta)^2 L/(R-1)
                                  =h\,2^{60}/(R-1)<.000002h .    \tag{3}
$$
No independence between the smaller-scale edges is needed. For each length-$L$ half put its good live vertices into at most two groups by the coefficient of their linear term in the restricted exponent, omitting empty groups. Give each bad vertex its own singleton group. The restricted sign is then a quadratic sign $g$ in the parities of these groups. Indeed all surviving smaller-scale edges are between bad vertices. At the current and larger scales each half interacts through its parity, and the linear terms are constant within each group. The logical variables have independent symmetric biases $V$ given by the products. [PARITY (5) and (6)](PARITY.md) apply.

## 3. Logical rank

By PARITY (1) we can compare $T_g(V)$ from below with the ordinary expected restriction entropy of $g$, subtracting at most $\sum_D\mathbb E a(V_D^2)$ over logical groups $D$, since each influence is at most one. For that ordinary restriction independently keep each group with probability $1-\mathbb E V_D^2$. These draws can be made by marking each live vertex independently with probability $q/p_i$ and keeping a group if it contains a mark. Unconditionally marks are independent with probability $q$.

In each half containing a mark on a good vertex choose one corresponding retained good group. Keep the principal submatrix on these representatives. Its current-scale matrix is a matching on the halves with some positions deleted. Its rank is at least $h-2u$ where $u$ is the number of unrepresented halves, since deleting a row and a column loses at most two ranks. There are no smaller-scale interactions on this submatrix. All larger scales together can lower the rank by at most $\sum_{k>j} n/L_k\le h/(R-1)$ by the rank triangle inequality, since each whole larger block contributes at most two. A half lacking a representative is unmarked or contains at least one bad vertex. Consequently
$$
  \mathbb E F_g((1-\mathbb E[V_D^2\mid\text{revealed}])_D)
       \ge (\ln2)\left[h-2he^{-64}-2\mathbb E b-h/(R-1)\right].    \tag{4}
$$
The left expectation includes the revealed information. The averaged entropy inside already includes the hard logical restriction. The fixed affine terms cannot affect this rank calculation.

## 4. Subtractions and conclusion

The penalty $a(y)=y(1-y)+\eta(y)$ is at most $.62$. For a half with no bad vertex, designate the nonempty group with **smaller** conditional second moment as primary, or use its only group if there is just one. If both are absent take primary penalty zero. The other group costs at most $.62$. When a primary group exists its conditional second moment is at most
$$
               \sqrt{P},\qquad P=\prod_{i\text{ live in the half}}(1-q/p_i).
$$
Indeed the product of the two second moments is $P$, treating a missing group as one. For a half containing bad vertices charge no primary penalty in this calculation and instead pay $.62$ for **each** group there. Define $Y$ to be the squared primary bias for this half or zero when no primary penalty is charged. Thus $\mathbb E Y\le\mathbb E\sqrt P\le\sqrt{\mathbb E P}=(1-q)^{L/2}\le e^{-32}$. Concavity and monotonicity near zero give $\mathbb E a(Y)\le a(e^{-32})\le33e^{-32}$. In a half with $b'>0$ bad vertices there are at most $2+b'\le1+2b'$ groups. Thus the full expected penalty is at most
$$
                       (.62+33e^{-32})h+1.24\,\mathbb E b .        \tag{5}
$$
Use (2)–(5) and $\ln2>.69$ to obtain $T_f(X)>.06h$ at the original laws, so $B_f(t_j)/n>.06/64$. Together with (1) this gives a rise greater than $I/600$ on each $[s_j,t_j]$ and a drop greater than $I/600$ from $t_{j+1}$ to $s_j$. These intervals alternate since $R>2^{22}$. This proves the theorem.

For the deterministic magnitude example the added coefficient $\eta(1-q)/q$ decreases from one to zero by concavity of $\eta$. For completely arbitrary varying laws no claim about **unsubtracted** positive variation follows from a bound on the size of the added term alone. The theorem concerns variation and leaves the signed difference between endpoints uncontrolled for general signs. On the examples themselves the final entropy ratio is uniformly bounded.
