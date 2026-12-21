# The second derivative under a random change of basis

Use nats throughout. A sign $f$ on fair bits has unit amplitude vector $2^{-n/2} f$ in the input basis. Its coordinates in the Walsh basis are $\widehat f(S)=\mathbb E f(x)\chi_S(x)$, with $\chi_S(x)=(-1)^{\sum_{i\in S}x_i}$ for $x_i\in\{0,1\}$. Use squared amplitudes as probabilities. Let
$$
 p_S=\widehat f(S)^2,\quad H(f)=-\sum_S p_S\ln p_S,\quad
 I_i=\sum_{S\ni i}p_S,\qquad I(f)=\sum_i I_i .
$$
By Parseval on the signed half-difference, $I_i$ is the probability that flipping bit $i$ changes the sign. In the undirected input cube every changing edge is counted at both endpoints and internal edges contribute zero. Zero probabilities contribute zero to entropy.

Call the input measurement $X$ and the frequency measurement $Z$. In frequency coordinates the matrix for switching to $X$ is
$$
             W=2^{-1/2}\begin{pmatrix}1&1\\1&-1\end{pmatrix}.
$$
These are two choices of orthonormal basis. No random vector giving both outcomes at the same coordinate is assumed. Choose $Z$ at each site independently with probability $t$ and $X$ otherwise. Define $F(t)$ as the mean Shannon entropy of the outcomes **given** the basis choices, with the linear term $n(1-t)\ln2$ subtracted. For a fixed set $R$ measured in $Z$, the input outcomes on the complement are independent uniform bits. Conditionally on these bits the other outcomes form the squared spectrum of the restricted sign, by the partial Walsh transform. Thus $F$ is exactly the expected restriction entropy of [FLOW](../splitting/FLOW.md), now in nats. In particular $F(0)=F'(0)=0$ and $F(1)=H(f)$. A one-bit sign has only one Walsh label.

## 1. Two free coordinates

For an ordered pair $i\ne j$ measure all other coordinates by the rule at $t$. For each string of outcomes the two remaining coordinates have an unnormalized real matrix $C=(c_{ab})_{a,b=0,1}$ in frequency coordinates. It is obtained by contracting the initial vector in the chosen bases. Its mass $m=\sum c_{ab}^2$ is the probability of those other outcomes and is independent of the two choices still to be made. Sum over the outcomes and average over the other basis choices, denoting the operation by $\mathcal A^{ij}_t$. All quantities inside this operation already include the mass $m$, with zero contribution at zero mass.

Define $J_{UV}(C)$, $U,V\in\{X,Z\}$, to be $m$ times the mutual information of the two outcomes with the probabilities $|(W_U C W_V^t)_{ab}|^2/m$, where $W_Z=\mathrm{Id}_2$ denotes the identity and $W_X=W$. Put
$$
 Q(C)=J_{ZX}(C)+J_{XZ}(C)-J_{ZZ}(C)-J_{XX}(C).
$$
Then
$$
 \boxed{\displaystyle
 F''(t)=\sum_{i\ne j}\mathcal A^{ij}_t Q(C),\qquad
 H(f)=\int_0^1(1-t)\sum_{i\ne j}\mathcal A^{ij}_t Q(C)\,dt .}       \tag{1}
$$
Differentiate the multilinear average first with respect to the two separate retention variables, then set all equal. The second derivative along the diagonal adds the mixed differences over **ordered** pairs. Each difference is the entropy at $ZZ$ plus that at $XX$ minus those at $ZX$ and $XZ$. In the chain rule the entropy of all other outcomes cancels. For the two remaining coordinates the marginal entropies also cancel since changing one basis preserves the marginal on the other coordinate. This proves the first identity. The initial conditions give the second by integration. No entropy derivative at a vanishing probability is needed.

## 2. Removing a bounded endpoint term

At one remaining coordinate $i$ with amplitudes $(a,b)$ in frequency coordinates and mass $w=a^2+b^2$ put
$$
    U(a,b)= w\left[\ln2-h_b\left(\frac{(a+b)^2}{2w}\right)\right],
$$
where $h_b$ is binary entropy. Put $U(0,0)=0$. Let $P(t)$ sum this cost over all choices of the remaining coordinate, averaging over basis choices on the others and summing over their outcomes. One has
$$
           P(0)=0,\qquad 0\le P(t)\le2I(f).
$$
At $t=0$ the spatial sign gives either $a=0$ or $b=0$. For the bound, $U\le2\min(a^2,b^2)$ by integrating $\operatorname{atanh} z\le z/\sqrt{1-z^2}$ from zero to $|2ab|/w$. The sum of $b^2$ is $I_i$ in every basis off $i$.

For a homogeneous cost $R(a,b)$ of degree two define
$$
 \delta R(C)=
   \sum_{v\text{ column of }C} R(v)-
   \sum_{v\text{ column of }CW}R(v),\qquad
 \mathcal D R(C)=\tfrac12[\delta R(C)+\delta R(C^t)] .
$$
Thus $P'(t)=\sum_{i\ne j}\mathcal A^{ij}_t\mathcal D U(C)$. The columns implement a measurement of $j$ with $i$ left over. Transposing gives the reversed order. The two marginal terms in the entropy of $X_i$ cancel, so
$$
             \delta U=J_{XZ}-J_{XX}.
$$
In particular (1) gives the exact identity
$$
 \boxed{\quad H(f)=2\int_0^1 P(t)\,dt+
       \int_0^1(1-t)\sum_{i\ne j}\mathcal A^{ij}_t
                        [J_{XX}(C)-J_{ZZ}(C)]\,dt .\quad}         \tag{2}
$$
This is integration by parts using $P(0)=0$. Therefore the second integral lies between $H(f)-4I(f)$ and $H(f)$ for every sign. Controlling it uniformly by $O(I)$ is equivalent to the universal upper bound. Its integrand can change sign.

For comparison the potential
$$
 R_*(a,b)=w h_b(b^2/w)+U(a,b)
$$
satisfies $\delta R_*=Q$ directly, by taking the difference of conditional entropies for $Z_i$ and for $X_i$. It is precisely the one-coordinate entropy increment including the linear correction. The ratio $R_*(1,b)/b^2$ diverges as $b$ tends to zero. [The local obstruction](OBSTRUCTION.md) shows why a uniformly bounded replacement in a table-by-table proof fails.

## 3. Endpoints and a check on factors

At $t=0$ the conditional spatial amplitudes on each face are four equal-magnitude signs. When their product is positive the face is a signed character and $Q=0$. With negative product each spatial row and column has an orthogonal partner. Both same-basis laws are uniform and each mixed-basis law has mutual information $\ln2$. This follows by reducing to the matrix $W/\sqrt2$ using signed coordinate flips in the spatial bases, or directly by the pair sums. Thus
$$
       F''(0)=2\ln2\sum_{i\ne j}
       \Pr_x[f(x)f(x^{\oplus i})f(x^{\oplus j})f(x^{\oplus i\oplus j})=-1].
$$
For the two-bit one-point sign, $F(t)=2(\ln2)t^2$ and $F''=4\ln2$. The integral of $J_{XX}-J_{ZZ}$ is zero in this example. The potential term supplies the whole entropy. Constants and characters have zero throughout, including the case of no available pair.
