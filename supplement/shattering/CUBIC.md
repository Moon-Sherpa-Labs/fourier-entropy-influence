# Oscillations after removing all equal-magnitude pairs

The earlier [quadratic example](../splitting/OSCILLATIONS.md) has only equal or deterministic conditional pairs. A natural correction makes its entire curve vanish. The following cubic signs rule out summing just the rises even **after** that correction. This construction concerns an auxiliary functional. Its final FEI ratios are bounded.

## 1. Removing the fair cases exactly

Use nats and $L=\ln2$. In each coordinate $i$ and at every pair of labels $T,T+i$ put $w=p_T+p_{T+i}$, $u=p_{T+i}/w$, skipping zero weights. Define
$$
 b(u)=h(u)-\psi(u),\qquad
 \psi(u)=L-h(1/2+\sqrt{u(1-u)}),\qquad
 T(g)=\sum_{i,T} w b(u).
$$
Here $h$ is binary entropy. The summation index $T$ denotes a set and $T(g)$ is the displayed scalar. We have $b\ge0$, vanishing precisely at $0,1/2,1$. Indeed
$L-h((1+x)/2)=\sum_{k\ge1}x^{2k}/[2k(2k-1)]\le L x^2$ on $[-1,1]$, strictly for $0<|x|<1$. Thus $h(u)\ge4L u(1-u)\ge\psi(u)$. Also
$$
         b(u)\ge m/4,\qquad m=\min(u,1-u)\le1/5.                  \tag{1}
$$
For $m>0$, $h(m)\ge m(\ln5+1-m)$, $\ln5=2\ln2+\ln(5/4)>4/3+1/5$, and $\psi(u)\le2m$ as in [RESTRICTIONS](RESTRICTIONS.md).

Let $J(g)$ be the mean over uniform permutations of the input and label mutual information for a **fixed** order in [HISTORIES §1](HISTORIES.md). Set
$$
      R(g)=H(g)-2J(g),\qquad
      B_f(t)=\mathbb E R(f_t)/t,\quad B_f(0)=0 ,
$$
where $f_t$ is the actual restriction with each site retained independently with probability $t$, all other inputs independent and fair. Then
$$
 \begin{split}
  0\le R(g)\le H(g)&\le R(g)+4I(g),\\
  \mathbb E R(f_t)&=\int_0^t\mathbb E T(f_u)\,\frac{du}{u} .      \tag{2}
 \end{split}
$$
Indeed in the joint deletion experiment the expected loss of entropy at a chosen site is the sum of $w[h(u)+\psi(u)]$ there, while that site's contribution to $J$ is the sum of $w\psi(u)$. After that step the remaining sites are again in a uniform order and the child law is that of the actual restricted sign. Hence for $l\ge1$ free sites, $lR(g)-\sum_i\mathbb E_i R(g|i)=T(g)$. Induction gives nonnegativity and $J\le2I$ was proved in HISTORIES. Differentiate the subset average by giving each site its own retention probability and then setting them equal, exactly as in [FLOW](../splitting/FLOW.md). This gives $t(d/dt)\mathbb E R(f_t)=\mathbb E T(f_t)$. The zero-site term is zero, proving (2). A sign on one site also has $R=0$, so $B_f$ extends continuously. All signs with affine uniform spectra on every restriction, in particular all quadratic signs, have $B_f=0$ throughout.

## 2. A pair of three-site factors protected against a common parity

Write $a$ for the sign on three bits negative only at zero, $P$ for their full parity, and $X,Y$ for two disjoint triples. Consider **any** sign of the form
$$
 a(X)a(Y)\left[A(Z)+P(X)P(Y)B(Z)\right]                          \tag{3}
$$
up to multiplication by a character and constant sign, with $Z$ all other bits. The contribution of even just the first direction of $X$ to $T$ is at least $1/512$. A character only permutes the frequency edges and possibly reverses their orientation, which leaves $b$ unchanged.

To prove the bound fix any outside frequency with coefficients $\alpha,\beta$ of $A,B$. Write $v$ for the vector $(3,-1,\ldots,-1)/4$ of Walsh coefficients of $a$, and $\bar v$ for its translate by full parity. The array at this outside frequency is
$\alpha v\otimes v+\beta\bar v\otimes\bar v$. If $|\alpha|\ge|\beta|$ and $\alpha\ne0$, take the frequency on $Y$ to be empty. The remaining vector is $\lambda v+\mu\bar v$ with $\lambda=3\alpha/4,\ \mu=-\beta/4$. On the first edge out of zero the amplitudes are
$$
                    (3\lambda-\mu)/4,\qquad-(\lambda+\mu)/4 .
$$
Since $|\mu|\le|\lambda|/3$, the ratio in absolute value is at least two and the smaller amplitude has magnitude at least $|\alpha|/8$. By (1) this edge contributes at least $\alpha^2/256\ge(\alpha^2+\beta^2)/512$. When $|\beta|>|\alpha|$ take the all-ones frequency on $Y$ and the edge out of the all-ones frequency of $X$, interchanging the two vectors. Zero pairs cost nothing. Summing gives the claim because $A^2+B^2=1$ pointwise by averaging the square in (3) over both parities.

The second triple matters. With only one triple, the choices of coefficients $\alpha=\beta$ and $\alpha=-\beta$ both leave no unbalanced nonzero adjacent pair. The two possible translations can cancel exactly. The proof above accommodates every relative sign and magnitude.

## 3. A sign on many scales

Let $M=2^{100}$, $K=2^{42}$, $b_j=M^j$ for $1\le j\le m$, $n=2b_m$. Partition consecutive sites into blocks of size $b_j$ at each scale. In each block use four equal consecutive quarters. Add to a binary polynomial the product of the three parities written as binary linear forms (sums modulo two) on the first three quarters. The fourth quarter is unused at this scale. Let $f$ be $(-1)$ raised to the resulting sum over all blocks and scales.

Every site in a first, second or third quarter at the largest scale has influence at least $1/4$. Its derivative in the exponent contains the product of one chosen bit in each of the other two active quarters with coefficient one. No smaller block crosses those quarters. Fix everything else, and the two-bit polynomial with this product and arbitrary affine terms is one on an odd number of the four inputs. Consequently
$$
             3n/16\le I(f)\le n,\qquad H(f)/I(f)\le (16/3)L .
$$
These very large examples require no enumeration.

Use $t_j=4/b_j$ and $s_j=1/(K b_j)$. We claim
$$
                 B_f(t_j)\ge 2^{-35}n,\qquad B_f(s_j)<2^{-39}n .   \tag{4}
$$
**Lower estimate.** Pair consecutive scale-$j$ blocks within the partition. Each pair lies in the same quarter at every larger scale because $M$ is divisible by eight. At any $u\in[2/b_j,4/b_j]$ call a block good when exactly one site survives in each of the first three quarters and none in the fourth. With $q=b_j/4$ its probability is
$$
        (qu)^3(1-u)^{4q-3}\ge(1/8)(1-1/q)^{4q}\ge2^{-11}.
$$
Here $(1-1/q)^q\ge1/4$ for $q\ge2$ by differentiation, since $\ln(1-1/q)+1/(q-1)\ge0$. Two paired blocks are simultaneously good with probability at least $2^{-22}$.

For a good pair, the current-scale factors are two three-site signs exceptional at one input each. Translate their inputs to put the exceptions at zero. Translation changes only Walsh signs and preserves the pair statistic. Smaller blocks inside either good block see at most one surviving site each and contribute only an affine exponent. All larger blocks see the six sites only through their **combined** parity, since these blocks lie within one quarter of each larger block. The remaining sign is therefore of form (3) up to a character, for every outside fixing. Each good pair gives at least $1/512$ on a distinct direction of the first triple. With $n/(2b_j)$ pairs,
$$
                \mathbb E T(f_u)\ge n/(2^{32}b_j).
$$
Integrate over this interval in (2), divide by $t_j$ and use $\ln 2>1/2$. This proves the lower estimate in (4).

**Upper estimate.** For each restricted sign ignore linear and constant terms by character translation. A block with fewer than two surviving sites contributes no further terms. Each other block contributes a function of at most three parity bits. Its entire product over blocks therefore has support inside the span of all those frequency vectors, by expanding functions of parities and multiplying characters. If there are $Z$ such blocks, $R\le H\le3L Z$. At $s=s_j$ each block of size $b_i$ has probability at most $\binom{b_i}{2}s^2$ of having at least two surviving sites, by counting pairs. Use this for $i\le j$ and probability one for the rest. Geometric summation yields
$$
       B_f(s)\le3Ln\left[\frac{M}{2K(M-1)}
                        +\frac{K}{M-1}\right]<2^{-39}n.
$$
This completes (4).

## 4. Consequence for a possible proof

The intervals $[s_j,t_j]$ are disjoint with dyadic endpoints since $4K<M$. Summing the positive increments of $B_f$ on the dyadic grid gives more than $m n/2^{36}$. The negative variation is also greater than $(m-1)n/2^{36}$ when $m\ge2$, by comparing $t_{j+1}$ with $s_j$. Thus no universal multiple of $I$ bounds either variation. By (2), uniform control of the **terminal** $R$ per influence would suffice for FEI. Removing all deterministic and fair conditional pairs resolves the earlier quadratic obstruction pointwise, but taking positive increments of the remaining normalized curve still fails.

The enormous scale separation keeps the proof elementary. The [small tests](cubic_checks.py) check the two-factor algebra, the deletion identity and the constants. They do not construct the large signs.

## 5. Keeping only arbitrarily unbalanced pairs

In fact fix **any finite** $c\ge1$ and set $b_c(u)=[h(u)-c\psi(u)]_+$. Define $T_c$ by using $b_c$ in place of $b$, and $R_c$ to be the sum along a uniform deletion order of the mean pair contributions at the sites actually deleted. Equivalently $R_c$ is zero in dimension zero and satisfies $lR_c(g)-\sum_i\mathbb E_i R_c(g|i)=T_c(g)$. With $B_{c,f}(t)=\mathbb E R_c(f_t)/t$ one has the same integral in (2), and
$$
                  0\le R_c\le H\le R_c+2(1+c)I .
$$
Indeed $h+\psi-b_c$ lies between zero and $(1+c)\psi$ in both branches of the positive part. For any fixed $\epsilon>0$ with $\epsilon<1/2$ one can choose $c$ large enough that the score vanishes throughout $[\epsilon,1-\epsilon]$ by continuity and positivity of $\psi$ there.

**Claim.** For each fixed $c$, both variations of $B_{c,f}$ on the dyadic grid per unit influence are unbounded, even for signs with $H/I\le\ln2$.

Choose $k\ge3$ so large that $\ln(1+(D-2)^2)\ge2c+1$ for $D=2^{k-1}$. Use a power of two $Q\ge k$. In §2 replace the triples by $k$-sets. Their exceptional signs have coefficient vectors $v=(D-1,-1,\ldots,-1)/D$ with the same translation rule. If $|\alpha|\ge|\beta|$ take the other frequency zero again. Then $\lambda=(D-1)\alpha/D$ and $\mu=-\beta/D$. The two amplitudes are $((D-1)\lambda-\mu)/D$ and $-(\lambda+\mu)/D$. The smaller has magnitude at least $|\alpha|/(2D)$ and the ratio is at least
$$
          \frac{(D-1)^2-1}{(D-1)+1}=D-2.
$$
At the smaller relative weight $p$ this implies $h(p)\ge p\ln(1/p)\ge(2c+1)p$ and $\psi(p)\le2p$. The other case again interchanges the vectors. Summing the lower bound on the smaller squares over outside frequencies gives a contribution at least $1/(8D^2)$ on that one direction.

Use the same construction, with each block split into $Q$ groups, taking the product of the binary sums of the first $k$ groups. Still take $b_j=M^j$ and $n=2b_m$. Use powers of two $K,M$ chosen below, with $M$ divisible by $2Q$. At $t_j=Q/b_j$ and $u\in[t_j/2,t_j]$, requiring one survivor in each of the first $k$ groups and none elsewhere costs probability at least $2^{-k-2Q}$ by the earlier computation with $q=b_j/Q$. All smaller factors are affine on this event in a given block and every larger one sees a good pair just through the shared parity. Thus
$$
            B_{c,f}(t_j)\ge \alpha_0 n,\qquad
       \alpha_0=\frac{2^{-2k-4Q}}{32QD^2} .
$$
Indeed the paired event has probability at least $2^{-2k-4Q}$, there are $n/(2b_j)$ pairs, and integration gains $\ln2>1/2$ before dividing by $t_j$. At $s_j=1/(K b_j)$ the upper bound in §3 is valid with $3L$ replaced by $k L$. Choose $K>4k/\alpha_0$ then $M>1+4kK/\alpha_0$ with $M>QK$ and the divisibility above. The upper bound is then below $\alpha_0 n/2$ since $M/(2(M-1))\le1$. The disjoint intervals give arbitrarily many rises and falls of at least $\alpha_0 n/2$.

Finally multiply by a parity on $n$ fresh inputs. It contributes zero to every $T_c$ and $R_c$ since its label is deterministic and its restriction remains a character up to sign. More generally the integral of the summed $T_c$ is additive on independent products by (2) and the product spectrum. Hence the whole curve is unchanged. Influence lies between $n$ and $2n$ and entropy is at most the original $n\ln2$. This proves the claim. The constants depend on $c$ but the number of scales can grow without limit. No conclusion is made for a cutoff that grows with the dimension.
