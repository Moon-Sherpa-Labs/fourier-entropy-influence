# Rigidity of averaged one-bit restriction potentials

**Scope.** This is a limitation of a proposed induction for the universal entropy bound. It concerns a particular averaging inequality required on **every** Boolean sign. It does not cover a comparison proved only at an extremizer, an adaptively chosen coordinate, or a nonlinear term involving more of the joint Fourier law. It does not disprove the Fourier entropy-influence conjecture. The proofs are for review. No novelty claim or independent verification is intended.

## 1. The precise statement

Use the uniform bit cube and characters $\chi_S(x)=(-1)^{S\cdot x}$. Let $p(v)=\widehat f(v)^2$ be the Fourier probability law of a sign $f$ on $n$ bits. Write $H=H(p)$ in bits and $I=\mathbb E_p|v|$. Put $I_i=\Pr_p(v_i=1)$. Write $f|j$ for the sign obtained by fixing bit $j$ to one of its two values, chosen uniformly. Define
$$
 \mathcal L F(f)=(n-1)F(f)-\sum_{j=1}^n\mathbb E F(f|j).
$$
In particular $\mathcal L I=0$. If $\mathcal L F\le0$ on every sign and $F\le C I$ in dimension one, induction gives the same upper bound in every dimension.

Fix real $a$ and a continuous function $P$ on nonnegative pairs, homogeneous of degree two, with no symmetry assumption. Put
$$
 P_i(f)=\sum_{v_i=0}P(|\widehat f(v)|,|\widehat f(v+e_i)|),
 \qquad F_0(f)=a H(f)+\sum_i P_i(f).
$$
Indices are binary vectors and addition is modulo two. Let $k_n$ be any sequence with $0\le k_n\le n$ and $k_n/n\to0$. Allow an arbitrary real correction $R_n$ depending on all the labeled marginals of $p$ on at most $k_n$ bits, jointly. At the collection of completely uniform marginals assume $R_n\ge-B n$ for one finite $B$. It is enough that this lower bound hold for all large $n$.

**Theorem.** If
$$
 \mathcal L(F_0+R)(f)\le0\qquad\text{for all }n\ge2\text{ and all signs }f,
 \tag{1}
$$
then
$$
 \boxed{a=0,\qquad P(x,y)=P(1,0)x^2+P(0,1)y^2.}
$$
Thus even an asymmetric continuous pair term reduces to terms determined by one-bit marginals. No nonlinear pair term or nonzero multiple of full Shannon entropy survives (1).

**Why test this form?** For $P_{\rm e}(x,y)=(x^2+y^2)h_2(y^2/(x^2+y^2))$ with value zero at the origin, $\sum_i P_{{\rm e},i}=H-D$ where $D$ is the dual total correlation. At a maximizer of $H/I$ in a dimension, $D\le(2/\ln2)I$ by [the restriction argument](../upper/RELAXATION.md). Thus it would suffice to bound this sum by a constant times $I$. A hoped-for argument was to find a modified pair potential, possibly adding a multiple of $H$ and a correction of size $O(I)$, with (1) and an adequate lower bound at those maximizers. The theorem shows a difficulty with requiring (1) on all signs. A function of the low-order marginals alone would still need to be compared to the entropy. The theorem does not rule out such a comparison.

Subtract $P(1,0)x^2+P(0,1)y^2$ in the proof. These terms sum to a linear combination of $n$ and $I$ and both have zero $\mathcal L$. From now on $P$ vanishes on the axes. Write $p_* =P(1,1)/2$.

## 2. Eliminating the unknown correction

Let $r_n$ be $1/n$ times the value of $R_n$ on uniform marginals. At a sign with uniform marginals up to $k_n$ whose every restriction has uniform marginals up to $k_{n-1}$, (1) implies
$$
 r_n-r_{n-1}\le-\frac{\mathcal L F_0(f)}{n(n-1)}. \tag{2}
$$
We will repeatedly use the following test. If for **every sufficiently large** $n$ there is such a sign with $\mathcal L F_0(f)\ge c n$ for one fixed $c>0$, (2) forces $r_n\to-\infty$ by divergence of the harmonic series. This contradicts the lower bound. Finding a witness in a single dimension would not suffice.

The operator $\mathcal L F_0$ adds on products over disjoint blocks. Indeed $H$ adds by independence and the pair sums add by homogeneity and Parseval. On restriction the unaffected blocks keep their values. The same property is **not** assumed of $R$.

## 3. Flat quadratic examples force $p_*=a=0$

For $m\ge2$ consider $b_m(x)=(-1)^{\sum_{i<j}x_i x_j}$. If $m$ is even, the spectrum is flat on all $2^m$ labels. If $m$ is odd it is flat on one parity class. Indeed the Fourier transform of the squared spectrum is the correlation $\mathbb E_x b_m(x)b_m(x+t)$. The linear part of the exponent in $x$ is $(\sum_i t_i)\mathbf1+t$, which vanishes only at zero and, in odd dimension, at $\mathbf1$. This proves the description by inversion. Fixing a bit gives $b_{m-1}$ times a character, which can translate the spectral support. The following quantities are the same for either outcome.

For even $m$ we have $H=m$ and $\sum_i P_i=m p_*$. For odd $m$ we have $H=m-1$ and $\sum_i P_i=0$ because neighboring Fourier labels cannot both be present. Consequently
$$
 \mathcal L H(b_m)=
 \begin{cases}m&m\ \text{even},\\ -(m-1)&m\ \text{odd},\end{cases}
\quad
 \mathcal L\sum_iP_i(b_m)=
 \begin{cases}m(m-1)p_*&m\ \text{even},\\ -m(m-1)p_*&m\ \text{odd}.\end{cases}
$$
All input and restricted spectral marginals through order $m-2$ are uniform.

Let $q=\max(1,k_n,k_{n-1})=o(n)$. Take a product of two such signs with one block of size $m=n-O(q+1)$ of either desired parity and the other of size $q+3$ or $q+4$, chosen to give that parity. Both blocks and every restriction meet (2). If $p_*\ne0$, choose the parity making the quadratic term positive. This gives a positive contribution of order $n^2$ against $O(n)+o(n^2)$, violating (2) for all large $n$. Hence $p_*=0$. Now if $a\ne0$, choose the parity giving a positive linear term of order $n$ against $o(n)$. The same argument forces $a=0$.

## 4. A lift preserving the needed small marginals

Start with a sign $g$ on a fixed number $m$ of bits with Fourier amplitudes $c_s$. Replace each bit $h$ by a block of $L_h=1+d_h$ bits with $d_h$ positive and even. One optional bit may be left as a singleton, provided $I_h(g)=1/2$ there. For a spectral block $v=(v_0,\ldots,v_d)$ introduce linear coordinates
$$
 s_h=\sum_{\ell=0}^d v_\ell,\qquad
 u_\ell=v_\ell+v_0\quad(1\le\ell\le d).
$$
This is invertible since $L_h$ is odd. A singleton simply has $s_h=v_0$ and no $u$.

Partition each nonsingleton block's $d$ auxiliary coordinates into chunks of even sizes at least $q+2$. Set $Q(u)$ equal to the sum of the complete quadratic forms of Section 3 on those chunks, over all blocks. Let $D=\sum_h d_h$. Define the new Fourier amplitudes
$$
 A(v)=2^{-D/2}(-1)^{Q(u)}c_s. \tag{3}
$$
They are the amplitudes of a genuine Boolean sign. In coordinates $(s,u)$ they are the tensor product of the Fourier vector of $g$ with flat quadratic phase vectors. The inverse Fourier transform of $2^{-b/2}b_b$ takes values $\pm1$ on an even chunk of length $b$ by flatness. An invertible linear substitution of the frequency labels acts by the inverse transpose substitution on input, preserving sign values.

**Uniform marginals.** Given $s$, the blocks are independent and uniform with prescribed parities. Testing at most $q$ coordinates cannot see those parities in any nonsingleton block. A possible singleton is unbiased by hypothesis. Thus the lifted law has uniform marginals through order $q$.

**After restriction.** For a bit $j$ of block $h$, write the two amplitudes in a Fourier pair as $A(v),A(v+e_j)$ with $v_j=0$. Write $\theta_j(v)=(-1)^{Q(u(v+e_j))+Q(u(v))}$. The new squared coefficients are
$$
 2^{-D}\left(c_s^2+c_{s+e_h}^2
       \ \pm\ 2\theta_j(v)c_s c_{s+e_h}\right). \tag{4}
$$
The two expressions in $c$ are independent of $s_h$. For a nonsingleton restriction the first term therefore has uniform small marginals, by the same argument as above with the label bit $s_h$ forgotten. For $j>0$, $\theta_j$ is a sign times the character on all the other bits of its chunk together with bit zero. For $j=0$ it is a sign times the character on all $d$ remaining block bits, because the chunks have even sizes. In either case its support has size greater than $q$ in the restricted block. Averaging over untested bits kills the cross term for every marginal of size at most $q$. If a singleton is restricted, the result is the same lift of $g|h$ with no singleton, which also has uniform small marginals.

**Interaction count.** In the same block, flipping another bit $\ell\ne j$ changes $\theta_j$ only if $\ell$ and $j$ belong to the same chunk or one is bit zero. If all chunk sizes are $O(q+1)$, there are only $O(L_h(q+1))$ exceptional ordered pairs. For different blocks $\theta_j$ never changes on flipping $\ell$.

## 5. Pair contributions in the lift

Write
$$
 B_{\ell j}(F)=P_\ell(F)-\mathbb E P_\ell(F|j)\quad(\ell\ne j),
 \qquad \mathcal L\sum_iP_i(F)=\sum_{\ell\ne j}B_{\ell j}(F),
$$
using original names for remaining coordinates. Each term is bounded by $2\max_{x^2+y^2=1}|P(x,y)|$ in the nonnegative quadrant by homogeneity. We first work with the symmetric part $P^+(x,y)=(P(x,y)+P(y,x))/2$. In fact multiplying a sign by a character translates all its spectral labels and also translates the remaining labels on every restriction, up to a harmless global sign. Averaging over all translations gives precisely the comparison for $P^+$, leaving uniform marginal data unchanged. Thus a positive average defect yields an actual translate with at least that defect.

For the symmetric part there are three useful identities. Write $P^+_h$ for the corresponding pair sum on raw bit $h$ of $g$, and let $F$ be the lifted sign.

* For $\ell$ in block $h$, $P^+_\ell(F)=P^+_h(g)$. Every raw pair appears with the same product of multiplicity and squared normalization, since flipping $\ell$ toggles the parity of that block. Symmetry makes the orientation irrelevant. More explicitly, over the $2^{D+1}$ labels of the two parity fibers in one raw pair, exactly $2^D$ have $v_\ell=0$.
* For $j$ in a different block $b$, $\mathbb E P^+_\ell(F|j)=\mathbb E P^+_h(g|b)$. Indeed the two amplitudes in an $\ell$-pair after restriction have, in absolute value, the common factor $2^{-D/2}$ times the two raw combinations $|c_s\pm\theta_j c_{s+e_b}|$ and $|c_{s+e_h}\pm\theta_j c_{s+e_h+e_b}|$. They use the same $\theta_j$. Averaging the restriction sign removes it, and interchanging the two entries being combined does not change the absolute values. For each raw pair after restriction there are $2^D$ such pairs, by counting labels with $v_j=v_\ell=0$ among the four original parity fibers. The same identity holds for **any** $P$ when $\ell$ is a singleton because its orientation is then exactly the raw one.
* For $\ell,j$ in the same block outside the exceptional pairs of Section 4, the two combinations have equal magnitude because flipping $\ell$ interchanges the two raw entries and leaves $\theta_j$ unchanged. Thus $P^+_\ell(F|j)=0$ since $P(1,1)=0$.

To fit every sufficiently large dimension, put $b_0$ equal to the smallest even integer at least $q+2$. Each small masked block uses one chunk of size $b_0$. One or two designated large blocks divide the remaining available space into nearly equal parts using as many whole chunks of size $b_0$ as possible. Reserve a padding block of at least $q+2$ coordinates and give it the leftover coordinates, so its size is $O(q+1)$. All large blocks then have order $n$ and the total number of coordinates outside them is $O_m(q+1)=o(n)$. On the padding block use the complete quadratic sign of Section 3, whose defect is zero now that $a=p_*=0$.

## 6. Forcing the symmetric part to vanish

If $P^+$ is nonzero, choose a finite raw sign $g$ and direction $h$ with $P^+_h(g)=\beta\ne0$. To justify the choice, let $g(0,y)=1$ and $g(1,y)=v(y)$ where $v$ is a sign of dyadic mean $t\in[0,1]$. In the pair sum for the first bit all nonempty $y$ labels give equal magnitudes. The only contribution is
$$
 \beta=P^+((1+t)/2,(1-t)/2).
$$
These pairs, up to positive scaling and reversal, are dense in all directions in the nonnegative quadrant. Continuity and homogeneity prove the assertion.

If $\beta>0$, lift $h$ as the unique large block. In the sum of ordered defects for $P^+$, all but $o(n^2)$ of the within-block pairs contribute exactly $\beta$ by Section 5. All other pairs are bounded in absolute value by a constant. The resulting positive quadratic growth contradicts (2).

If $\beta<0$, first replace raw bit $h$ by the parity of two new bits. The resulting sign has Fourier labels in which those bits agree, so both new pair sums vanish. Restricting one of the two raw bits gives $g$ or its input translate on the other bit, with pair sum $\beta$. Make these two bits the two large blocks. Each cross pair now contributes $-\beta>0$, by the second identity of Section 5. Nonexceptional within-block pairs contribute zero. All other pairs cost $o(n^2)$ in total. This again contradicts (2). We conclude $P^+\equiv0$.

## 7. Forcing the antisymmetric part to vanish

Now $P(x,y)=-P(y,x)$. Suppose $P$ is nonzero. There is a sign $v(y)$ with a dyadic mean $t\in[0,1]$ such that $P(1,t)\ne0$, again by continuity and homogeneity. Use raw bits $i,j$ and further bits $y$, and define
$$
 g(i,0,y)=1,\qquad g(i,1,y)=(-1)^i v(y).
$$
Then $I_i(g)=1/2$, and both restrictions of $j$ give zero $i$-pair sum because $i$ is either absent or always present. Before restriction, for either Fourier label on $j$ the two coefficients on $i$ at label $T$ of $y$ have magnitudes $\frac12\mathbf1_{\{T=\varnothing\}}$ and $\frac12|\widehat v(T)|$. Hence
$$
 P_i(g)=P(1,t)/2\ne0.
$$
Leave $i$ as the unmasked singleton and make $j$ the only large block, masking the $y$ bits in small blocks. For any choice of the original sign, averaging its translates over all spectral bits **except** $i$ cancels the contribution of every pair sum with first index other than $i$ in the defect. This follows by pairing opposite orientations, both before and after each restriction. The contribution with first index $i$ is invariant under those shifts. One can also choose to translate bit $i$ at the outset to make this contribution positive on the large block. All uniform marginal hypotheses survive.

By the cross-block identity of Section 5, each restriction of a bit of the large block contributes $|P(1,t)|/2$ to the averaged defect with first index $i$. There are $n-o(n)$ such directions. The other contributions with first index $i$ total $o(n)$ in absolute value. This gives positive linear growth at every sufficiently large $n$, contradicting (2). Thus $P=0$ after the axis subtraction, completing the theorem.

## 8. A short special case and the remaining gap

When $R=0$ and $a=0$, there is a shorter obstruction for symmetric $P$ after axis normalization. Applying the induction to $\sum P_i$ bounds that sum above by zero since the one-bit values vanish. Replace each raw bit by the parity of two fresh bits. The new spectrum has identical bits in each pair, so its entire pair sum vanishes. Fixing any one coordinate restores exactly one raw pair sum and leaves the others zero. Thus (1) on this lifted example forces the original sum to be nonnegative as well. Two-bit conjunction and then the signs with one exceptional vertex force $P(1,1)=0$ and $P(1,1/(2^{m-1}-1))=0$ for $m\ge2$. In particular this prevents entropy growth near zero along these ratios. Sections 2–7 give the stronger conclusion for all pairs, including asymmetric terms and the stated additional corrections.

The examples used to defeat (1) have uniform one-bit marginals, so $I=n/2$ and $H/I\le2$. They cannot be high-ratio extremizers. In particular this theorem does **not** exclude an induction using inequalities only on candidate extremizers with uniformly small $I_i$. The [selector argument](PARTITIONS.md) records more restrictions on such candidates.

## 9. A low-influence extension for the symmetric part

**Corollary.** Fix any $\epsilon>0$. Suppose (1) is imposed only at signs with every $I_i\le\epsilon$, and strengthen the correction assumption to $|R_n|\le Bn$ at all sign laws. Then the normalized symmetric part $P^+$ still vanishes. This corollary does not force the coefficient $a$ or the antisymmetric part to vanish.

**Proof.** Take a fixed $r\ge1$ so that $p=2^{-r}\le\epsilon$. Use $r$ fresh control bits with indicator $J$ of the all-ones assignment, and a fresh bit $z$. For a sign $F$ on the $d=n-r-1$ data bits put
$$
 f=1-J+J(-1)^z F .
$$
Data influences are multiplied by $p$, the $z$ influence is $p$, and each control influence is $p$ because the other controls must be one and the active sign is balanced in $z$. This proves the small-influence hypothesis. The law splits exactly between the zero and one labels of $z$. For label zero, the squared coefficients are those of $1-J$ with zero data label. For label one, the squared coefficients are those of $J$ times those of $F$ on the disjoint data. Their total mass is $p$. Fixing a data bit keeps the same description using the restricted $F$.

Apply Sections 3 and 6 with the data dimension $d$ in place of $n$ and $q=\max(1,k_n,k_{n-1})$. All needed data marginals are uniform, including on data restrictions. Thus the correction has a fixed value $R_n^*$ on these examples independent of which such $F$ is used. More precisely define $R_n^*$ by the split description with uniform data marginals through order $k_n$, placing controls and $z$ first. These marginals are realizable for large dimensions by Section 3. For a data restriction the correction is $R_{n-1}^*$.

For any two distinct data bits the ordered pair contribution to the defect is exactly $p$ times that for $F$. Indeed the zero-label branch contributes nothing because the normalized $P$ vanishes on the axes, and the other branch scales the degree-two expression by the squared coefficients of $J$, whose sum is $p$. This holds also after fixing a data bit. All other ordered pairs number $O_r(n)$ and have uniformly bounded contributions. The full entropy contribution is $O(n)$ for any sign. To see this, erasing label $j$ costs at most one bit and mixing the two restricted spectral laws on the remaining labels costs at most one more, so $0\le H-\mathbb E H(f|j)\le2$ by Parseval and the entropy chain rule. Subtract $H\le n$ from the sum of these losses to get $\mathcal L H$.

If $p_*\ne0$, Section 3 yields a positive quadratic defect on the data for all sufficiently large $n$. If $p_*=0$ but $P^+\not\equiv0$, use Section 6 and average data translations. In either case a sign exists for each sufficiently large $n$ with $\mathcal L F_0(f)\ge c n^2$ for some $c>0$ depending on the chosen parameters. Neither construction needs $a=0$ for this quadratic conclusion. The $r+1$ exceptional coordinates can contribute only $O_r(Bn)$ through their restricted corrections. Thus
$$
 (n-1)R_n^*-(n-r-1)R_{n-1}^*\le -c n^2+O_r(Bn).
$$
Replacing $n-r-1$ by $n$ changes the left side by $O_r(Bn)$. Division by $n(n-1)$ forces $R_n^*/n$ to decrease by at least $c/2$ at each sufficiently large step. This contradicts its boundedness.

These diluted examples still have no large ratio. For instance their entropy is at most $r+1+p d$, by first specifying the control and $z$ labels and then the data label in the active branch. For uniform one-bit data marginals their influence is $p(d/2+r+1)$. Thus small individual influences alone do not remove the obstruction. Requiring proximity to a genuine high ratio is a stronger hypothesis.

## 10. Replay details

[rigidity.py](rigidity.py) uses integer Walsh transforms and rational pair sums. The proof uses chunks of even size at least $q+2$ for convenience. The same marginal calculation needs only even sizes strictly greater than $q$, which is what the small tests use. The script verifies that inverse transforms are signs, checks marginal uniformity by the Walsh transform of the squared spectrum, and checks the identities for restrictions. It uses nonzero examples of the two degree-two functions $\min(x,y)|x-y|$ and $\min(x,y)(x-y)$, and checks dilution on an example with nonzero pair loss. These tests support the construction. The statements for all continuous pair functions and all sufficiently large dimensions rely on the proofs.
