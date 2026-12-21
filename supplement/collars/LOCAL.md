# An entropy cost for real inputs that vanishes on signs

This note proves a logarithmic bound, including for real vector fields of arbitrary length at each vertex. The proposed dimension-free version is **sufficient** for sign FEI. No reverse implication from sign FEI is claimed here. Logs are natural.

## 1. Data and the local cost

On the uniform $n$-cube take a field $u(x)$ in a finite-dimensional real Hilbert space with $\mathbb E\|u\|^2=1$. Put $p_s=\|\widehat u(s)\|^2$, using expectation-normalized Walsh coefficients. Write
$$
 I_i=\Pr_p(i\in S),\quad I=\sum_i I_i,\qquad
 D=\mathbb E_p |S|(|S|-1),\qquad H_Z=H(p).
$$
Here $D$ is a factorial moment. For site $i$ write $u_+,u_-$ for the two input sections. On its complementary cube set
$$
 a_i=(u_++u_-)/2,\quad b_i=(u_+-u_-)/2,\quad
 q_i=\|b_i\|^2,\quad w_i=\|a_i\|^2+q_i .
$$
Thus $\mathbb E q_i=I_i$ and $\mathbb E w_i=1$. Define
$$
 L_i=\mathbb E q_i\ln(w_i/q_i),\qquad
 A_i=\mathbb E w_i h(q_i/w_i),\qquad L=\sum_i L_i,\quad A=\sum_i A_i, \tag{1}
$$
where $h$ is binary Shannon entropy, with all zero-mass terms set to zero. Both are concave and homogeneous in the pairs of masses $(q_i,w_i)$ on $0\le q_i\le w_i$, by taking perspectives. Also $0\le A_i-L_i\le I_i$ by $-(1-z)\ln(1-z)\le z$. On every sign, $w_i=1$ and $q_i\in\{0,1\}$, so **both costs vanish even on changing edges**. On a one-bit scalar input of masses $1-p,p$ in the Walsh basis, $H_Z=A=h(p)$ and $L=p\ln(1/p)$. Omitting the local cost would make the ratio unbounded already here as $p\downarrow0$.

For all such fields with $I>0$ we prove
$$
 \boxed{\displaystyle
    H_Z\le L+\big[9+\ln2+2\ln\max(1,D/I)\big] I .}              \tag{2}
$$
At $I=0$ only the empty label occurs and both sides vanish with the logarithmic term omitted. For signs alone other bounds with a logarithm are already available, for instance [the restriction flow](../splitting/FLOW.md). The value of (2) here is the enlarged class and the one-sided logarithmic cost with coefficient exactly one. A smaller coefficient cannot hold with any fixed additive multiple of $I$ even in dimension one.

## 2. A direct estimate at small factorial moment

Put $\mathcal N u(x)=\tfrac12\sum_{y\sim x}(u(x)-u(y))$, whose Walsh eigenvalues are $|S|$. Write $\operatorname{Ent}(v)=\mathbb E v\ln(v/\mathbb E v)$ for $v\ge0$, with zero for zero mean. We use
$$
            \operatorname{Ent}(\|u\|^2)\le 2I .                  \tag{3}
$$
For a one-bit pair of norms $a,b\ge0$, divide by $m=(a^2+b^2)/2>0$. The left side divided by $m$ is $\ln2-h((1+z)/2)$ at $z=|a^2-b^2|/(a^2+b^2)$. It is at most $1-\sqrt{1-z^2}$ by integration of $\operatorname{atanh}z\le z/\sqrt{1-z^2}$, which follows by differentiation, and continuity at one. Multiplying back gives $(a-b)^2/2$, at most half the squared vector difference. Tensorization follows by writing the entropy relative to uniform of the probability proportional to $\|u\|^2$ as the sum of the one-bit conditional deficits from uniform given preceding bits. Conditioning on **all** other bits can only increase these deficits. Multiply by total mass for the unnormalized version. In particular
$$
            \sum_i\operatorname{Ent}(q_i)\le 2D                \tag{4}
$$
by applying (3) to $b_i$ on the remaining directions. Each original label of size $k$ pays $k(k-1)$ in the sum of those energies.

Subadditivity $H_Z\le\sum h(I_i)$ and (1) give
$$
 H_Z-L\le I+\sum_i\operatorname{Ent}(q_i)
                           +\sum_i\mathbb E q_i\ln(1/w_i).       \tag{5}
$$
The last term is essential when the amplitudes are nonuniform. In particular one cannot bound it above by zero just because $\mathbb E w_i=1$.

Here is a discrete integration by parts estimate. Set $\phi(v)=v[\ln(1/\|v\|^2)]_+$ for $v\ne0$, $\phi(0)=0$. For $v,v'$ with $w=(\|v\|^2+\|v'\|^2)/2>0$,
$$
 \langle v-v',\phi(v)-\phi(v')\rangle
       \ge(\ln(1/w)-\ln2-2)\|v-v'\|^2 .                         \tag{6}
$$
Inside the unit ball off zero the least eigenvalue of the derivative of $\phi$ is $\ln(1/\|v\|^2)-2$, and outside the ball the derivative is zero. Every point on the segment has squared norm at most $2w$. Integrate on the subsegments avoiding zero and the unit sphere and pass to the endpoints by continuity. The constant segment is immediate. Thus (6) holds across both exceptional loci.

Average (6) divided by four over each site's pairs, then sum. The left side becomes $\mathbb E\langle\mathcal N u,\phi(u)\rangle$ by pairing the two endpoints. Moreover
$$
 \mathbb E\|\mathcal N u\|^2=I+D,\qquad
 \mathbb E\|\phi(u)\|^2\le 4\mathbb E(1-\|u\|)^2
       \le8(1-\|\mathbb E u\|)\le 8 I .
$$
The first bound on $\phi$ uses $-z\ln z\le 1-z$ for $0<z\le1$, and the last inequality uses $1-\|\mathbb E u\|^2\le I$. By Cauchy–Schwarz,
$$
 \sum_i\mathbb E q_i\ln(1/w_i)
             \le (2+\ln2)I+\sqrt{8I(I+D)} .
$$
Combining with (4) and (5) gives the direct estimate
$$
       H_Z-L\le(3+\ln2)I+2D+\sqrt{8I(I+D)} .                    \tag{7}
$$
## 3. Thinning without a flat input diagonal

Use the unit array $2^{-n/2}u(x)$ and take squared norms of the entries after a partial orthogonal Walsh transform as probabilities. Denote the input basis by $X$, the Walsh basis by $Z$, and the full input probability by $\mu(x)=2^{-n}\|u(x)\|^2$. For $B\subseteq[n]$ put
$$
 G(B)=H(Z_B,X_{B^c})-H(X_{[n]})+|B|\ln2,\qquad
 T=\operatorname{Ent}(\|u\|^2).
$$
In particular $G(\varnothing)=0$ and $G([n])=H_Z+T$. There is no assumption of a joint law of incompatible measurements on the same site. Orthogonality ensures all marginals on other sites agree when a basis is changed.

At any $B$, condition on the outcomes $X_{B^c}$, normalize the remaining section on $B$ to squared mean one, and skip zero-probability sections. Then $G(B)$ is the expectation of $H_Z+T$ of these sections, by the entropy chain rule. Their expected costs on each retained site are exactly $L_i$ by homogeneity. Their mean spectral masses are the projection of $p$ onto $B$ by Parseval in $B^c$. For a random $B$ retaining each site with probability $t$, put $F(t)=\mathbb E G(B)$. The mean $I,D,L$ for the sections are $t I,t^2 D,t L$ respectively.

For a unit section on $B$, deleting one coordinate $i$ from the Walsh measurement has cost
$$
    H(Z_i\mid Z_{B\setminus i})+\ln2-H(X_i\mid Z_{B\setminus i}).
$$
The first terms sum to at most the full section spectral entropy by conditioning on more bits than in the entropy chain rule. The second terms sum to at most twice the section energy by the one-bit estimate of (3) in each mixed basis. Differentiating the multilinear average (one retention probability at a time) therefore gives
$$
         tF'(t)-F(t)\le 2t I-tT .
$$
Indeed before using $tT$ one subtracts the expected section deficit. This equals $T$ minus the relative entropy of the marginal on $B^c$, averaged over $B$. The marginal deficit is at most the sum on the retained marginal sites $i\in B^c$ of the full-chain conditional deficits, so its average is at most $(1-t)T$. This uses the ordinary input probability $\mu$ and permits zeros.

Integrating $(F(t)/t)'$ and using (7) with (3) on sections gives, for $0<t\le1$,
$$
 \begin{split}
 H_Z+T&\le F(t)/t+(2I-T)\ln(1/t),\\
 F(t)/t&\le L+(5+\ln2)I+2t D+\sqrt{8I(I+tD)} .
 \end{split}                                                       \tag{8}
$$
The square root was averaged by Cauchy–Schwarz. These lines alone give a bound with 11 in place of 9 in (2). To get 9, refine the second line as follows. In (7) the contribution $\operatorname{Ent}(\|u\|^2)$ has not been included. For a section its addition can instead be handled by subtracting the **average section deficit** before differentiating, as proved below.


In detail, let $F_0(t)$ be the average section **spectral entropy**. In the same section the deletion cost for this quantity is
$$
 H(Z_B)-H(Z_{B\setminus i}\mid X_i)
  =H(Z_i\mid Z_{B\setminus i})+
       \ln2-H(X_i\mid Z_{B\setminus i})-(\ln2-H(X_i)).
$$
Here the subtracted deficits are those of the one-bit **marginals**, whose sum may be smaller than the whole section deficit. Discarding them still gives $tF_0'-F_0\le 2tI$. This proves
$$
 H_Z\le F_0(t)/t+2I\ln(1/t)
 \le L+(3+\ln2)I+2tD+\sqrt{8I(I+tD)}+2I\ln(1/t).                 \tag{9}
$$
Taking $t=1/\max(1,D/I)$ proves (2). The first line of (8) is useful when the original input deficit is large. It should not simply be copied to $F_0$.

For a check on the endpoint, $F_0'(0)=A$ and
$F'(0)=A+\sum_i(\ln2-H(X_i\mid X_{-i}))$ by the one-bit section formula. Both derivatives vanish for signs. Conversely $L=0$ implies $q_i=0$ or $q_i=w_i$ on each pair, hence adjacent vectors are equal or opposite. Connectedness and unit normalization force a sign times one fixed unit vector. Thus the zero-cost inputs are exactly the original sign problem up to this harmless embedding.

See [the scalar and matrix forms](MATRIX.md) for the stronger constant asked for by this route and [the mixed deletion calculation](DELETION.md) for an induction test. None of (2), (8) or (9) removes the logarithm for arbitrary signs.
