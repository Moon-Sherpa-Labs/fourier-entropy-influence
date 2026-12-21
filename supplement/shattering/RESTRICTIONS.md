# Selected spectral entropy and the patterns a family realizes

Let $f$ be a sign with Walsh law $p$, entropy in nats, total influence $I=\sum_s|s|p_s$. Use an arbitrary family $B\subseteq 2^{[n]}$. It need not contain the full support or any prescribed fraction of its mass. Say $B$ shatters $T$ if $\{s\cap T:s\in B\}=2^T$. For any $U$ let $v_B(U)$ be the largest size of a shattered subset of $U$, with value zero if there is none. For $s$ of size $d$ define
$$
 G_B(s)=2d\sum_{k=2}^d \frac{\mathbb E_{T\subseteq s,\ |T|=k}v_B(T)}{k(k-1)} .
$$
The average is uniform and a sum with no terms is zero.

**Theorem.** In every dimension,
$$
 \boxed{\quad
    \sum_{s\in B:\ p_s>0} p_s\,[\ln(1/p_s)-G_B(s)]_+\le 21 I .
 \quad}                                                           \tag{1}
$$
No dimension or degree cost is charged on the omitted labels beyond their contributions to $I$. In particular
$$
 G_B(s)\le 2d\,[1+\ln\max(1,v_B(s))]+2d ,
 \qquad
 \sum_{s\in B}p_s\ln(1/p_s)\le 25I+
                   2\sum_{s\in B} d p_s\ln\max(1,v_B(s)).         \tag{2}
$$
Use zero entropy contribution at $p_s=0$. For $v=v_B(s)\ge1$ the sharper upper bound from $\min(k,v)$ is
$2d\mathcal H_{\min(d,v)-1}+2(d-v)_+$ for $d\ge1$, with $\mathcal H_j=\sum_{l=1}^j 1/l$. If $v=0$ the cost is zero.

## 1. Edges in a family of subsets

Use ordinary edges on the **frequency** cube between two labels differing in one coordinate. For every subfamily $A\subseteq B$,
$$
                         |E(A)|\le\sum_{s\in A} v_B(s),            \tag{3}
$$
where each undirected internal edge of $A$ is counted once. This graph quantity is separate from the changing edges of an input sign.

Compress a coordinate by moving each set containing the coordinate down if its lower neighbor is missing. The two layers change from $A_0,A_1$ to their union and intersection. The edge count in this direction is unchanged. For each possible edge in other directions the number of layers containing that edge can only increase or stay fixed, by checking whether both, one or neither layer originally contained it. Any set of coordinates shattered after the operation was shattered before. On coordinates omitting the compressed one the projection is unchanged. If the compressed one is used, the new upper layer lies in both old layers, and realizes every required projected pattern on the remaining coordinates.

Repeat until no move is possible. Every actual move decreases the sum of the sizes, so a downward closed family results. Track each final set back to its original set by the moves, obtaining a bijection with each final set contained in its original. Every final set is shattered by the final family, hence also by $B$. In the downward closed family the edge count is the sum of sizes. This proves (3).

For nonnegative masses $r_s$ supported in $B$, apply (3) to the families of sets of size at least two with $r_s\ge t$, and integrate in $t>0$. Thus the sum of $\min(r_u,r_v)$ on edges with both sizes at least two is bounded by $\sum_{|s|\ge2}r_s v_B(s)$. The edges from size one to size two add at most $2\sum_{|s|=2}r_s$. The latter term cannot simply be dropped when omitting the singleton weights from the bound. For $B=\{\{1\},\{2\},\{1,2\}\}$ with all three weights one, these two edges contribute two while $v_B(\{1,2\})=1$.

## 2. A selection followed through restrictions

Take masses $r_s=p_s\lambda_s$ with $0\le\lambda_s\le1$ supported on $B$. Let $q=\sum r_s$,
$$
 \mathsf H(r)=\sum_s\eta(r_s)-\eta(q),\qquad
 P=\sum_s |s|p_s\lambda_s\ln\lambda_s,\quad
 \eta(x)=-x\ln x,\quad\eta(0)=0 .
$$
Write $\mathcal L V=(n-1)V-\sum_i\mathbb E_i V_i$ for the one-bit restriction operator, with $V_i$ evaluated after fixing bit $i$ to either input sign uniformly. Project $B$ onto the surviving coordinates. In a pair of labels $T,T+i$ omitting and containing $i$ write
$$
    k=|T|,\quad a=\widehat f(T),\quad b=\widehat f(T+i),\quad w=a^2+b^2,
    \quad u=b^2/w,\quad R=r_T+r_{T+i},\quad \tau=r_{T+i}/R .
$$
Omit terms of zero mass. On either child assign selection fraction $R/w$ at $T$. This is supported in the projected family. Its selected mass is $(a\pm b)^2R/w$ of mean $R$, including cancellations at one input.

The calculation of [LOCALIZED §§1–2](../splitting/LOCALIZED.md) gives
$$
      \mathcal L(\mathsf H(r)-4P)
       \le\sum_{i,T} R[\psi(u)-4k\,{\rm KL}(\tau\Vert u)] ,        \tag{4}
$$
where $\psi(u)=\ln2-h(1/2+\sqrt{u(1-u)})$ with $h$ binary entropy and KL between Bernoulli laws. Indeed the pair losses of $\sum\eta(r_s)$ are $R[h(\tau)+\psi(u)]$. The loss from $-\eta(q)$ is nonpositive by concavity of $\eta$, and $\sum R h(\tau)\le\mathsf H(r)$ by conditioning each bit on all others. The pair losses of $P$ sum to $P+\sum k R\,{\rm KL}(\tau\Vert u)$ by expansion of $\lambda\ln\lambda$.

For $k\ge1$ apply the scalar inequality in [LOCALIZED §3](../splitting/LOCALIZED.md) in **both** orientations. Since $\psi(u)\le 2\min(u,1-u)$, the bracket in (4) is at most
$$
 A_k\min(\tau,1-\tau),\qquad
 A_k=-4k\ln(1-1/(2k))\le 2+1/k .
$$
For the first orientation minimize $A_k\tau+4k\,{\rm KL}(\tau\Vert u)$ over $\tau$. It gives $-4k\ln(1-u/(2k))\ge2u$. Reversing the bits proves the other. Deterministic endpoints are immediate. The upper bound on $A_k$ follows by bounding the terms after the linear term in $-\ln(1-x)$ by $x^2/[2(1-x)]$.

Use the weighted edge inequality of §1 on the factor two. For the $1/k$ term charge only the larger set $s$ of the pair, which pays at most $|s|/(|s|-1)\le2$ times $r_s$ in total. Write $P_2=\sum_{|s|\ge2}p_s$. At $k=0$ use the sign-specific bound [LOCALIZED §4, equation (5)](../splitting/LOCALIZED.md), $\sum_i R\psi(u)\le(6+2\sqrt5)P_2$. This last estimate uses the fourth and sixth moments of the affine part of the **whole** sign, so it also includes arbitrary unselected coefficients. Consequently
$$
   \mathcal L(\mathsf H(r)-4P)
       \le 2\sum_{|s|\ge2}r_s v_B(s)+(12+2\sqrt5)P_2.              \tag{5}
$$
## 3. Paying the local ranks without changing the selection

For the projected family $B'$ obtained after deleting $i$ and any $T$ not containing $i$ one has $v_{B'}(T)=v_B(T)$, by equality of the projections on every subset of $T$. At $s$ of size $d$ the scalar coefficient in $\mathcal L\sum r_s G_B(s)$ is thus
$$
              (d-1)G_B(s)-\sum_{i\in s}G_B(s-i)
             =2\,\mathbf1_{d\ge2}v_B(s).
$$
Indeed averaging the inner uniform $k$-set over the $d$ deletions gives the uniform $k$-set of $s$ for each $k<d$. Only the last term survives. This proof works with every family $B$ including empty projections, with zero coefficients at sizes zero and one. Likewise
$\mathcal L\sum p_s(|s|-1)_+=P_2$ and $\mathcal L I=0$.

Subtract $\sum r_s G_B(s)+(12+2\sqrt5)\sum p_s(|s|-1)_++(4/e)I$ from $\mathsf H(r)-4P$. By (5) the resulting quantity has nonpositive $\mathcal L$. In dimensions zero and one the spectrum of a sign is a point mass, so $\mathsf H(r)=0$ and $-P\le I/e$. Induction using $n-1>0$ now gives a nonpositive quantity in every dimension.

Finally take $\lambda_s$ to select exactly the positive terms on the left of (1). Then $P=0$. Since $q$ is the probability of an event of $S$, $\eta(q)\le h(q)\le h(\Pr(S\ne\emptyset))+(\ln2)\Pr(S\ne\emptyset)$ by the chain rule on the nonempty flag. The [sign bound on this flag](../sampling/ENVELOPE.md) is $h(\Pr(S\ne\emptyset))\le2(\ln2)I$. Adding back the lost $\eta(q)$ costs at most $3(\ln2)I$. This proves (1) since $12+2\sqrt5+4/e+3\ln2<21$.

In particular the estimate works on high-probability subsets with a residual contribution outside. For example with $\epsilon=\Pr(S\notin B)>0$ the omitted entropy is at most $\eta(\epsilon)+\epsilon n\ln2$. A family with bounded VC dimension and $\epsilon=O(I/n)$ therefore suffices for a constant bound, using $\eta(\epsilon)\le3(\ln2)I$. No assertion is made that every sign has such a family.
