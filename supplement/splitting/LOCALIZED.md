# An entropy bound on selected Fourier labels

**Written proof for review.** Throughout this note only, entropy and surprise are in **nats**, with natural logarithms. Use the sign, Fourier and influence conventions in [FLOW](FLOW.md). Put $d=|S|$, $\mathcal H_j=\sum_{k=1}^j1/k$ for $j\ge1$ and $\mathcal H_0=0$. Assign zero cost at $d=0$. We obtain
$$
 \boxed{\displaystyle
   \sum_{S:p_S>0}p_S\big[\ln(1/p_S)-2d\,\mathcal H_{d-1}\big]_+
       \le 15 I(f) .}                                               \tag{1}
$$
This is stronger than moving the positive part outside the sum. For example it bounds the contribution of any chosen set $E$ of labels by
$2\sum_{S\in E}p_S d\mathcal H_{d-1}+15 I$. There is no restriction on the probability or shape of $E$ and no change of sign function. The logarithmic dependence on degree in the subtracted term remains. The proof uses no estimate for the sought FEI constant.

## 1. Propagating a selection through a restriction

For each label choose $0\le\lambda_S\le1$, set $r_S=p_S\lambda_S$ and $q=\sum_S r_S$. For a finite measure $r$ define
$$
 \mathsf H(r)=\sum_S r_S\ln(1/r_S)+q\ln q,\qquad
 P(p,\lambda)=\sum_S d\,p_S\lambda_S\ln\lambda_S ,
$$
using zero for $0\ln0$. Thus $\mathsf H$ is mass times entropy of the normalized measure, zero for zero mass. The factor $d$ in $P$ is essential.

When bit $i$ is fixed, pair $T$ with $T+i$, for $i\notin T$. Write $k=|T|$, $a=\widehat f(T)$, $b=\widehat f(T+i)$, $w=a^2+b^2$, $u=b^2/w$ and
$$
     z=(1-u)\lambda_T+u\lambda_{T+i},\qquad
     \tau=u\lambda_{T+i}/z .
$$
Omit $w=0$. When $z=0$ the selected mass is zero and every term multiplied by $wz$ is taken as zero. In the two restrictions the new law and selection are
$$
                p_T^\pm=(a\pm b)^2,\qquad \lambda_T^\pm=z .
$$
In particular $\mathbb E_\pm r^\pm_T=wz=r_T+r_{T+i}$. The selection at later steps need not be zero or one even if the original selection was.

For any functional $V$ of the sign and its selections, denote the sum of its one-bit losses by $\Delta V=\sum_i[V-\mathbb E_\pm V^\pm_i]$. Define $\mathcal L V=\Delta V-V$. If $\mathcal L V\le0$ on every sign with at least two bits, and $V\le0$ on zero and one bit, then $V\le0$ in every dimension. Indeed $(n-1)V\le\sum_i\mathbb E_\pm V_i^\pm$ and the selections remain admissible on each child.

## 2. Two loss identities

Use $h$ for binary entropy in nats, $\psi(u)=\ln2-h(1/2+\sqrt{u(1-u)})$ and
$\mathcal D(\tau\|u)$ for binary relative entropy in nats with the usual endpoint conventions. As in FLOW, $\psi(u)\le 2\min(u,1-u)$. Then
$$
 \mathcal L\mathsf H(r)\le\sum_{i,T}wz\,\psi(u),\qquad
 \mathcal L P=\sum_{i,T} k\,wz\,\mathcal D(\tau\|u).                \tag{2}
$$
For the first inequality the terms from the unnormalized entropy in each pair give exactly $wz[h(\tau)+\psi(u)]$ by substitution. Indeed $(a\pm b)^2/(2w)$ are the two probabilities used in $\psi$. The term $q\ln q$ can only decrease the loss by Jensen since child masses average to $q$. The sum of the terms $wz h(\tau)$ over all coordinates is at most $\mathsf H(r)$ by the entropy chain rule applied to $r/q$, conditioning each bit on all others. Zero mass is immediate.

For the second identity the pair contribution to $\Delta P$ is
$$
 b^2\lambda_{T+i}\ln\lambda_{T+i}
 +k\big[a^2\lambda_T\ln\lambda_T+
         b^2\lambda_{T+i}\ln\lambda_{T+i}-wz\ln z\big].
$$
The first terms sum to $P$. The bracket is exactly $wz\mathcal D(\tau\|u)$, also when one coefficient is zero by continuity. If $u=0$ or $1$ and $z>0$, then $\tau=u$.

## 3. Nonempty lower labels

For $k\ge1$ put $A_k=-4k\ln(1-1/(2k))$. Then
$$
             \psi(u)-4k\,\mathcal D(\tau\|u)\le A_k\tau .          \tag{3}
$$
To see this, the minimum of $A_k\tau+4k\mathcal D(\tau\|u)$ for fixed $u$ equals $-4k\ln(1-u+u e^{-A_k/(4k)})$. Subtracting this minimum leaves $4k$ times the relative entropy from the Bernoulli law with probability $u e^{-A_k/(4k)}/(1-u+u e^{-A_k/(4k)})$. The minimum is $-4k\ln(1-u/(2k))\ge 2u\ge\psi(u)$. This also verifies the endpoint cases.

Multiply by $wz$ to charge $A_k$ only to $r_{T+i}$. Define $G(0)=G(1)=0$ and
$$
              G(d)=d\sum_{k=1}^{d-1} A_k/k,\qquad d\ge2 .
$$
For any scalar function $G$, averaging child masses as in §1 gives
$$
     \mathcal L\sum_S r_S G(d)=
       \sum_S r_S\{d[G(d)-G(d-1)]-G(d)\},
$$
with the difference term zero at $d=0$. For the chosen $G$, the brace equals $d A_{d-1}$ when $d\ge2$ and vanishes otherwise. This pays exactly for the sum from (3). The inequality $-\ln(1-x)\le x+x^2/[2(1-x)]$ for $0\le x<1$ gives $A_k\le2+1/k$. Hence
$$
               G(d)\le 2d\mathcal H_{d-1}+2d                     \tag{4}
$$
by $\sum_{k\ge1}1/k^2\le2$.

## 4. The exceptional pair at the empty label

At $k=0$ the relative entropy term carries no weight. For this case we prove the sign-specific bound
$$
 \sum_i w_{i,\emptyset}z_{i,\emptyset}\psi(u_{i,\emptyset})
       \le (6+2\sqrt5) \sum_{S:\,d\ge2} p_S .                              \tag{5}
$$
It would be unsafe to charge the linear coefficients independently without using their compatibility as coefficients of one Boolean sign.

Write $\ell=c_0+\sum_i c_i\chi_i$ for the projection of $f$ to degrees zero and one. Let $a_0=\|\ell\|_2^2=\sum_{j=0}^n c_j^2$, $M=\max_j c_j^2$ and $R=1-a_0=\|f-\ell\|_2^2$. Since $z\le1$ and $\psi\le2\min(u,1-u)$ the left side is at most $2\sum_i\min(c_0^2,c_i^2)\le2(a_0-M)$. For the last inequality, if the maximum is $c_0^2$ use all $c_i^2$. If it is $c_j^2$ for $j>0$, use $c_0^2$ for the $j$th term and $c_i^2$ for the others.

The following sharper argument gives $a_0-M\le(3+\sqrt5)R$. When $a_0=0$ it is immediate. For $a_0>0$ introduce independent uniform signs $Y_0,\ldots,Y_n$. Write $\widetilde f(Y)=Y_0 f(Y_0Y_1,\ldots,Y_0Y_n)$, using sign coordinates for the argument of $f$ in this paragraph. Then $\mathbb E\widetilde f Y_j=c_j$ for all $0\le j\le n$. Put
$$
 X=\sum_{j=0}^n u_jY_j,\qquad u_j=c_j/\sqrt{a_0},\qquad
 b=\sum_j u_j^4,\quad d_6=\sum_j u_j^6 .
$$
Thus $\mathbb E X^2=1$ and $\mathbb E X\widetilde f=\sqrt{a_0}$. Keeping only terms in which every index occurs evenly gives
$$
 \mathbb E X^4=3-2b,\qquad
 \mathbb E X^6=d_6+15(b-d_6)+15(1-3b+2d_6)=15-30b+16d_6 .
$$
In the sixth moment the three groups correspond to multiplicities $6$, $4+2$ and $2+2+2$. If $Q=X^2-1$ and $v=\mathbb E Q^2=2(1-b)$, then
$$
 \mathbb E X^2 Q^2=10-26b+16d_6\le 10-10b=5v
$$
since $|u_j|\le1$. Moreover $\|X-\sqrt{a_0}\,\widetilde f\|_2^2=R$. Because $\widetilde f^2=1$ and $\mathbb E Q=0$, Cauchy–Schwarz gives
$$
 v=\mathbb E[(X-\sqrt{a_0}\,\widetilde f)(X+\sqrt{a_0}\,\widetilde f) Q]
       \le\sqrt R\,(\sqrt5+\sqrt{a_0})\sqrt v .
$$
Now $b\le M/a_0$ implies $a_0-M\le a_0 v/2\le(3+\sqrt5)R$, including $v=0$. This proves (5). The first version used a fourth-moment bound on the quadratic residual and a larger constant. Its local test program and output are retained for comparison.

For the cost $J(d)=(d-1)_+$ the brace in §3 is exactly $\mathbf1_{\{d\ge2\}}$. Use it with the **unselected** masses $p_S$ to pay (5).

## 5. Closing the induction

Consider
$$
 V=\mathsf H(r)-4P-\sum_S r_S G(d)
               -(6+2\sqrt5)\sum_S p_S(d-1)_+ -(4/e)I(f) .
$$
Here $e$ is the base of natural logarithms. Equations (2), (3) and (5) imply $\mathcal L V\le0$ since $\mathcal L I=0$. On zero bits $V=0$. On one bit the spectrum is a point mass, $\mathsf H(r)=0$ and $-P\le I/e$ by $-\lambda\ln\lambda\le1/e$. Thus $V\le0$ for all dimensions.

Select $\lambda_S=1$ when $\ln(1/p_S)>2d\mathcal H_{d-1}$, and include the empty label regardless. Ignore labels of mass zero. Now $P=0$, $q\ge p_\emptyset$ and $-q\ln q\le1-q\le1-p_\emptyset\le I$. Using (4) and $\sum p_S(d-1)_+\le I$ gives (1) with the smaller coefficient $6+2\sqrt5+2+4/e+1<15$. All steps allow constants, missing Fourier coefficients and zero selected mass.

## 6. What is left

A sufficient and necessary next estimate, up to the additive constant in (1), is
$$
 \sum_{S:p_S>0}p_S\min\{\ln(1/p_S),2d\mathcal H_{d-1}\}\le K I
$$
for some finite dimension-free $K$. It would give the FEI constant $(K+15)/\ln2$ in bits. The estimate is not established. Also its optimal worst-case ratio is exactly the original optimum in nats. For a fixed nonconstant sign use products of $m$ copies. The surprise and degree per copy converge in probability to the respective means, and the cap per copy tends to infinity in probability. The normalized capped surprise is bounded by the largest single-copy surprise on the support. Its expectation therefore tends to the single-copy entropy. Influence adds. Thus a proof solely by capping surprise at this level still faces the entire worst-case gap.

The positive-part bound controls the exceptional contribution for individual signs. It is a different conclusion from a universal estimate for the full entropy.
