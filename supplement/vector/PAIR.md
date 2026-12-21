# Improving a partition one pair at a time

We use a cubic bound and an exact three-draw correction for biased coloring. The correction propagates through individual merges.

Use the masses and law $Q$ of [the partition note](COARSENING.md). Write $P_j$ for the probability that $j$ independent samples from the input fall in $j$ distinct cells. For an unordered pair $e$, let $Q_e$ denote the law after merging just this pair, and put $r=\binom m2$, $d=1-Q(0)$, $b_e=2\mu_i\mu_j$ for $e=\{i,j\}$ and $D=d^2-\sum b_e^2$. Throughout assume $m\ge3$. The entropy $H$ uses bits.

**Single merge.** Some pair strictly improves $H/I$. The gain for a suitable pair is at least
$$
                 \frac{D}{2(r-1)\ln2\, I(Q)}. \tag{1}
$$
**Iteration.** At every stage one can choose a pair that increases the corrected score
$$
                 \frac{H(Q)+P_3/(3\ln2)}{I(Q)}. \tag{2}
$$
Consequently there is a chain ending at a binary partition whose ordinary ratio exceeds (2) for the starting partition. This latter rule need not choose the same pairs as (1).

## Nonempty labels

Work in nats for this calculation, writing $h(u)=-u\ln u$. Fix $S\ne0$ and $q=Q(S)>0$. Put $x_j=a_j(S)/\sqrt q$ so that $\sum x_i=0$ and $\sum x_i^2=1$. For $e=\{i,j\}$ put $t_e=2x_i x_j$, hence $\sum t_e=-1$ and $Q_e(S)=q(1+t_e)$. In particular $\sum_e I(Q_e)=(r-1)I(Q)$. Let $F(t)=(1+t)\ln(1+t)-t$ on $[-1,1]$ with the continuous endpoint value. Then
$$
 \sum_e h(Q_e(S))-(r-1)h(q)=q(1-\sum_e F(t_e)).
$$
For $t\ge0$, $F''(t)=1/(1+t)\le1$ gives $F(t)\le t^2/2$. For $-1\le t\le0$, expanding at zero gives $F(t)\le t^2/2+|t|^3/2$, because the sum of absolute coefficients from order three up is $1/2$. Thus for $s=\sum x_i^4$,
$$
 \sum_e F(t_e)
 \le 1-s+4\left(\sum_{x_i>0}|x_i|^3\right)
              \left(\sum_{x_i<0}|x_i|^3\right)
 \le 1-s+(\sum_i |x_i|^3)^2\le1.
$$
The last step uses Cauchy-Schwarz. This proves nonnegative gain at every nonempty frequency. If more than two $x_i$ are nonzero there are two of the same sign, and $F(t)<t^2/2$ at their positive $t$, giving strictness. Two nonzero entries must be opposite and equal in magnitude, giving equality. A zero-mass label remains absent and gives equality.

## Empty label

Here $W_e=1-Q_e(0)=d-b_e$ and $\sum_e W_e=(r-1)d$. Use the absolutely convergent series
$$
 h(1-w)=w-\sum_{j\ge2}\frac{w^j}{j(j-1)}.
$$
For each $j\ge2$, $\sum W_e^j\le d^{j-1}\sum W_e=(r-1)d^j$, so all nonlinear terms contribute gains. Keeping just the quadratic gives $D/2$. Keeping the cubic as well gives a strict lower bound
$$
 \sum_e h(1-W_e)-(r-1)h(1-d)
 \ >\ \frac D2+\frac{dD}6 .
 \tag{3}
$$
Indeed the cubic gain is $\sum W_e b_e(d+W_e)/6\ge dD/6$ and the next term is strictly positive since $0<W_e<d$ for every pair. These estimates together with the nonempty labels prove (1) by influence-weighted averaging.

## The three-draw correction

We have $3D+P_4=4P_3$. One way to count $D$ is to draw two successive ordered pairs. Each pair has distinct labels and the two unordered pairs must differ. Four distinct labels contribute $P_4$. Otherwise there are three distinct labels with one repeated between pairs. There are four possible cross-pair positions of that repeat. Each has probability $(P_3-P_4)/3$, by symmetry of a fourth draw matching one of three distinct labels. This gives the identity.

Also $P_4\le d P_3$. To see this, given that the first three labels are distinct, each label $j$ has probability at least $\mu_j$ to occur among them. In fact this probability is $\mu_j e_2(\mu_{\ne j})/e_3(\mu)$, where $e_i$ is the elementary symmetric polynomial. Expanding products gives $3 e_3(\mu_{\ne j})\le(1-\mu_j)e_2(\mu_{\ne j})$ and hence $e_3(\mu)\le e_2(\mu_{\ne j})$. The probability that draw four matches one of the three is therefore at least $\sum_j\mu_j^2=1-d$.

It follows that $D\ge P_3$ and $dD\ge P_4$. Thus (3) exceeds
$$
 \frac{4P_3-P_4}{6}+\frac{P_4}{6}=\frac{2P_3}{3}.
$$
Finally $\sum_e P_3(\Pi/e)=(r-3)P_3$ because exactly three pairs of cells spoil any given triple of distinct labels. Adding $P_3/3$ to the entropy in nats now gives
$$
 \sum_e[H(Q_e)\ln2+P_3(\Pi/e)/3]>
 (r-1)[H(Q)\ln2+P_3/3].
$$
Divide by the sum of the influences to obtain (2). At two cells $P_3=0$. Although the ordinary and corrected ratio are distinct, a pair satisfying (2) also improves the ordinary ratio if $P_3(\Pi/e)/I(Q_e)\le P_3/I(Q)$. We do not need that additional condition.

For the original independent coloring of variance $1/6$, the precise empty-label calculation is
$$
 \mathbb E W(d-W)=D/6+P_4/18=2P_3/9 .
$$
Thus that proof also gives at least $P_3/(3\ln2\, I(Q))$ gain for a final binary outcome. The new argument permits retaining the correction while removing one cell at a time.

**Scope.** At two cells the only remaining merger makes the partition constant, so there is no ratio to average. No finite bound on the binary objective follows from this process.
