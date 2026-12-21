# Fractional powers with a degree-dependent exponent

**Earlier strict-range theorem.** [BOUNDARY](BOUNDARY.md) subsequently obtains the boundary $\alpha=1-2\theta$ for $0<\theta<1/2$ with another argument. The estimates below on individual bands and large $I$ remain useful.

Let $f$ be a Boolean sign, $p_S=\widehat f(S)^2$, $d=|S|$, $I=\sum d p_S$. In sums below include only nonempty labels of positive mass. For every $0<\theta<1/2$ and every $0\le\alpha<1-2\theta$ there is a finite constant independent of the dimension and the sign such that
$$
        \boxed{\displaystyle
         \sum_{S\ne\emptyset} d^\alpha p_S^{\,1-\theta/d}
                    \le C_{\alpha,\theta} I.}                     \tag{1}
$$
For $\alpha=0$ no such constant exists at any $\theta>1/2$. The proof leaves $\theta=1/2$ open. This result is different from a Fourier entropy bound. The exponent in the sum depends on the degree.

All logarithms here are natural. Put $L_S=\ln(1/p_S)$ and $X_S=L_S/d$ on these labels. Write $v=\Pr_p(d>0)$, so $v\le\min(1,I)$. The proof uses [the transport estimate](TRANSPORT.md). No maximality or sampling hypothesis is made on $f$.

## 1. Uniform bounds within each band of degrees

Choose any $0<\kappa\le1$ and put
$$
 \begin{aligned}
 a&=2+\kappa,\quad b=2+2\kappa,\quad A=2(1+\kappa)\ln((1+\kappa)/\kappa),\\
 K&=5/\kappa,\qquad C=3+2AK .
 \end{aligned}
$$
For a dyadic integer $D=2^j$, $j\ge0$, take any event $E$ contained in $D\le d<2D$. Write $q=\Pr(E)$, $m=\sum_E d p_S$, $V=\sum_E d(d-1)p_S$. When $q>0$, $Dq\le m<2Dq$ and $V\le 2Dm$. We claim
$$
         \frac{\sum_E p_S L_S}{m}
                  \le C+a\ln I-\kappa\ln D+b\ln(1/q).             \tag{2}
$$
If $D\le K$, apply (2) of TRANSPORT. The bound is $1+2AK+a\ln(I/(Dq))$, which suffices since $D\ge1$, $a>\kappa$ and $b\ge a$. Otherwise take $t=K/D$ in (1) there. Then $AtV/m\le2AK$ and $(4/t+1)q/m\le4/K+1/D\le\kappa$. The remaining logarithms are bounded by $2\ln D+a\ln(I/(Dq))$. This proves (2). The same estimates work for a real lower endpoint $D\ge1$.

Choose $E$ to consist of the labels in the band with $X_S\ge x$. The left side of (2) is at least $x$ and hence
$$
 \Pr_p(D\le d<2D,\ X_S\ge x)
 \le\min\left\{q_D,\ e^{C/b} I^{a/b}D^{-\kappa/b}e^{-x/b}\right\},
       \qquad q_D=\Pr_p(D\le d<2D).                                \tag{3}
$$
This includes a zero-probability event. At $I=0$ the entire theorem holds without this calculation.

## 2. Integrating the tail and summing over bands

For $0<\theta<1/b$ the layer-cake identity gives, with
$M_{\theta,D}=\sum_{D\le d<2D} p_S e^{\theta X_S}$,
$$
 M_{\theta,D}
 \le \frac{e^{C\theta}}{1-b\theta}
           I^{a\theta} D^{-\kappa\theta} q_D^{\,1-b\theta}.        \tag{4}
$$
Indeed integrate $\theta e^{\theta x}$ times (3) from $-\infty$ to $\infty$ splitting at the equality of the two bounds. The positive exponent $1-b\theta$ handles $q_D=0$. In particular the total $M_\theta$ on all nonempty labels is bounded by
$$
 M_\theta\le
       \frac{e^{C\theta} I^{a\theta}}
               {(1-b\theta)(1-2^{-\kappa\theta})}.               \tag{5}
$$
Thus for any fixed $\theta<1/2$ the power of $I$ for large $I$ can be taken arbitrarily close to $2\theta$ from above.

To include $d^\alpha$, use $q_D\le I/D$ in (4) and $d^\alpha\le 2^\alpha D^\alpha$. The exponent of $D$ on the right becomes $\alpha-1+a\theta$, since $b-\kappa=a$. Choose $\kappa$ sufficiently small that $b\theta<1$ and $\alpha+a\theta<1$. A sufficient explicit choice is
$$
 \kappa=\min\{1,\ (1-2\theta)/(4\theta),\
                        (1-\alpha-2\theta)/(2\theta)\}.
$$
The geometric sum gives
$$
 \sum_{S\ne\emptyset} d^\alpha p_S^{1-\theta/d}
     \le C' I^{1-\kappa\theta},\quad
 C'=\frac{2^\alpha e^{C\theta}}
          {(1-b\theta)(1-2^{-(1-\alpha-a\theta)})}.               \tag{6}
$$
For $I\ge1/2$ this is at most $2^{\kappa\theta} C'I$.

For $0<I<1/2$, let $r=\lceil1/I\rceil$ and take the product of $r$ copies of $f$ on disjoint inputs. Its influence is $r I$ and its Fourier probabilities multiply. In its sum on the left of (6), keep only labels with precisely one nonempty block. For that block the degree stays $d$. The empty probabilities of all the other blocks contribute at least $p_\emptyset^{r-1}$ since $1-\theta/d\le1$. Now $p_\emptyset\ge1-I$ and
$$
     p_\emptyset^{r-1}\ge (1-I)^{1/I}\ge1/4,
$$
using concavity of $\ln(1-I)$ on $[0,1/2]$. The product sum is at least $r/4$ times the original one. Applying (6) to the product with $r I\ge1$ proves (1) with $C_{\alpha,\theta}=4C'$, also valid for $I\ge1/2$.

## 3. A sharp obstruction for parameters above one half

For $r\ge1$ set $Q=2^r$, $k=Q^2$, $N=2k+1$. On $N$ independent data signs let $g$ be majority. The probability of a tie among the other $2k$ bits is
$u_k=\binom{2k}{k}/4^k$. By the half-difference formula this is both the influence and the magnitude of the linear Fourier coefficient in each direction. The bounds
$$
                 \frac1{2\sqrt k}\le u_k\le\frac1{\sqrt{k+1}}
$$
follow by induction starting at $k=1$ with multiplier $(2k+1)/(2k+2)$. Let $J$ indicate that $r$ further bits are all zero and take $f=1-J+Jg$.

Each data bit has influence $u_k/Q$ and linear coefficient of that same magnitude. Each selector bit has influence $1/Q$ since the other $r-1$ bits must be zero and $g$ is negative half the time. Thus $I(f)=(Nu_k+r)/Q$ is bounded above and below by positive absolute constants, for example $1\le I\le4$. The nonempty singleton data labels alone contribute
$$
                  N(u_k/Q)^{2-2\theta}\asymp_\theta Q^{4\theta-2}
$$
to (1), with $1^\alpha=1$. For every fixed $\theta>1/2$ this grows without bound, using only positive probabilities. At $\theta=1/2$ these singleton contributions equal the data influence. Thus extrapolating to any larger exponent parameter is impossible in any of the proposed weighted variants.

With no gate, ordinary majority shows that the power $2\theta$ in the large-$I$ statement following (5) cannot be decreased. Its influence is of order $\sqrt N$ and its singleton contribution has order $N^\theta$. It also gives
$\sum_{d>0}p_S L_S/d\gtrsim\ln I$ from the first level. Both families have bounded FEI ratios if one uses, for example, the direct estimate below. They do not refute FEI.

**Direct check of bounded entropy ratios for these examples.** For odd majority the coefficient at a set of size $2j+1$ has magnitude $u_k\binom kj/\binom{2k}{2j}$, and even coefficients vanish. This follows by taking the tie derivative in one selected variable. On a tie the sum of all products of $2j$ of the other bits is the coefficient of $z^{2j}$ in $(1-z^2)^k$. Averaging over the choices gives the formula. Therefore the level mass is
$$
  W_{2j+1}
  =\frac{2k+1}{2j+1}u_k u_j u_{k-j},\qquad u_0=1 ,
$$
by the factorial identities. The entropy of the level number is at most $\log(k+1)$, and the conditional law on each level is uniform. For $j\le k/2$, $W_{2j+1}\le C_1(j+1)^{-3/2}$ for an absolute constant by the preceding binomial estimates. Thus its internal level contribution is at most
$C_2(j+1)^{-1/2}\ln(eN/(2j+1))$ using $\binom Nd\le(eN/d)^d$. Summing costs $O(\sqrt k)$ by comparison with the integral of $x^{-1/2}\ln(eN/x)$ from zero to $N$. For $j>k/2$ the mass is at most $C_3/(k\sqrt{k-j+1})$, so using $N\ln2$ for the logarithm of the level size again costs $O(\sqrt k)$. Hence $H(g)=O(\sqrt k)$ in nats, of order at most its influence. The gated sign has a data frequency marginal $(1-1/Q)\delta_\emptyset+(1/Q)p_g$ by averaging over the control assignments. The remaining selector labels, conditional on nonempty data, have entropy at most $r\ln2$. On empty data the squared coefficients are those of $1-J$, whose nonempty mass is $1/Q-1/Q^2$. Consequently $H(f)\le H(g)/Q+O((r+1)/Q)=O(1)$ by splitting into the empty case, the data case and the nonempty selector-only case.

## 4. The gap to FEI

By Jensen, (5) gives an upper bound of order $\ln(2+I)$ on $\sum_{d>0} p_S L_S/d$ for $I\ge1$, with absolute constants by choosing $\theta,\kappa$ once. Indeed one may include a sentinel of probability $p_\emptyset$ with $X=0$ before applying Jensen. The preceding example shows the logarithmic growth can be necessary. The nonempty part of the original entropy is $\sum_{d>0}p_S d X_S$. The empty-label contribution is at most $1-p_\emptyset\le I$ in nats.

Extending (1) to $\alpha=1$ for even one $\theta>0$ would imply FEI by Jensen under the probability law $d p_S/I$. Ordinary majority obstructs such an extension at $\theta=1/2$ as examined in [the endpoint analysis](ENDPOINT.md). The case $\alpha=1$ and $0<\theta<1/2$ is unresolved here. A uniform bound on $\sum_{d>0} p_S d X_S/I$ is still required for $I>0$.
