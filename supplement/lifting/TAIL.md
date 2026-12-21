# A quantitative tail from the change-of-basis comparison

Use natural logs and a Boolean sign $f$ on a product of independent sign inputs with means $x_i\in(-1,1)$. Deterministic inputs can be substituted first. Let $p_S$ denote squared orthonormal coefficients, $v_i=1-x_i^2$, $v_S=\prod_{i\in S}v_i$, $B_i=\ln((1+|x_i|)^2/v_i)$, $d=|S|$, $\mu_i=\sum_{S\ni i}p_S$, and $I=\sum_i\mu_i$. Thus $p_S=v_S b_S^2$ for the raw averaged signed derivatives in [GATES](../composition/GATES.md). Here $\mu_i$ is the flip probability times $v_i$. The fair case is exactly [the earlier normalization](../extremal/NORMALIZATION.md).

## 1. Statement

On a fair cube with $I>0$, let $\nu(S)=d p_S/I$ on nonempty labels of positive mass, and write
$$
              Y(S)=\frac{\ln(1/p_S)}d-2\ln d .
$$
There is a numerical constant $K$ such that
$$
 \boxed{\displaystyle \Pr_\nu(Y\ge x)\le K(1+x)e^{-x/2}
                                     \quad (x\ge0).}               \tag{1}
$$
For example $K=e^9$ suffices. The bound determines a uniform rate as the exponent approaches one half in [the earlier moment theorem](../selection/BOUNDARY.md). It implies for every $0<\theta<1/2$
$$
 \sum_{d>0} d^{1-2\theta}p_S^{1-\theta/d}
   \le I\left[1+K\theta\left(\frac1{1/2-\theta}
                                  +\frac1{(1/2-\theta)^2}\right)\right].     \tag{2}
$$
At the exponent one half it gives
$$
   \sum_{d>0}\frac{p_S^{1-1/(2d)}}{(1+Y_+)^{2+\epsilon}}
           \le \big[1+K/(2\epsilon)\big] I
                       \qquad(\epsilon>0).                        \tag{3}
$$
All sums omit zero masses. None of these estimates bounds $\mathbb E_\nu[\ln(1/p_S)/d]$ by an absolute constant. That is the remaining FEI question after the empty probability is handled.

For product biases the same conclusions on the tail hold for a modified variable specified in §5, with an additional price. The proof retains this bias dependence.

## 2. A restriction chosen using the binary entropy of the fractions

Fix $1<\beta\le2$, put $\delta=\beta-1$, $\epsilon_0=\delta/2$, $M=4/\delta$. Define
$$
  C_{k,j}=
  \begin{cases}
    (1+\epsilon_0)(A_{\beta/(1+\epsilon_0)}+B_j),& k=1,\\
    A_{\beta k}+B_j,&k\ge2,
  \end{cases}
 \qquad
 A_L=L\ln((L+1)/(L-1)).
$$
For any submeasure $r_S=p_S a_S$ on nonempty labels ($0\le a_S\le1$) write
$$
 \begin{aligned}
 H_v&=\sum_{d>0}r_S\ln(v_S/r_S),&
 P&=\beta\sum_{d>0}d p_S h(a_S),\\
 m_i&=\sum_{S\ni i}r_S,&
 m&=\sum_i m_i,\qquad
 Z=\sum_{i\ne l}r_{\{i\}}r_{\{l\}},\\
 q_2&=\sum_{d\ge2}r_S,&
 J&=\sum_{d>0}(d-1)r_S .
 \end{aligned}
$$
Use zero for zero terms. Here $h$ is binary entropy in nats. In contrast to the quadratic penalty in BOUNDARY, $P$ enters with positive sign.

When fixing direction $j$, pair $T,T+j$ with $j\notin T$, $k=|T|\ge1$. Write $w=p_T+p_{T+j}$, $W=r_T+r_{T+j}$, $\tau=r_{T+j}/W$. Apply [TRANSFER](TRANSFER.md) on the single bit $j$ to the coefficient of $T$ as a function of the fixed value divided by $\sqrt w$. Its two squared coefficient masses are $p_T/w,p_{T+j}/w$. Use the fractions $a_T,a_{T+j}$, with $L=\beta k$ for $k\ge2$ and $L=\beta/(1+\epsilon_0)>1$ at $k=1$. Omit $w=0$ and set child fractions to zero for $W=0$. In the children the chosen mass at $T$ is $r'_T=p'_T b$ with mean $W$, and the unselected law $p'$ is the child's actual squared spectrum. Write
$$
    D_{j,T}=\mathbb E_j [(r'_T/W)\ln(r'_T/W)]
$$
for $W>0$ and zero otherwise. Multiplying the transfer estimate by $w$, with an extra factor $1+\epsilon_0$ at $k=1$, gives
$$
 (1+\epsilon_0\mathbf1_{k=1}) W D_{j,T}
 +\beta k[p_T h(a_T)+p_{T+j}h(a_{T+j})-\mathbb E_j p'_T h(b)]
                        \le C_{k,j}r_{T+j}.                        \tag{4}
$$
The child empty label is not selected. In particular these updates preserve all surviving selected masses in expectation and each child remains dominated by its own spectrum.

## 3. Two error terms

Let $\mathcal L U=(n-1)U-\sum_j\mathbb E_j U^{\rm child}$. In the next sums over pairs require $T\ne\emptyset$. As in [the equal-mean calculation](../selection/BOUNDARY.md), expansion gives
$$
 \begin{aligned}
 \mathcal L H_v
 &=\sum_{j,T}W[h(\tau)+D_{j,T}]
                         -\sum_{d\ge2}r_S\ln(1/r_S),\\
 \mathcal L P
 &=\sum_{j,T}\beta k[p_T h(a_T)+p_{T+j}h(a_{T+j})
                                     -\mathbb E_j p'_T h(b)] .
 \end{aligned}
$$
Indeed the loss of each singleton in its own direction cancels in the entropy identity. The term $\sum r_S\ln v_S=\sum m_i\ln v_i$ has $\mathcal L$ equal to zero by projection. In particular there is **no** net payment of $\ln(1/v_j)$ available from this term at a merge. In the penalty identity the extra unit of degree in each upper member cancels exactly against the subtracted parent $P$.

The dummy-mass argument of §3 of BOUNDARY is purely entropic. Adding $M$ to the empty label, applying the chain rule and removing the empty pairs gives
$$
       \sum W h(\tau)-\sum_{d\ge2}r_S\ln(1/r_S)
                  \le[1+\ln(M+1)]q_2+Z/(2M).                    \tag{5}
$$
In detail the excess is at most $L(q)-\sum_i L(r_{\{i\}})$ for $q=\sum r_S$ and $L(t)=(M+t)\ln(M+t)-M\ln M$. Bound the first derivative by $1+\ln(M+1)$ on $[0,1]$ and the second by $1/M$. The cross term from pairs of distinct singleton masses is $Z/(2M)$.

For $Z$ we need a different covariance bound, valid even for very rare values of the fixed bit. We claim
$$
 \mathcal L Z
 \ge Z-8q_2-4\sum_{j,T:\,|T|=1} W D_{j,T}.                        \tag{6}
$$
Fix $j$, and index the singleton child masses and their means by $i\ne j$. Denote them by $Y_i=r'_{\{i\}}$ and $W_i=r_{\{i\}}+r_{\{i,j\}}$. Both sums over $i$ are at most one. Thus
$$
 \mathbb E_j\Big(\sum_i |Y_i-W_i|\Big)^2
 \le4\sum_i\mathbb E_j(\sqrt{Y_i}-\sqrt{W_i})^2
 \le4\sum_i W_i D_{j,\{i\}} .
$$
The first step uses Cauchy–Schwarz after factoring the difference of squares. For the second, $t\ln t-t+1\ge(\sqrt t-1)^2$ follows from $u\ln u-u+1\ge0$ at $u=\sqrt t$. This bounds the total cross covariance of the distinct singleton products. Replacing original surviving singleton masses by their means $W_i$ increases their ordered product sum by at most $2\sum_{i\ne j}r_{\{i,j\}}$, by comparing squares of the sums. Summing over $j$ costs at most $4q_2$, in particular at most $8q_2$. Each original ordered pair survives $n-2$ times. This proves (6), also trivial in dimension one.

## 4. Induction

Put $D_0=1+\ln(M+1)+4/M$ and
$$
        G(S)=\sum_{j\in S}\sum_{k=1}^{d-1} C_{k,j}/k
$$
with empty sums zero. The projection identity gives
$$
 \mathcal L \sum r_S G(S)=\sum_{|S|\ge2} r_S\sum_{j\in S} C_{d-1,j}.
$$
Indeed the bracket for each $S$ of size $d\ge2$ is $(d-1)G(S)-\sum_{i\in S}G(S-i)$. Each summand indexed by $j$ survives exactly $d-1$ of the smaller sets. Also $\mathcal L J=q_2$, $\mathcal L m=0$, and $\mathcal L \sum_i m_i\ln(\mu_i/m_i)\ge0$ by log-sum applied separately to the children for each $i$.

Since $2/M=\epsilon_0$, (4)–(6) imply $\mathcal L U\le0$ for
$$
 U=H_v+P-Z/(2M)-D_0J-\sum r_S G(S)
             -\beta m-(1+\beta)\sum_i m_i\ln(\mu_i/m_i).
$$
At zero bits or a constant all terms vanish. At one bit the only nonconstant sign is a signed input, with nonempty probability $\mu_1=v_1$. Its entropy term is $m\ln(\mu_1/m)$ and $P\le\beta m[1+\ln(\mu_1/m)]$. Thus $U\le0$ in the base cases and by induction in every dimension. Since $Z,J\le m$, this proves for every selection
$$
 \boxed{\displaystyle H_v+P\le
   \sum r_S G(S)+(\beta+D_0+1/(2M))m+
                      (1+\beta)\sum_i m_i\ln(\mu_i/m_i).}            \tag{7}
$$
## 5. Tail constants and limitations

Use $A_{\beta k}\le 2+1/k^2$ for $k\ge2$ by the log series, since the excess is at most $2/[3((\beta k)^2-1)]$. Also $(1+\epsilon_0)A_{\beta/(1+\epsilon_0)}=\beta\ln((3\beta+1)/\delta)$, $\sum_{k\ge2}1/k^3\le1/4$ by the integral bound after the first term, and $\sum_{k=2}^{d-1}1/k\le\ln d$. Hence for $d\ge1$
$$
  G(S)\le d\left[2\ln d+\beta\ln((3\beta+1)/\delta)+1/4\right]
         +(\mathcal H_{d-1}+1/2)\sum_{i\in S} B_i
$$
where $\mathcal H_j$ is the harmonic number with $\mathcal H_0=0$. On biased inputs replace $Y$ in (1) by
$$
  Y_x(S)=\frac{\ln(v_S/p_S)}d-2\ln d
               -(\mathcal H_{d-1}+1/2)\frac{\sum_{i\in S}B_i}{d}.
$$
At fair inputs this is exactly $Y$. Let $E=\{Y_x\ge t\}$ and take binary fractions $\mathbf1_E$. Then $P=0$ and $m/I=\Pr_\nu(E)$. For $m>0$ equation (7) and log-sum give
$$
 t\le \beta+D_0+1/(2M)+\beta\ln((3\beta+1)/\delta)+1/4
                              +(1+\beta)\ln(I/m).
$$
The first five terms together are at most $13+2\ln(1/\delta)$ using $M=4/\delta$, $1<\beta\le2$ and $\delta\ln(1/\delta)\le1/e$. For $t\ge0$ choose $\delta=1/(1+t)$. Since $t/2-t/(2+\delta)\le1/4$, this gives $\Pr_\nu(E)\le e^9(1+t)e^{-t/2}$. Zero tail mass is immediate.

On fair inputs integrate the bound against $\theta e^{\theta t}$ for $t\ge0$ and use $e^{\theta Y}\le e^{\theta Y_+}$ to obtain (2). For (3) the function $e^{t/2}/(1+t)^{2+\epsilon}$ on $t\ge0$ has positive derivative part at most $e^{t/2}/[2(1+t)^{2+\epsilon}]$. Integrate against the same tail and use the value one for $t\le0$ as an upper bound on $e^{t/2}$. These steps also yield the corresponding exponential estimates for $Y_x$ under product biases, with its stated corrections.

The price $2\ln d$ arises from the cumulative harmonic sum of local prices. [TRANSFER §5](TRANSFER.md) shows that the corresponding uniform one-bit premise cannot have a price below two. On biased bits the extra prices may be large. The weighted bound (7) does not remove either source of growth.
