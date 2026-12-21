# A sufficient condition involving one degree moment

Here $f$ is a sign on the uniform binary cube, $p_s=\widehat f(s)^2$, $D=|S|$ for $S\sim p$, $I=\mathbb E D$ and $H=H(S)$ in nats. Suppose $I>0$. Write $v=\Pr(D>0)$, $m=I/v$, and let $\mathbb E_+$ denote expectation conditional on $D>0$. In particular $m\ge1$. For integer $K\ge2$ set
$$
    L_K=(\mathbb E_+D^K)^{1/K},\qquad
    b_K=\mathbb E_+D^2/(Km),\qquad L=\ln2.
$$
The following is a bound on the full entropy of a single sign. It uses the original sign, with no limiting change in the dimension.
$$
 \boxed{\displaystyle
 \frac{H}{I}\le 3 L+
     3\ln\left(\frac{e L_K}{m}(1+b_K)\right)
     +2(\ln 3+L)(1+b_K)+\frac{4}{e K m}.}                     \tag{1}
$$
Consequently a class with $K\ge a m$, $L_K\le A m$ for some integer $K\ge2$ chosen per sign has a dimension-free bound by substituting $A$ and $A^2/a$ for $L_K/m$ and $b_K$, respectively, and bounding the last term by $2/e$. Here $a>0,A\ge1$ are fixed. There is **no hypothesis on moments above this one**. See [the tests of the hypothesis](TAILS.md), including a family on which it fails even though every fixed standardized moment remains bounded. Constants have zero entropy and influence and require no conditional law.

## 1. Entropy within a degree

Write $P_d=\Pr(D=d)$, $w_d=P_d/v$ for $d\ge1$, and $M_k=\mathbb E\binom Dk$ for $k\ge1$. Conditional on $D=d$ with $P_d>0$, take a uniform $k$-subset $T$ of $S$, for $1\le k\le d$. Denote this conditional law by $u$, its entropy by $H_k^{(d)}$, and the entropy of $S$ at this degree by $H_d$. Then
$$
 \frac{k}{d}H_d+\frac{k}{d}\ln(d!)-\ln(k!)
 \ \le H_k^{(d)}
 \ \le 3\ln M_k+
    2\left(\ln\frac1{P_d\binom dk}+(d-k)\ln3+(k-1)L\right).     \tag{2}
$$
For the lower bound order the occupied sites uniformly. The entropy of the first $k$ positions is at least $k/d$ of the entropy of the whole list, since successive conditional entropies decrease by exchangeability and conditioning. Subtract the entropy of the random order of those $k$ positions. The factorial correction is nonnegative by the increasing means of $\ln j$ for $1\le j\le k$.

For the upper bound put $r_T=\Pr(S\supseteq T)$ and $r_{T,d}=\Pr(S\supseteq T,D=d)$ in the **original** law. Then
$$
           r_{T,d}=P_d\binom dk u_T,\qquad
           \sum_{|T|=k}r_T=M_k.
$$
For the signed half-difference $g=\mathbb E_{x_T} f\chi_T$ on the other sites, Parseval gives $\mathbb E g^2=r_T$ and its projection onto degree $d-k$ has squared norm $r_{T,d}$. Nonzero values of $g$ have magnitude at least $2^{1-k}$ by integer spacing. Thus its support has probability at most $4^{k-1}r_T$.

Let $h$ be the normalized projection onto that degree when $u_T>0$. A polynomial of degree at most $j$ on a sign cube satisfies $\|h\|_4\le3^{j/2}\|h\|_2$. To see this, induct on dimension, with constants immediate. Split $h=A+xB$, where $B$ has degree at most $j-1$. Averaging the fourth power first in $x$ gives $A^4+6A^2B^2+B^4$. By Cauchy–Schwarz this gives $\|h\|_4^2\le \|A\|_4^2+3\|B\|_4^2$ and the induction applies. Consequently
$$
 \sqrt{r_{T,d}}=\mathbb E gh
 \le\sqrt{r_T}\|h\|_4\,\Pr(g\ne0)^{1/4}
 \le 3^{(d-k)/2}\,2^{(k-1)/2}\,r_T^{3/4}.                       \tag{3}
$$
Equivalently $r_{T,d}^2\le9^{d-k}4^{k-1}r_T^3$. This use of the fourth moment acts on a **projection**, while integer spacing acts on the **full derivative**. Applying the lattice condition to the projection would be unjustified.

By relative entropy to the probability $r_T/M_k$, $H_k^{(d)}\le\ln M_k+\mathbb E_u\ln(1/r_T)$. From (3) the last expectation is at most
$$
 \tfrac23\left[H_k^{(d)}+\ln\frac1{P_d\binom dk}
                     +(d-k)\ln3+(k-1)L\right].
$$
Move the entropy term to the left to obtain (2). This argument differs from a bound for one prescribed frequency cell such as [the earlier projection estimate](../principal/CELLS.md) by summing over the random $k$-subset of the label at each degree.

## 2. Just one moment

Take $k=\min(d,K)$. Since $\binom Dk\le(e D/k)^k$ and conditional moment norms increase in their order,
$$
        M_k\le v(e L_K/k)^k,\qquad P_d=v w_d .
$$
Use (2) and drop $\ln v\le0$, $-2\ln\binom dk\le0$ and the nonnegative factorial correction to obtain
$$
         H_d\le 3d\ln(eL_K/k)+2(d/k)\ln(1/w_d)
                                      +2(\ln3)d^2/k .            \tag{4}
$$
The cap on $k$ is important when there is very little mass at a large degree. Under the law $w$,
$$
\begin{aligned}
 \mathbb E_+(D^2/k)&\le m(1+b_K),\\
 \mathbb E_+ D\ln(e L_K/k)&\le m\ln(e L_K/m)+m\ln(1+b_K),\\
 \mathbb E_+ (D/k)\ln(1/w_D)&\le Lm(1+b_K)+2/(eK).
\end{aligned}
$$
For the second, use convexity on $D\ln D$ and Jensen on $\ln(D/k)\le\ln(1+D/K)$ under the law $d w_d/m$. For the third, $D/k\le1+D/K$ and the probability $2^{-d}$ on positive integers gives $H(w)\le Lm$. Also
$$
       \sum_{d\ge1} d w_d\ln(1/w_d)\le
             L\mathbb E_+D^2+\sum_{d\ge1}d 2^{-d}/e
$$
by $x\ln(y/x)\le y/e$ for positive $x,y$.

Finally $H=H(D)+v\mathbb E_+ H_D$ where the term inside the expectation denotes $H_d$ evaluated at $d=D$. The degree entropy $H(D)\le3 L I$ follows by using $H(D)=h(v)+v H(w)$ and the [indicator bound](../sampling/ENVELOPE.md) $h(v)\le2 L I$. Combining with (4) proves (1).

## 3. A quantitative obstruction for large ratios

Suppose $M_{\rm ratio}=H/I\to\infty$ along signs for which $\mathbb E_+D^2/m^2\le B$ for a fixed finite $B$. For every fixed $a>0$, (1) forces
$$
 \ln(L_K/m)\ge M_{\rm ratio}/3-O_{a,B}(1)
                      \qquad\text{for all }K\ge\max(2,am).
$$
This is a necessary tail condition, even if the degree is very sharply concentrated in probability. It remains necessary on sequences selected using [the narrow windows](../spacings/PARITY.md) **if** the second-moment condition holds. Control of the degree in probability alone does not imply that hypothesis. For any fixed seed, products of sufficiently many independent copies have $\mathbb E_+D^2/m^2\to1$ and exactly the seed's ratio. Thus hypothetical unbounded ratios could always be witnessed with bounded second-moment ratio. The second moment alone gives no uniform control on $L_K/m$ for $K$ growing with $m$.
