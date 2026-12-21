# The all-dimension supremum at zero graph cutoff

This resolves the finite-dimension supremum question left in [ZERO §1](../leveled/ZERO.md). It does **not** identify the maximum-sensitivity constant with the average-influence constant. Use expectation-normalized Walsh coefficients on uniform binary inputs, with entropy in nats. Define
$$
   T(g)=\sum_{\widehat g(s)\ne0}\widehat g(s)^2
                \ln\frac{\|g\|_2^2}{\widehat g(s)^2},\qquad T(0)=0.
$$
This functional includes its mass factor. For a sign, $H=T$. Write $s_+(g)$ for the maximum over inputs of the number of neighbors with a different **value** of $g$. In particular on signs this is maximum sensitivity. Set $C_0=\sup_{f\text{ nonconstant sign}} H(f)/s_+(f)$, in all finite dimensions.

**Theorem.** For every real table $|g|\le1$ with $s_+(g)>0$,
$$
                 T(g)/s_+(g)\le C_0 .                            \tag{1}
$$
More generally, on any fixed partition of a fair cube, maximizing $T$ over bounded tables constant on its parts costs no more than the limiting entropy per copy attainable by signs constant on parts of product partitions.

Consequently for the graph test $V_d(\lambda)$ of [LIMITS §3](../leveled/LIMITS.md), where $B$ has degree $d^2-d$ and its complement $A$ degree $d$,
$$
 \boxed{\displaystyle
 \sup_{d\ge2}\lim_{\lambda\downarrow0} V_d(\lambda)
   =\sup_{d\ge2}V_d(0)=\lim_{d\to\infty}V_d(0)=C_0 .}             \tag{2}
$$
This strengthens the earlier additive $3/d$ upper estimate to $V_d(0)\le C_0$ for **every** $d$. The opposite order $\lim_{\lambda\downarrow0}\sup_d V_d(\lambda)=C$ is the average-influence reduction. Equality or strict inequality of $C_0$ and $C$ remains unresolved here.

## 1. A stationary point on the bounded cube

Fix any partition. The feasible real tables are constant on its parts and have values in $[-1,1]$. A maximizer $g$ of $T$ exists by continuity and compactness. If its value is zero the assertion is immediate. Otherwise at least one part is saturated, since $T(cg)=c^2 T(g)$. Let $R$ be the union of all saturated parts and $C_1,\ldots,C_k$ the other parts, all nonempty. Write
$$
 h=g\mathbf1_R,\qquad b=g-h,\qquad
 A=\Pr(R)=\|h\|_2^2>0,\quad
 \mu_i=\Pr(C_i),\quad \mu=\sum_i\mu_i=1-A,\quad B=\|b\|_2^2\le\mu .
$$
In §§1–3 the letters $A,B$ denote scalars only. Define $u_i=\mathbf1_{C_i}$. The following is a probability law by Parseval,
$$
                q_s=\widehat h(s)^2+\sum_i\widehat u_i(s)^2.
$$
We claim
$$
                              T(g)\le H(q).                     \tag{3}
$$
For $\mu=0$ this is equality. For $B=0$ it follows from concavity of entropy applied to the mixture of the normalized squared spectra with weights $A,\mu_i$. In general the same mixture gives
$$
                     H(q)\ge T(h)+\sum_i T(u_i).                 \tag{4}
$$
Assume $B>0$. Write $L(t)=T(h+t b)$, $m(t)=A+t^2B$ by disjoint supports. Small changes of $t$ on either side of 1 are allowed because each unsaturated value has strict slack and there are finitely many. Thus $L'(1)=0$. Put $a_s(t)=\widehat h(s)+t\widehat b(s)$. Differentiating $m\ln m-\sum_s a_s^2\ln a_s^2$ gives almost everywhere
$$
 \begin{aligned}
 L''(t)
   &=2\sum_s\widehat b(s)^2\ln\frac{m(t)}{a_s(t)^2}
                  -4B+\frac{4t^2B^2}{m(t)}\\
   &\ge 2T(b)-\frac{4AB}{A+t^2B}.
 \end{aligned}
$$
The inequality is nonnegativity of relative entropy from the normalized squared spectrum of $b$ to that of $h+t b$. Zero weights are omitted. Identically zero coefficients contribute nothing. An isolated root has only a logarithmic singularity in the second derivative, locally integrable, and the first derivative extends continuously there. Integrating by parts on the resulting intervals,
$$
 \boxed{\displaystyle
 T(g)-T(h)=L'(1)-\int_0^1 t L''(t)\,dt
             \le 2A\ln(1+B/A)-T(b).}                            \tag{5}
$$
The stationary condition is essential for this form of the argument.

## 2. Paying for the loss in (5)

We prove the scalar inequality needed to combine (4) and (5),
$$
                    T(b)+\sum_i T(u_i)\ge 2A\ln(1+B/A).          \tag{6}
$$
Cauchy–Schwarz on the support of $b$ gives $\widehat b(s)^2/B\le\mu$, so $T(b)\ge B\ln(1/\mu)$. For an indicator of mass $x$, its normalized squared spectrum has empty mass $x$ and every mass is at most $x$. Each nonempty mass is also at most $(1-x)^2/x$ by taking the complementary indicator. Thus its $T$ is bounded from below by
$$
  F(x)=
   \begin{cases}
        -x\ln x,&0\le x\le1/2,\\
        -x^2\ln x-x(1-x)\ln((1-x)^2/x),&1/2\le x<1,
   \end{cases}
$$
with $F(0)=0$.

**If $0<\mu\le1/2$**, the left side of (6) is at least $(B+\mu)\ln(1/\mu)$. The function $\ln(1+B/A)/(B+\mu)$ is increasing for $0\le B\le\mu$. The numerator of its derivative after multiplication by $(B+\mu)^2$ is $(B+\mu)/(A+B)-\ln(1+B/A)$, decreasing to $2\mu+\ln A\ge0$ since $-\ln A\le\mu/A\le2\mu$. At $B=\mu$ the desired comparison reduces to $-\mu\ln\mu\ge-A\ln A$. The difference is concave on $[0,1/2]$ with zero endpoints, by its second derivative $-1/\mu+1/(1-\mu)$.

**If $1/2\le\mu<1$**, the function $2A\ln(1+B/A)+B\ln\mu$ is increasing up to $B=\mu$ since its derivative is at least $2A+\ln\mu\ge 2A-A/\mu\ge0$. So it suffices to prove
$$
    \sum_i F(\mu_i)\ge G(\mu),\qquad
    G(x)=-2(1-x)\ln(1-x)+x\ln x.                              \tag{7}
$$
For $1/2\le x<1$ we have
$$
  F(x)-G(x)=2\big[x^2\ln(1/x)-(1-x)^2\ln(1/(1-x))\big]\ge0.
$$
For the sign, divide the bracket by $x(1-x)$. It becomes the integral on $[0,1]$ of $x/(1-(1-x)t)-(1-x)/(1-xt)$, whose numerator over a common denominator is $(2x-1)(1-t)$.

On that same interval of $x$, $G'(x)\le G'(1/2)=3-3\ln2<1$, since $G''(x)=1/x-2/(1-x)\le-2$. Consequently
$$
                G(x+y)-G(x)\le y-y^2\le -y\ln y
                         \quad(0\le y<1-x) .                    \tag{8}
$$
If one part has mass $x\ge1/2$, the other parts have total $y=\mu-x\le1/2$ and contribute at least $-y\ln y$ by merging. This proves (7) using (8). If all parts have mass at most $1/2$, the sum of their $-z\ln z$ is at least $F(1/2)+F(\mu-1/2)$. Indeed transferring mass from a smaller positive entry to a larger one until the former is zero or the latter reaches $1/2$ only decreases this concave sum. Now use (8) at $x=1/2$. This proves (7), then (6) and (3). No sign spectrum hypothesis on the interior values was used.

## 3. Product signs with controlled sensitivity

Let $u_0=h$ and $u_i$ for $i\ge1$ as above. Their supports partition the cube and on their respective supports they are signs. On $m$ copies, for each tuple $\mathbf i$ take an independent fair sign $\xi_{\mathbf i}$, and use
$$
              f_\xi(x_1,\ldots,x_m)=
                \sum_{\mathbf i}\xi_{\mathbf i}\prod_{j=1}^m u_{i_j}(x_j).
$$
Exactly one summand is active at every input, so $f_\xi$ is a sign. It is constant on each part of the original product partition. This holds even when $h$ is negative on some of the original parts. For each label tuple $\mathbf s$ put $Z=\widehat f_\xi(\mathbf s)$ and $p_\mathbf s=Z^2$. With $Q=q^{\otimes m}$, independence gives
$$
     \mathbb E_\xi p_\mathbf s=Q_\mathbf s,\qquad
     \mathbb E_\xi p_\mathbf s^2
      =3 Q_\mathbf s^2-2\sum_{\mathbf i}
                   \prod_j\widehat u_{i_j}(s_j)^4\le3Q_\mathbf s^2.
$$
The middle identity counts paired indices in the fourth moment. For $Q_\mathbf s=0$ the coefficient vanishes surely. Jensen twice, first under $p$ and then in $\xi$, gives
$$
     mH(q)-\mathbb E_\xi H(f_\xi)
       =\mathbb E_\xi D(p\Vert Q)
       \le\ln\mathbb E_\xi\sum_{Q_\mathbf s>0}p_\mathbf s^2/Q_\mathbf s
       \le\ln3.
$$
This is the product rounding mechanism of [the partition argument](../vector/COARSENING.md), here with a signed saturated piece. The entropy of the average law alone would give the wrong direction. Some sign has entropy at least $mT(g)-\ln3$. A limit of maximum entropy per copy exists since multiplying two admissible signs gives superadditivity and the entropy is at most the input count times $\ln2$. Alternatively repeat any fixed block and use a constant sign on leftover copies.

For (1) start with the partition into equal-value sets of the **given** table $g_0$, then maximize as in §1. Every sign above has sensitivity at most $m s_+(g_0)$ because flipping any coordinate keeping the original value in its block leaves the part unchanged. The entropy is at least $mT(g_0)-\ln3$ for a suitable choice. Divide by $m$ and let $m$ increase. For constant tables the claimed entropy inequality is trivial without division.

## 4. The graph boundary and order of limits

At zero Laplacian cutoff the admissible bounded tables are constant on connected components of the heavy graph, by the vanishing sum of squared differences. They have $s_+(g)\le d$ and (1) gives $V_d(0)\le C_0$. At any fixed $d$ only finitely many graphs and eigenvalues occur, so $\lim_{\lambda\downarrow0}V_d(\lambda)=V_d(0)$.

For the lower limit, fix any nonconstant sign with maximum sensitivity $s_+$. Take $\lfloor(d-1)/s_+\rfloor$ disjoint copies in product with a fresh parity bit and complete all changing edges to a $d$-regular light graph with $d$ unused directions as in [TWO](TWO.md). This fits the $d^2$ cube for all large $d$ at fixed seed and has no heavy changes. Divide its entropy by $d$, pass to the lower limit, then take the seed supremum. This proves (2), including possible infinity. It gives no uniform positive spectral gap as $d$ varies, and no result replacing $C_0$ by the average-influence constant at zero cutoff.
