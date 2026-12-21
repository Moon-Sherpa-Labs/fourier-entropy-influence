# Exact averaging of the cancellation term

Use [GENERATOR](GENERATOR.md) on any sign of $n$ fair inputs. Write $I_0,H_0$ for its original influence and entropy in nats. Take $0\le q\le Q=2/3$. Independently give each coordinate a uniform bias in $[-1,1]$ with probability $3q/2$, and otherwise fix the coordinate at a fair random endpoint. A bar denotes expectation under this rule. In particular $\bar I=q I_0$. Write
$$
 A=\sum_{i\ne j} A_{ij},\quad \Delta=\sum_{i\ne j}\Delta_{ij},\quad
 P=\sum_i P_i,\qquad F=G-\mathcal D .
$$
All sums in $A,\Delta$ are over ordered pairs. Fixed sites are deleted. The quantities involving logarithms of ratios are used only almost everywhere on each product face.

## 1. Integration by parts and integrability

For a scalar function $g$ continuous through both endpoints with absolutely continuous first derivative,
$$
 \int_{-1}^1 \frac{1-y^2}2\,g''(y)\,\frac{dy}2
     =\frac{g(-1)+g(1)}2-\int_{-1}^1 g(y)\,\frac{dy}2 .
$$
At the endpoints use the generator value zero. By separate affinity in the mixing weights, $\overline{L g}=-q\,\partial_q\bar g$ for $G,H,\mathcal D$ and the conditional entropies, interpreting this as a sum of one-dimensional integrations.

Here are details for possible singularities. In one varying coordinate each mass has the form $c(a+by)^2$ or $c(1-y^2)$, $0\le c\le1$, and the pair masses for a deleted label bit are sums of such terms. In $G$ the varying terms are multiples of $\phi(a+by)$ or $1-y^2$. In the entropy of a marginal they are $\eta(m(y))$, $\eta(r)=-r\ln r$, with $m$ nonnegative quadratic or of lower degree. Interior zeros are at least double unless $m$ vanishes identically. The derivative is continuous through these zeros and the second derivative has at worst an integrable logarithm. At a simple endpoint zero, the first derivative can diverge logarithmically, but $(1-y^2)g'(y)\to0$ and $(1-y^2)g''(y)$ is integrable. Thus the same identity holds by truncation. Identically zero terms contribute zero.

For absolute integrability on a fixed face, $A_{ij}\le\sum_T l=v_j$ by Cauchy–Schwarz and $P_i\le\pi_i$ since $(a-x_i b)^2\le(a^2+u_i b^2)/u_i$. Each log of a nonzero polynomial amplitude is absolutely integrable on the product of intervals. For the multilinear polynomials here, condition on a variable with nonzero polynomial slope $b$ and use
$\ln^-|a+yb|\le\ln^-|b|+\ln^-|y+a/b|$ with $\ln^-t=\max(0,-\ln t)$. The last term has bounded integral uniformly in its shift. Induction proves the assertion, the constant case being immediate. The positive part is bounded. Logs of masses also involve $\ln(1-y^2)$, which is integrable. A positive marginal mass dominates one nonzero component and is at most one. These facts cover $J,\mathcal B,\Delta$ and by the displayed identities of GENERATOR justify the integrations. All barred quantities are polynomials in $q$ for each fixed finite sign.

## 2. Two cancellations

For fixed exterior biases and $i$, average $L_i H(S_{-i})=-2P_i$ over uniform $x_i$. The resulting $2\mathbb E P_i$ equals the difference of the mean pair entropy and its endpoint average. In the notation $b_T=a+x_i b$, $b_{T+i}=b$ the pair mass is $u_T(a^2+b^2+2x_i ab)$. The linear term in the log of $u_T$ cancels. Consequently
$$
   2\bar P=q\sum_i\mathbb E_{-i}\sum_{T\not\ni i}u_T\Gamma_{\rm unif}(a,b)
              \le 2q I_0 ,                                        \tag{1}
$$
by [BIASES §2](../curvature/BIASES.md). In fact
$$
          \overline{\mathcal B}+2\bar P=3q I_0 .                  \tag{2}
$$
To prove this without differentiating a singular conditional probability, subtract $L_i H(S_{-i})$ from $L_i H$ to get $L_i E_i=-J_i-2\pi_i+2P_i$ when $i$ is live. Its uniform mean is $-\mathbb E E_i$ since at both endpoints $E_i=0$. Average over the other coordinates and multiply by $3q/2$. This proves (2) since $\mathbb E_{-i}\pi_i=I_i(f)$.

Apply the averaging identity to (1) and (4) of GENERATOR, use (2), then subtract. This yields
$$
 \boxed{\begin{aligned}
   q\bar G'-\bar G&=2\bar P-\overline{\mathcal D},\\
   q\overline{\mathcal D}'&=2\bar P+\bar\Delta-2\bar A,\\
   q\bar F'-\bar F&=2\bar A-\bar\Delta .
 \end{aligned}}                                                    \tag{3}
$$
Exactly one live variable gives a constant or a signed projection. In the latter case $G=\phi(x_i)$ and its uniform mean is $2/9$. Hence $\bar F/q\to I_0/3$. At most one live site gives $P=\mathcal D=A=\Delta=0$. Their means are $O_f(q^2)$, which also follows for $A,\Delta$ by requiring two specified variables to survive. No uniformity over $n$ is needed here.

## 3. The exact integral and the gap

Define
$$
    Z_f(q)=\int_0^q (1-s/q)\frac{2\bar A(s)-\bar\Delta(s)}{s^2}\,ds ,
            \qquad 0<q\le Q.
$$
Integrate the third line of (3), then integrate $\bar G'=(\bar F+2\bar P)/q$ from zero. The integrals have no singularity after the cancellations just checked. Thus
$$
 \boxed{\displaystyle
   \frac{\bar G(q)}q=\frac{I_0}3+Z_f(q)+
              \frac1q\int_0^q\frac{2\bar P(s)}s\,ds .}              \tag{4}
$$
The last term belongs to $[0,2I_0]$. For the hard restriction experiment retaining each coordinate with probability $q$, let $B(q)$ denote its mean entropy divided by $q$. By [SHARP](../curvature/SHARP.md) $|B(q)-\bar G(q)/q|\le I_0$. By [FLOW §2](../splitting/FLOW.md), converted to nats, $H_0\le B(q)+2I_0\ln(1/q)$. For signs on up to $n$ sites $B(q)\le C_n I_0$ by averaging restricted influences. Therefore
$$
    H_0-(10/3+2\ln(3/2)) I_0
       \le Z_f(Q)\le (C_n+2/3) I_0 .                              \tag{5}
$$
In particular **a uniform upper bound on $Z_f(Q)/I_0$ is equivalent to universal FEI**. Both constants are explicit. The signs of the integrands matter. [OBSTRUCTION](OBSTRUCTION.md) proves that each of the two nonnegative integrals separately can be much larger than $I_0$.

There is a sharper version. In [PARITY (1)](../curvature/PARITY.md), the subtracted term is $I_0/3$ after division by $q$, and the remaining error at the uniform law is at most $I_0(1/3+1/5)$ since the uniform average of $y^2(1-y^2)$ is $2/15$. Thus
$$
       Z_f(Q)\le B(Q)\le C_n I_0,\qquad
       H_0\le Z_f(Q)+(2+1/3+1/5+2\ln(3/2)) I_0 .                  \tag{6}
$$
The entire argument works within a fixed finite sign. Only the inequalities in (5) and (6) are used before taking a supremum over dimensions.
