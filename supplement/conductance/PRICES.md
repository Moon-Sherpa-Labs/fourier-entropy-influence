# How much information a weighted certificate can discard

Throughout use [DUAL](DUAL.md), real unit fields, $n\ge1$, $N=2^n$, nats. A price space $\mathcal B\subseteq\mathbb R^N$ is any linear space of functions of the Walsh label that contains constants. It is fixed before selecting the edge weights. Coefficients inside the space can depend arbitrarily on the weights. The input diagonal correction remains completely free subject to centering.

## 1. Which relaxation is being made

Define
$$
 H_{\mathcal B}(p)=\max_{q:\;\mathbb E_q b=\mathbb E_p b\ (b\in\mathcal B)} H(q),
 \qquad A_n(\mathcal B)=\sup_{v:V>0} H_{\mathcal B}(p)/V .
$$
Here $q$ is any probability law, with no sign or Gram realizability constraint. Let $D_{\mathcal B}$ be the minimum in DUAL (2) restricted to prices $b\in\mathcal B$. Then
$$
 \begin{split}
 D_{\mathcal B}(c)&=\max_{K\succeq0,\;K_{xx}=1/N}
                \{ H_{\mathcal B}(p)-\operatorname{Tr}(L_cK)\},\\
 4\sup_{c>0}D_{\mathcal B}(c)/R(c)&=A_n(\mathcal B)^2.             \tag{1}
 \end{split}
$$
For the second identity assume $\mathcal B$ contains degree $|s|$, so the constant field forces $q_0=1$. The proof of DUAL (4) then applies verbatim with $H_{\mathcal B}$ and $V$. The identity allows an infinite supremum.

Here is a finite-dimensional proof of the first identity. Any feasible dual pair gives the upper bound by the entropy comparison on $q$ followed by moment matching and the trace inequality on $K$. For the other direction choose a basis $1,b_1,\ldots,b_l$ of $\mathcal B$, writing $B(s)=(b_1(s),\ldots,b_l(s))$. Maximize $H(q)-\operatorname{Tr}(L_cK)$ over these $K$ and probability vectors $q$ subject to
$\mathbb E_q B-\mathbb E_p B=z$. The value $F(z)$ is concave with closed hypograph by compactness, and zero is interior to the domain since one may take $K=\mathrm{Id}/N$ and vary the strictly positive uniform $q$ in all simplex directions. Independence modulo constants gives full rank. As in DUAL §1 take a supporting supergradient $\lambda$ at zero, with the empty vector allowed if $l=0$. Then
$$
 F(0)=\max_{q,K}\{H(q)-\mathbb E_q b+\mathbb E_p b-\operatorname{Tr}(L_cK)\},
                      \qquad b=\lambda\cdot B ,
$$
without a matching constraint. The first two terms maximize to $\ln\sum e^{-b_s}$ by the Gibbs distribution. For the last two let $u$ be their joint maximum over $K$. The diagonal domination argument of DUAL §1 gives $\operatorname{diag}a\succeq\sum_s b_sP_s-L_c$ with mean $u$. Thus $b-u$ and $a-u$ are a feasible price and correction, with log sum $F(0)$. This proves attainment and (1).

## 2. A sufficient set of coordinates and its loss

For $0\le k<n$ let $\mathcal B_k$ contain the span of $1,|s|$ and all individual label indicators $\mathbf1_{s=t}$ for $|t|\le k$. Then for every $p$,
$$
 0\le H_{\mathcal B_k}(p)-H(p)
 \le \ln(en/(k+1))\sum_{|s|>k}|s|p_s .
                                                                  \tag{2}
$$
Indeed the law on low labels, the remaining mass and its degree sum are fixed by the constraints. If there is positive remaining mass, its conditional mean degree $u$ is at least $k+1$. Any law on this tail has conditional entropy at most $n h(u/n)\le u\ln(en/u)$ by subadditivity over bits, concavity of binary entropy and $-(1-t)\ln(1-t)\le t$. Multiply by the tail mass and use nonnegativity of the original conditional entropy. This includes $k=n-1$, where the true loss is zero. A fixed total degree distribution can be included at no extra loss.

Since $\mathbb E_p|s|\le V$, the resulting comparison is
$$
 A_n\ \le\ A_n(\mathcal B_k)\ \le\ A_n+\ln(en/(k+1)).              \tag{3}
$$
Thus for **any fixed** $0<\delta<1/2$, even arbitrarily small, a uniform bound on $D_{\mathcal B_{\lfloor\delta n\rfloor}}/R$ using exactly that span would be equivalent to FEI by (1) and DUAL. The dimension is at most $2+\sum_{i\le\delta n}\binom ni\le 2+\exp(n h(\delta))$, using the binomial law with parameter $\delta$. One may prescribe an arbitrarily small positive exponential rate. This is a comparison with an unknown quantity. No finite bound uniform in $n$ on the right side of (3) has been proved here.

## 3. Sharp loss of the one-coordinate relaxation

Take $\mathcal B$ spanned by $1$ and the $n$ membership bits. Then $H_{\mathcal B}(p)=\sum_i h(\mu_i)$ for $\mu_i=\Pr_p(i\in S)$ by the independent product optimizer. Put $M=2^{n-1}$. Let $\rho$ be the interior maximizer of $h(t)/\sqrt t$, and $z=\min(\rho,1/M)$. Then
$$
                  A_n(\mathcal B)=\sqrt M\, h(z)/\sqrt z.         \tag{4}
$$
In particular for $n\ge4$ this is $M h(1/M)=(n-1)\ln2+1+o(1)$, attained by a one-exception sign.

Indeed the derivative of $h(t)/\sqrt t$ has sign $(1+t)\ln(1-t)-t\ln t$. This expression starts at zero, increases initially, is strictly concave by differentiation, and tends to $-\infty$. It is positive at $1/8$ since $7^9>8^8$, and negative at $1/4$ since $3^5<4^4$. Thus there is just one interior zero. Also $h(t)/t$ decreases by differentiation.

On the $M$ edges of direction $i$ put $u_e=\|v_x-v_y\|/2$. By Parseval $\mu_i=M^{-1}\sum u_e^2$, and their contribution to $V$ is $V_i=M^{-1}\sum u_e$. Hence $V_i\ge\max(\mu_i,\sqrt{\mu_i/M})$ by $0\le u_e\le1$ and the sum of squares bound. For $\mu_i\ge1/M$ use monotonicity of $h(t)/t$. Below $1/M$ use the maximization defining $z$. In both cases $h(\mu_i)\le V_i\sqrt M\,h(z)/\sqrt z$, also for $\mu_i=0$. Take a constant unit field except at one vertex, whose distance to the common value is $2\sqrt{Mz}\le2$. Each direction then has one nonzero $u_e$, giving equality. For signs, $u_e$ is zero or one, so their corresponding supremum is $M h(1/M)$ in **all** dimensions, including zero entropy when $n=1$.

[The general obstruction](OBSTRUCTION.md) shows why adding all interactions of any sublinear order still fails. Among other things it makes (2) sharp to leading order as an additive loss per unit cost when $k=o(n)$.
