# A comparison at small energy and an additive phase formulation

Let $h$ be any real function on a finite fair cube. Use nats, $A_u=\{h>u\}$, $\mu(u)=\Pr(A_u)$ and
$$
 \begin{split}
 J&=\tfrac14\sum_i\mathbb E|h(X)-h(X^{\oplus i})|,\qquad
 s(u)=\mu(u)(1-\mu(u)),\qquad M=\int_{\mathbb R}s(u)\,du,\\
 L_h&=\int_{\mathbb R}\sum_S \eta(\widehat{\mathbf1_{A_u}}(S)^2)\,du,
 \quad \eta(a)=-a\ln a,\quad\eta(0)=0,\\
 R&=M^{-1}\int_{\mathbb R}s(u)\ln(1/s(u))\,du
 \end{split}
$$
omitting zero terms and assuming $h$ nonconstant. For constants the energy and both entropy costs vanish. Here are two choices of phase and measure.

| Case | Amplitude $b_t$ | Measure $\nu(dt)$ | Additional assumption |
|---|---|---|---|
| Ordinary | $e^{ith}$ | $dt/(2\pi t^2)$ | None |
| Logarithmic | $h^{(1+it)/2}$ | $dt/(\pi(1+t^2))$ | $h\ge0$, $\mathbb E h=1$, zero entries stay zero |

In either case put $p_t(S)=|\widehat b_t(S)|^2$, $m_t=1-p_t(\emptyset)$ and $F_h=\int H(p_t)\,\nu(dt)$. The ordinary measure has infinite mass. Only its weighted integrals will be used. Each $p_t$ is a probability law. In the logarithmic case $h=g^2$, $L_h=L(g)$ in [LAYERS](LAYERS.md) and $F_h=F(g)-B$.

We prove
$$
 \boxed{\quad F_h-11J\le L_h\le F_h+15J,\qquad
                              |L_h-F_h|\le M(2.4R+8).\quad}       \tag{1}
$$
The bounds scale down even for very small $J$. [ADDITIVE](ADDITIVE.md) deduces an exact optimal constant from the ordinary case. No comparison here assumes FEI.

## 1. Nonempty labels and edge normalization

Define $P(S)=\int\widehat{\mathbf1_{A_u}}(S)^2\,du$ only for $S\ne\emptyset$. In either case
$$
 P(S)=\int p_t(S)\,\nu(dt),\quad
 \sum_{S\ne\emptyset}P(S)=M=\int m_t\,\nu(dt),\quad
 \sum_{S\ne\emptyset}|S|P(S)=J .
$$
For the first identity, use the real-line unitary Fourier transform with kernel $e^{ity}/\sqrt{2\pi}$. In the ordinary case transform $a_S(y)=\widehat{\mathbf1_{A_y}}(S)$, a compactly supported step function since $S\ne\emptyset$. The transform is $\widehat b_t(S)/(it\sqrt{2\pi})$ for $t\ne0$ by integrating from any common lower cutoff. In the logarithmic case use $y=\tfrac12\ln u$ and $a_S(y)=\sqrt2 e^y\widehat{\mathbf1_{A_{\exp(2y)}}}(S)$ as in [UNCERTAINTY](UNCERTAINTY.md). Its transform is $\widehat b_t(S)/[\sqrt\pi(1+it)]$. Plancherel gives the identity in both cases. The sums follow by Parseval and integrating the squared half-difference of each indicator across levels. In particular $M\le J$.

Write $h_b$ for binary entropy. Since $s\ln(1/s)\le h_b(\mu)$, entropy tensorization on the cube gives
$$
           MR\le\int h_b(\mu(u))\,du\le4(\ln2)J.                 \tag{2}
$$
Indeed for each level, the entropy of its membership bit is at most $\ln2$ times the sum of flip probabilities, by expanding mutual information with the input one bit at a time as in [FORMULAS (4)](FORMULAS.md). Integrating a flip probability gives the expected absolute height change.

## 2. Two conditional experiments

Normalize $P$ by $M$ on the nonempty labels. Given a label $S$ in this law the two conditional densities are $|a_S|^2/P(S)$ and $|\mathcal F a_S|^2/P(S)$. Call the real variables $Y,T$ and the mutual informations with the label $I_Y,I_T$. The original level $U$ has density $s(u)/M$ and $T$ has density $m_t\nu(dt)/(M\,dt)$. In ordinary coordinates $Y=U$, while in logarithmic coordinates $Y=\tfrac12\ln U$. Let
$$
       W=\mathbb E_T\ln(1/m_T),\qquad Z=(\operatorname{sign}T,\ln|T|).
$$
Use $\mathcal H$ for differential entropy with counting measure on the sign of $T$. The averages are finite. In the ordinary case $m_t=O(t^2)$ near zero and $m_t$ is bounded at infinity, so also $m_t\ln(1/m_t)/t^2$ is integrable. In the logarithmic case $\nu$ is finite. The conditional transform amplitudes are bounded and $O(1/|t|)$ at infinity. The level amplitudes have compact support or a decaying exponential tail. These properties also justify the [strip proof of the uncertainty inequality](UNCERTAINTY.md) for both amplitude families.

Averaging the inequality over labels gives
$$
  I_Y+I_T\le\mathcal H(Y)+\mathcal H(T)-\ln(2\pi).
$$
We have $\mathcal H(U)=\ln M+R$ and $\mathcal H(Z)=\mathcal H(T)-\mathbb E\ln|T|$. In the ordinary case $\mathcal H(T)=\ln(2\pi M)+2\mathbb E\ln|T|+W$. In the logarithmic case $\mathcal H(T)=\ln(\pi M)+\mathbb E\ln(1+T^2)+W$ and $\mathcal H(Y)=\mathcal H(U)-\ln2-\mathbb E\ln U$. Substitution, using $2\ln|T|\le\ln(1+T^2)$ in the latter case, yields
$$
        I_Y+I_T+W\le R+2\mathcal H(Z)-\ln(4\pi^2)+\kappa,           \tag{3}
$$
where $\kappa=0$ in the ordinary case and $\kappa=-\mathbb E\ln U$ in the logarithmic case. The addition of $W$ on the left is deliberate. In forming $2\mathcal H(Z)$ the expression for $\mathcal H(T)$ is used a second time.

## 3. Controlling the log scale

Draw independent uniform vertices $x,y$ and let $H=h(x)$, $D=h(x)-h(y)$. Use the tilted probability law with density $D_+/M$ relative to the pair law, denoting its mean by $\mathbb E_*$. This is normalized because the length of the interval from $h(y)$ up to $H$ when positive integrates to $M$. In this law $D>0$. Drawing $U$ uniformly in this interval gives density $s(u)/M$. Hence
$$
                 \mathbb E_*\ln D\le\mathcal H(U)=\ln M+R
$$
by nonnegative mutual information with the pair.

In the logarithmic case $\mathbb E_*\ln H\ge0$. Indeed the marginal of $x$ under the tilted law, relative to the probability measure of density $H$ on $x$, has density $\mathbb E_y(1-h(y)/H)_+/M$ on $H>0$. This increases with $H$, so its covariance with $\ln H$ is nonnegative by averaging products of differences on two independent draws. Thus $\mathbb E_*\ln H\ge\mathbb E H\ln H\ge0$. On a uniform interval ending at $H$ and starting at a nonnegative height, the mean log is at least $\ln H-1$ by comparison with the whole interval $[0,H]$. This proves $\kappa\le1$.

Put $\rho=D$ for the ordinary case and $\rho=D/H$ for the logarithmic case. In both,
$$
 \mathbb E_*\ln(\rho/M)\le R,\qquad
 \mathbb E_*(M/\rho)\le1,\qquad
 \mathbb E_*|\ln(\rho/M)|\le R+2/e .
$$
For the middle bound cancel $D$ in the tilt. What remains is at most one in the first case and at most $\mathbb E H=1$ in the second. The last bound follows from $\ln_+ u\le u/e$ applied to $M/\rho$, with $\ln_+u=\max(0,\ln u)$.

The marginal density of $T$ is a mixture in this same pair law, with conditional densities
$$
        q_{x,y}(t)=\frac{|b_t(x)-b_t(y)|^2}{D}
                                  \frac{\nu(dt)}{dt}.
$$
Indeed $m_t$ is half the mean squared amplitude difference, and the two orientations contribute equally. Each density integrates to one by Plancherel on the difference of the two level indicators, transformed as in §1. In both cases
$$
             q_{x,y}(t)\le \pi^{-1}\min(\rho,4/(\rho t^2)).
$$
For the ordinary case use $|e^{itD}-1|\le\min(|t|D,2)$. In the logarithmic case the squared amplitude difference is at most $4H$. It is also at most $(1+t^2)H\rho^2$ by integrating the derivative of $u^{(1+it)/2}$ between the heights and using $1-\sqrt{1-\rho}\le\rho$. This includes the lower endpoint zero by integrability.

Thus the conditional mean of $|\ln(\rho |T|)|$ is at most $10/\pi$ by scaling and integrating on $(0,1)$ and $(1,\infty)$ on both signs. It follows that $\mathbb E|\ln(M|T|)|\le R+5$. Compare $Z$ to a fair sign and a Laplace density centered at $-\ln M$ with scale $R+5$. Nonnegative relative entropy gives
$$
 \mathcal H(Z)\le\ln(4e(R+5)),\qquad
 I_Y+I_T+W\le R+1+2\ln(2e(R+5)/\pi)\le1.4R+6.                     \tag{4}
$$
Use $\ln(1+R/5)\le R/5$ and $1+2\ln(10e/\pi)<6$. By (2) and $M\le J$, the last bound multiplied by $M$ is at most $10J$.

## 4. Restoring the empty label

Write $G=M H(P/M)$ for the conditional nonempty entropy weighted by its mass. With superscript $+$ indicating the nonempty contributions only, expanding the logarithms gives
$$
      L_h^+=G+M(R-I_Y),\qquad
      F_h^+=G+M(W-I_T).
$$
The empty label contributes at most $2M$ to $L_h$ because $\eta(\mu^2)\le2\mu(1-\mu)$, and at most $M$ to $F_h$ since $\eta(1-m)\le m$. Now (4) gives $F_h-L_h\le M(1.4R+7)$ and $L_h-F_h\le M(2.4R+8)$. Use (2), $M\le J$ and $\ln2<.7$ to get (1). In particular the phase entropy and the entropy of its mixed label law have been kept separate throughout.
