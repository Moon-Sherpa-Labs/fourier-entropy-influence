# Removing the variance at the cost of an additive constant

Use nats. On a sign $f$ on at most $r$ fair bits, let $p_S=\widehat f(S)^2$, $d=|S|$, $I=\sum d p_S$ and $v=\sum_{d>0}p_S$. Set $D=I-v$. As in [HALVES](HALVES.md), $C_r$ is the optimal ratio on $r$ fair bits. We obtain
$$
                    \boxed{ H(f)\le (C_r+18)D . }                  \tag{1}
$$
In particular the optimum with denominator $D$ on $D>0$ is within an additive constant of the ordinary optimum for $r\ge2$. The case $D=0$ in (1) is an undivided inequality. The appearance of $C_r$ is essential to the scope of this comparison.

We will keep a stronger degree-dependent term. Given $0<a\le1/9$ put
$$
  L_d=d\prod_{j=1}^{d-1}\frac{j}{j+a},\qquad
  B_d=1+\left(1-\frac{8a}{1-a}\right)(L_d-1)\quad(d\ge1).
$$
The assertion is
$$
       H(f)\le(C_r+2/a)\left(I-\sum_{d>0}B_d p_S\right).            \tag{2}
$$
Indeed $L_1=1$ and $L_{d+1}/L_d=(d+1)/(d+a)>1$, with $L_d\le d$. At $a=1/9$ this yields (1). For $a<1/9$ one has $L_d\ge e^{-a}d^{1-a}$ by $\ln(1+a/j)\le a/j$ and the harmonic sum bound. Thus (2) can subtract a growing amount per label even on high degrees.

## 1. Multiplication by a character on the surviving bits

For a fair sign $g$ let $\mu_i$ be its individual flip influences. Write
$$
  m(g)=\sum_i(2\mu_i-1)_+,\quad
  W_1(g)=\sum_{|S|=1}\widehat g(S)^2,\quad R(g)=\sum_{|S|\ge2}\widehat g(S)^2 .
$$
Multiplying $g$ by the character on the coordinates with $\mu_i>1/2$ permutes the spectrum by symmetric difference and leaves entropy unchanged. Its influence is exactly $\sum_i\min(\mu_i,1-\mu_i)=I(g)-m(g)$. We claim
$$
                       m(g)\ge W_1(g)-8R(g).                      \tag{3}
$$
Let $c_0,c_i$ be the constant and linear coefficients and put $A=\sum_{i\ge0}c_i^2$, $M=\max_{i\ge0}c_i^2$. We recall why $A-M\le(3+\sqrt5)R$. If $A>0$, take independent fair signs $Y_i$ including $Y_0$, $X=\sum_{i\ge0}(c_i/\sqrt A)Y_i$, $F=Y_0 g((Y_0Y_i)_{i\ge1})$ in sign coordinates. Then $F^2=1$, $\mathbb E FX=\sqrt A$. Put $b=\sum (c_i/\sqrt A)^4$ and $Q=X^2-1$. Expanding even moments gives $\mathbb E Q^2=2(1-b)$ and $\mathbb E X^2 Q^2=10-26b+16\sum (c_i/\sqrt A)^6\le5\mathbb E Q^2$. Hence
$$
 \mathbb E Q^2=\mathbb E[(X-\sqrt A F)(X+\sqrt A F)Q]
       \le\sqrt R(\sqrt5+1)\sqrt{\mathbb E Q^2}.
$$
Since $b\le M/A$, the claim follows, also trivially at $A=0$. This is the [linear approximation calculation](../composition/FACES.md).

If a constant coefficient achieves $M$ this already proves (3). Otherwise choose a maximizing singleton $i$. Since $\mu_i\ge|c_i|$ by the signed half-difference identity,
$$
 W_1-m\le A-M+M-(2\sqrt M-1)_+\le A-M+(1-M)/3 < 8R
$$
when $R>0$. The middle bound follows by splitting at $\sqrt M=1/2$. The last uses $1-M=R+A-M$. For $R=0$ the same non-strict bound gives (3).

## 2. An integral in the free-coordinate probability

Let $g_t$ leave each bit independently free with probability $t$, with uniform independent values assigned to the others. Put $F(t)=\mathbb E H(g_t)$, $B(t)=F(t)/t$ for $t>0$, and $J(t)=\mathbb E[I(g_t)-m(g_t)]/t$. Then
$$
                  B(t)\le C_r J(t),\qquad t B'(t)\le2J(t).        \tag{4}
$$
The first bound uses the character separately on each restricted sign. For the second use the [restriction calculation](../splitting/FLOW.md) in nats. To spell it out, fix a direction of $g$ and pair the coefficients $u,w$ at labels differing in that direction. With $z=w^2/(u^2+w^2)$, taking the occupied coefficient second, the mean loss of entropy on fixing that bit equals its conditional label entropy given the other label bits plus
$$
 \sum (u^2+w^2)\,[\ln2-h(1/2+\sqrt{z(1-z)})],
$$
where $h$ is binary entropy and zero mass pairs are omitted. This follows by using $u+w,u-w$ for the two restrictions. The bracket is at most $2\min(z,1-z)$ by integrating $\operatorname{atanh} x\le x/\sqrt{1-x^2}$ from 0 to $2\sqrt{z(1-z)}$. The sum is at most $2\min(\mu_i,1-\mu_i)$. The sum of conditional label entropies over directions is at most $H(g)$ by the chain rule. Differentiating the independent free-set average in its separate parameters shows $tF'(t)$ equals the mean sum of these losses over the free directions. This proves (4) since $t^2 B'=tF'-F$.

Average (4) using the density $a t^{a-1}$ on $(0,1)$ and denote that average by $\langle\cdot\rangle$. Integration by parts gives
$$
 H(f)=\langle B\rangle+\langle tB'\rangle/a
                    \le(C_r+2/a)\langle J\rangle .
$$
There is no singular endpoint term as $F$ is a polynomial with $F(0)=0$. By Parseval over the fixed bits the averaged restricted label is exactly the original one retained on the free set. A label of degree $d>0$ contributes $d(1-t)^{d-1}$ to $\mathbb E W_1(g_t)/t$ per unit mass. The mean of this expression is $L_d$ by integration by parts, or its successive ratio. Its contribution to $\mathbb E R(g_t)/t$ is
$$
 \frac{1-(1-t)^d}{t}-d(1-t)^{d-1}.
$$
The first term averages to $(L_d-a)/(1-a)$ by integration by parts, so the difference averages to $a(L_d-1)/(1-a)$. Now apply (3) and $\mathbb E I(g_t)=tI$ to obtain (2). All averages include constant restrictions.

## 3. Consequences and limit of the estimate

At a nonconstant maximizing sign in dimension $r$, (2) forces
$$
   \frac{\sum_{d>0}B_d p_S}{I}\le\frac{2}{2+aC_r}.
$$
Thus large possible optima require little mass on fixed low degrees under influence weighting. This condition alone allows the influence to move to arbitrarily high degrees.

A fully explicit dimension-dependent estimate also follows by integrating the second inequality of (4) with $J(t)\le I$, from $t=1/r$ to 1. On $0<t<1/r$, [FLOW §2](../splitting/FLOW.md) bounds $B'(t)$ above by $4\ln2\ \mathbb E d[1-(1-t)^{d-1}]/t\le4(\ln2)rI$, omitting the zero label. Integrate from $B(0)=0$ since signs on at most one free bit have zero entropy. Thus $C_r\le 2\ln r+4\ln2$.
