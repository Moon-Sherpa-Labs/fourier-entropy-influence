# An entropy transfer with coefficient one on the logarithmic correction

Take the $n$-cube with $\mathcal N=L_{\square}/2$, so its Walsh multiplier is $|S|$. As in [LOGARITHM](LOGARITHM.md), let $B$ have at most $d$ missing edges at each vertex, $d\ge2$. Suppose $v$ is a real unit eigenvector at $0\le\beta\le1$ and $g$ is **any** sign with
$$
                    \|(\mathrm{Id}+\mathcal N)(v-g)\|_2\le1/d.   \tag{1}
$$
No maximum amplitude, degree bound for $g$ or prescribed signs at particular vertices are assumed. This is closeness in the graph norm of the **full cube** operator. It is stronger than $L^2$ closeness. Put $H_v=H(\widehat v^2)$ in nats. With absolute implicit constants,
$$
 \boxed{\displaystyle
   I(g)\le d+O(1),\qquad
   H_v\le H(g)+(1+d^{-1/2})\frac{\beta}2\ln\frac{2n}{\beta}
                         +O(\sqrt d).}                          \tag{2}
$$
Zero times its logarithm is zero. This applies uniformly even for ambient dimensions far larger than $d^2$. We will construct witnesses in [ADDITION](ADDITION.md). The sign in (1) is part of the hypothesis. Rounding an arbitrary eigenvector does not certify (1).

## 1. A surprise moment for any sign

For a sign with law $p_S=\widehat g(S)^2$, put $D=|S|$, $I=\mathbb E_p D$ and $Z=\ln(1/p_S)$ on positive masses. Then
$$
             \left\|\frac{Z}{1+D}\right\|_{L^2(p)}
                        \le 4\|D\|_{L^2(p)}+5\ln(1+I)+O(1).       \tag{3}
$$
To see this write $I_i=\Pr_p(i\in S)$. For each $j\ge1$ the derivative $(g_+-g_-)/2$ in direction $i$ is a signed indicator of support mass $I_i$. Projecting onto degrees up to $j-1$ in the other bits and pairing with a unit polynomial there gives, by Hölder and the fourth moment argument of LOGARITHM,
$$
          \Pr_p(i\in S,D\le j)\le 3^{j-1} I_i^{3/2}.
$$
Fix $t\ge1$ and $L_j=4j+4\ln(1+I)+2t$. The total probability with $D=j$ and some included site of influence below $e^{-L_j}$ is at most $3^{j-1} I e^{-L_j/2}$. The sum over $j$ is $O(e^{-t})$. There are at most $I e^{L_j}$ remaining possible sites at level $j$. Among labels using only these sites, the total probability with $D=j$ and $Z>j(L_j+\ln(1+I)+t)$ is at most $e^{-jt}$ by counting. This also sums to $O(e^{-t})$. On $D>0$ the positive part of $Z/(1+D)-4D-5\ln(1+I)$ therefore has a bounded second moment by integration of the tail at $3t$. At $D=0$ use $p_\emptyset\ln^2(1/p_\emptyset)\le4/e^2$. The triangle inequality proves (3). Constants are allowed.

## 2. The cross term

Put $r=v-g$ and $T(r)=\|r\|_2^2 H(\widehat r^2/\|r\|_2^2)$, zero at zero. For an individual label let $x=\widehat g(S)$, $y=\widehat r(S)$, $a=x^2+y^2$ and $z=(x+y)^2$. Write $\eta(t)=t\ln(1/t)$ with $\eta(0)=0$. For $x\ne0$,
$$
       \eta(z)\le\eta(x^2)+\eta(y^2)
                         +2|xy|(1+\ln2+\ln(1/x^2)).
$$
Indeed $z\ln(a/z)\le a-z$, $a\ln(1/a)\le\eta(x^2)+\eta(y^2)$ and $|\ln(1/a)|\le\ln2+\ln(1/x^2)$ since $x^2\le a\le2$. The case $x=0$ needs no last term. The total cross term is at most
$$
      2\|(\mathrm{Id}+\mathcal N)r\|_2
         \left(1+\ln2+\|Z/(1+D)\|_{L^2(p)}\right)=O(1)
$$
by Cauchy–Schwarz and (3), since $\|D\|_{L^2(p)}=\|\mathcal N g\|_2\le d+\beta/2+1/d$. Here $L_\square v=L_Av+\beta v$ for the missing graph $A$. Thus
$$
                    H_v\le H(g)+T(r)+O(1)
$$
after absorbing $\eta(\|r\|_2^2)\le1/e$. No alphabet-size bound was used. Also $I(g)\le\|\mathcal N g\|_2$ directly.

## 3. The real remainder

Use [the homogeneous version of the local estimate](../collars/LOCAL.md) on $r$, scaling its norm out and then back. Its first and second unnormalized spectral degree moments are at most $1/d^2$ by (1). The contribution beyond $L(r)$ is $O(1/d^2)$ because $x\ln_+(y/x)\le y/e$ for $x,y\ge0$. If the first moment vanishes then $T(r)=0$. On $A$ the local cost of $r$ is at most $d\|r\|_2^2/e$. We need a more precise bound on $B$, since $n$ is unbounded.

For any edge use $W_r=(r(x)^2+r(y)^2)/2$ and $Q_f=(f(x)-f(y))^2/4$. For $W>0$ set
$$
      \Phi_W(t)=s\ln(e W/s),\qquad s=\min(t,W),\quad t\ge0,
$$
with value zero at zero and identically zero if $W=0$. It is increasing in the weak sense, concave and subadditive by concavity at zero. For $c\ge1$, $\Phi_W(ct)\le c\Phi_W(t)$. Thus for $\epsilon=d^{-1/2}$
$$
 Q_r\ln(W_r/Q_r)
 \le(1+\epsilon)\Phi_{W_r}(Q_v)
          +(1+1/\epsilon)\Phi_{W_r}(Q_g).
$$
Here $Q_r\le(1+\epsilon)Q_v+(1+1/\epsilon)Q_g$. On summing with weights $2/N$ over $B$, the first $\Phi$ sum is at most $(\beta/2)\ln(2en/\beta)$ by Jensen using the clipped masses $s$, whose total is at most $\beta/2$, and replacing the total $W_r$ by $n$. This expression is increasing in total mass up to $n$.

For the second sum only sign-changing edges pay. On them $\Phi_{W_r}(1)\le1+\ln_+ W_r\le1+2(|r(x)|+|r(y)|)$. Let $s_B(g)$ count such edges incident at each vertex. Then
$$
   2\|s_B(g)\|_2=\|L_Bg\|_2
      \le\beta+2\|\mathcal N r\|_2+2d\|r\|_2=O(1).
$$
Consequently the sum is at most $\mathbb E s_B(g)+4\mathbb E[s_B(g)|r|]=O(1)$. This controls even rare large vertex values. Combine the estimates to prove (2).

A bound on $\|v-g\|_2$ alone would not bound the cross term by this argument. For instance a unit sign equal to one, perturbed to a unit combination of the constant and full parity with parity coefficient $1/(2d)$, has $L^2$ distance below $1/d$ but distance in (1) at least $(n+1)/(2d)$. This last illustration concerns the two norms on arbitrary tables, without an eigenvector hypothesis.
