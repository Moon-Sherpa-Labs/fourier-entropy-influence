# Sharp comparison at equal second moments

In [BIASES §3](BIASES.md) one can replace the absolute constant eight by **one**, uniformly in dimension and in the common retention. In fact let $X,Y$ be vectors with independent coordinates, each coordinate having a symmetric law on $[-1,1]$. They need not be coupled. Assume $\mathbb E X_i^2=\mathbb E Y_i^2=1-q_i$. Then for any sign on fair bits
$$
         \boxed{\ \big|\mathbb E G(X)-\mathbb E G(Y)\big|
                                   \le\sum_i q_i I_i(f).\ }       \tag{1}
$$
Here $G$ includes the empty coefficient and uses the raw derivatives, with entropy in nats. In particular this is a bound on the whole expression including the correction for biased inputs. For just one bit with $f(x)=x$, let $X$ have absolute value $\sqrt{1-q}$ and let $Y$ be zero with probability $q$ and a fair endpoint otherwise. Their difference is $\eta(1-q)$ and $\eta(1-q)/q\to1$ as $q\downarrow0$. This proves uniform sharpness.

## 1. A secant estimate for the symmetrized entropy

Use $\phi(v)=-v^2\ln v^2$ with $\phi(0)=0$. For $z\ge0$ set
$$
 g_z(y)=\tfrac12[\phi(z+\sqrt y)+\phi(z-\sqrt y)],\quad
 d_z(y)=\frac{g_z(y)-g_z(1)}{1-y}\quad(0\le y<1).
$$
Take the continuous left limit for $d_z(1)$. The range of $d_z$ has length at most one, including every possible zero of an amplitude. To prove it, for $u>0$ write
$$
    -g_z'(u)=3+K_z(u),\quad K_z(u)=\int_{-1}^1\ln|z+t\sqrt u|\,dt .
$$
Indeed the integral is the divided difference of $v\ln|v|-v$ times two. This primitive is continuous at zero, and $\phi$ is continuously differentiable there. The only singular derivative at $u=0$ occurs for $z=0$ and is integrable. Thus $d_z(y)$ is the mean of $3+K_z(u)$ on $[y,1]$.

For $0<u\le v\le1$,
$$
               -1\le K_z(v)-K_z(u)\le \ln v-\ln u.               \tag{2}
$$
For the upper bound use $K_z(u)=\ln u+\int_{-1}^1\ln|z/\sqrt u+t|\,dt$. The integral increases in $z/\sqrt u\ge0$ since its derivative away from one is $\ln|(r+1)/(r-1)|$ at $r$, and the integral is continuous at one. At $z=0$ this gives equality and proves both bounds directly.

For $z>0$, subtract $2\ln z$ from $K_z(u)$ to obtain $J(\sqrt u/z)$, where
$$
   J(w)=\int_{-1}^1\ln|1+tw|\,dt
       =\ln|1-w^2|+w^{-1}\ln\left|\frac{1+w}{1-w}\right|-2 .
$$
The endpoint and crossing values are by continuity. In particular $J(0)=0$. Its derivative away from $0,1$ is
$$
             J'(w)=\frac{2w-\ln|(1+w)/(1-w)|}{w^2}.
$$
On $(0,1)$ we have $J'(w)<0$, by the series for $\operatorname{atanh}$. On $(1,\infty)$ the numerator increases strictly from $-\infty$ to $+\infty$. Thus $J$ decreases from zero to a unique minimum at $w_*>1$, and then increases. At this minimum $J(w_*)=\ln(w_*^2-1)>-1$. For a rational verification, $w_*>19/16$ follows from
$$
     e^{19/8}< (11/4)^{12/5}<35/3
$$
using $e<11/4$ and raising the second comparison to the fifth power. Also $(19/16)^2-1=105/256>3/8>1/e$ since $e>8/3$. The bounds on $e$ follow from the factorial series. The largest downward change on any increasing interval is at most the drop from zero to that minimum. This proves the lower bound of (2).

For $0\le y_1\le y_2\le1$ take one uniform $U$ on $(0,1)$ and compare $u=y_1+(1-y_1)U$ and $v=y_2+(1-y_2)U$. They have the two required averaging laws. The mean of $\ln v-\ln u$ is at most $\mathbb E(-\ln U)=1$. Averaging (2) proves $|d_z(y_2)-d_z(y_1)|\le1$. At $z=0$ the endpoints differ by one.

## 2. Replacement one coordinate at a time

In a pair of [BIASES §1](BIASES.md) fix the other biases. The term $(1-x_i^2)\phi(b)$ has the same mean under either rule. By symmetry the other term is $[\phi(a+x_i b)+\phi(a-x_i b)]/2$. For $b\ne0$, divide by $b^2$ and subtract the affine function $-[(a/b)^2+x_i^2]\ln b^2$, harmless at matched second moments. What remains is $g_{|a/b|}(x_i^2)$. Subtract its value at one. Under either law the expectation is now the integral of $(1-x_i^2)d_{|a/b|}(x_i^2)$. Both integrals use nonnegative measures of the same mass $q_i$, so their difference is at most $q_i$ by the secant estimate. The case $b=0$ costs zero. Multiplying by $u_T b^2$ and summing over $T$ gives $q_i\pi_i$ at the fixed exterior. Its average is $q_i I_i$ under any of the intermediate independent symmetric choices. Telescoping proves (1), including $q_i=0$ or $1$.

As a consequence the entire normalized bias curve in [BIASES (2)](BIASES.md) differs from the ordinary restriction curve $F(q)/q$ by at most $I(f)$ at every $q>0$. A bound on their difference gives no upper estimate on either curve by itself.
