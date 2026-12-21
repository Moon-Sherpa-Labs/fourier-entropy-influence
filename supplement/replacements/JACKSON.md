# Matching the dependence on the allowed power norm

Use $m$ disjoint $r$-bit indicators of single words, $p=2^{-r}$, $Z$ their sum, $\lambda=mp$, and $F=(-1)^Z$. Take $\lambda\to\infty$ and $u\ge1024$ fixed or varying. We construct an integer table $G$ such that for all sufficiently large $\lambda$,
$$
 \begin{gathered}
      \langle F,G\rangle/\|G\|_2>1/2,\qquad
      \|G\|_u/\|G\|_2\le 2,\\
      \deg G\le C r\lambda\,u/\ln u,\qquad
      \ln\|G\|_2\le C\lambda u                                  \tag{1}
 \end{gathered}
$$
with an absolute finite $C$. This matches the degree lower bound of [GROWTH](GROWTH.md) in its range $r/u\to\infty$, even though that proof allows real replacements of normalized $u$-norm as large as $e^\lambda$. The constants here have no sharpness claim.

## 1. A bounded polynomial on a long real interval

Set $K=16000$ and $N=\lceil K^2\lambda (u/\ln u)^2\rceil$. On $0\le z\le N$ use the real function
$$
             A(z)=\cos(\pi z)\min(1,(2-z/(2\lambda))_+).
$$
At every integer $0\le z\le2\lambda$ it equals the desired parity. It vanishes at $z\ge4\lambda$. The even periodic function $H(t)=A(N(1-\cos t)/2)$ is Lipschitz with constant at most $8\sqrt{\lambda N}$. Indeed $|dz/dt|=\sqrt{z(N-z)}$ and $|A'|\le\pi+1/(2\lambda)$ on each piece for $\lambda\ge1$.

Here are the details of the Jackson kernel estimate used to approximate $H$. Take $l=\lceil800\sqrt{\lambda N}\rceil$ and
$$
                   J_l(t)=\left|\sum_{a=0}^{l-1}e^{iat}\right|^4 .
$$
The integral on $[-\pi,\pi]$ is $2\pi(2l^3+l)/3$ by summing squares of multiplicities in the product of two sums. The integral of $|t|J_l(t)$ is at most $2\pi^2 l^2$. For this use $J_l\le\min(l^4,\pi^4/|t|^4)$ from the geometric sum and split at $\pi/l$. Thus convolution against the normalized kernel incurs uniform error at most $8\sqrt{\lambda N}\,5/l\le1/20$ and has modulus at most one. It is a real even trigonometric polynomial of degree at most $d=2(l-1)$, hence a polynomial $P(z)$ on $[0,N]$ of degree at most $d$ by the cosine recursion. Here
$$
       1\le d\le1600\sqrt{\lambda N}\le N,\qquad
       \sup_{[0,N]}|P-A|\le1/20,\quad \sup_{[0,N]}|P|\le1 .        \tag{2}
$$
## 2. Integer approximation on the count grid

Expand $P(z)=\sum_{a=0}^d c_a\binom za$ on the binomial basis. Use
$$
    B=\lceil10(eN/d)^d\rceil,\quad
    P_0(z)=B^{-1}\sum_{a=0}^d\operatorname{round}(B c_a)\binom za,
        \qquad G=B P_0(Z).
$$
The integer coefficients in this basis ensure $G$ has integer values. Each $\binom Za$ is an elementary symmetric sum of indicators, so its original-input degree is at most $ra$. For integers $0\le z\le N$, $|P_0(z)-P(z)|\le1/20$ since $\sum_{a\le d}\binom Na\le(eN/d)^d$, by weighting with $(d/N)^a$ and comparing to $(1+d/N)^N$. Thus $|P_0|\le1.05$ on this grid and $|P_0(z)-(-1)^z|\le1/10$ through $2\lambda$.

For $z>N$ integral, the rounding costs at most $(z/N)^d/20$ by the same estimate. Also $|P(z)|\le(4z/N)^d$ there, by the polynomial bound of [BLOCKS §3](BLOCKS.md) reflected about $N/2$ using the exact arcosh version and $e^{\operatorname{arcosh}x}\le2x$. Thus $|P_0(z)|\le (12z/N)^d$. The use of integer arguments is essential for the rounding estimate.

## 3. Controlling growth beyond the grid

For integers $z>N$, $\Pr(Z=z)\le(e\lambda/z)^z$ and $\ln(12z/N)/(z/N)\le\ln12$. Therefore
$$
   |P_0(z)|^u\Pr(Z=z)\le
     \left(\exp[(du/N)\ln12]\,e\lambda/N\right)^z\le4^{-z}.
$$
Indeed $du/N\le(\ln u)/10$ while $N/\lambda\ge K^2 u$ for $u\ge1024$. If $N\ge m$ the tail is empty. These bounds give $\|P_0(Z)\|_u\le(1.05^u+1)^{1/u}\le1.1$. Moreover $\Pr(Z>2\lambda)\le e^{-(2\ln2-1)\lambda}$ by the first exponential moment at base two. On this event the squared error in expectation tends to zero by Hölder with the uniform $u$-norm bound, since $1-2/u\ge1/2$. On the other event the error in magnitude is at most $1/10$. In particular $\|P_0(Z)-F\|_2\le1/5$ eventually, which gives all correlation and normalized moment claims of (1).

Finally $d\le C_1\lambda u/\ln u$, $d\ge 799\sqrt{\lambda N}$, and $\ln(eN/d)\le C_2\ln u$ by the definitions for $\lambda\ge1$. Since $\|G\|_2\le1.1B$, this proves the scale and degree claims. This construction handles the rare parity family. It gives no approximation on arbitrary Boolean signs.
