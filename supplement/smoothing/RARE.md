# A strict gap between the two product approximation rates

**Written proof for review.** Let $f_r$ be $-1$ at the all-zero word of length $r$ and $+1$ elsewhere, and $p=2^{-r}$, $q=1-p$. For $r\to\infty$,
$$
 \boxed{ r_1(f_r)\sim 6pr,\qquad r_2(f_r)=H(f_r)\sim8pr .} \tag{1}
$$
The $m$-copy limits defining the [two rates](BRIDGE.md) come **first**, at each fixed $r$. The first asymptotic holds even with vanishing mean absolute error in place of an arbitrarily small fixed improvement over error one. Thus equality of the two rates is false. A comparison by fixed factors is still possible. No Boolean FEI counterexample follows.

## 1. Symmetry and degree

Assume $r\ge2$. On each input block let $J$ indicate the zero word and set $W=(J-p)/q$. This function has mean zero and is the uniform average of all the nonconstant Walsh characters, because the sum of all characters is $2^r J$. In particular $\|W\|_A=1$ and $\mathbb E|W|=2p$.

Average any approximant over separate invertible binary linear substitutions on each block, followed by block permutations. The target $F_m$ is invariant. Each substitution permutes characters, so this cannot increase spectral norm or mean absolute error. Invertible linear maps act transitively on nonzero words. The resulting function depends only on $K=\sum_i J_i$ and has the unique expansion
$$
 h=\sum_{T\subseteq[m]} c_{|T|}\prod_{i\in T}W_i .
$$
Distinct terms have disjoint Fourier supports indexed by sets of nonempty blocks. Therefore
$$
 \|h\|_A=\sum_{t=0}^m\binom mt |c_t|,\qquad
 \|h-h_{\le d}\|_1\le(2p)^{d+1}\|h\|_A .
 \tag{2}
$$
Here $h_{\le d}$ is a polynomial of degree at most $d$ in $K$, by expanding $W$ and noting that symmetric sums of products of $j$ distinct indicators equal $\binom Kj$.

## 2. Lower bound

Fix $0<\epsilon<1$ and write $\lambda=3p-2p^2$. If along any subsequence $m^{-1}\log_2 a_{1,m}(f_r,\epsilon)$ has a limit below $\lambda\log_2(1/(2p))$, choose $\xi<\lambda$ with $\xi\log_2(1/(2p))$ still strictly above that limit. By (2) one could take $d=\lfloor m\xi\rfloor$ and approximate $(-1)^K$ in binomial mean absolute error at most $\epsilon+o(1)$. This contradicts the necessary degree in [PARITY](PARITY.md). Thus
$$
                   r_1(f_r)\ge 2(3p-2p^2)(r-1).                 \tag{3}
$$
This already exceeds $H_\infty(f_r)=-2\log_2(1-2p)$ for all sufficiently large $r$.

## 3. Upper bound

Fix $r\ge4$ and $\lambda<\xi<4p$. The sufficient degree bound in PARITY gives polynomials $P_m$ of degree at most $d=\lfloor m\xi\rfloor$ with error $o(1)$ and $\mathbb E|P_m(K)|\le2$ eventually. For each $k\le d$,
$$
 \Pr(K=k)=\binom mk p^k q^{m-k}\ge4^{-4pm} q^m\ge 2^{-10pm}.
$$
For $k>0$ use $\binom mk\ge(m/k)^k$ and $k\le4pm$. At $k=0$ the same bound holds directly. Also $-\log_2(1-p)\le2p$ for $0\le p\le1/2$. Hence $|P_m(k)|\le2^{1+10pm}$ throughout this range.

In the Newton expansion $P_m(k)=\sum_{j=0}^d\Delta^j P_m(0)\binom kj$, each difference is bounded by $2^{j+1+10pm}$. The spectral norm of $\binom K j$ is at most $\binom mj$ by its expansion in products of indicators of spectral norm one. Since $\xi<1/2$ we obtain
$$
 \|P_m(K)\|_A\le2^{1+10pm+d}\sum_{j\le d}\binom mj
             \le2^{1+10pm+d+m h_2(\xi)} .
$$
The last inequality follows by weighting each summand by $\xi^j(1-\xi)^{m-j}\ge2^{-m h_2(\xi)}$. Let $\xi\downarrow\lambda$. This proves
$$
                     r_1(f_r)\le2[10p+\lambda+h_2(\lambda)]. \tag{4}
$$
The estimate holds for every fixed positive error, however small, since the polynomials used have error tending to zero. As $\lambda\ge p$ and $\lambda\le3p$, $h_2(\lambda)\le3p(r+\log_2 e)$. In particular $r_1(f_r)\le6pr+35p$.

## 4. Check against the Boolean target

The constant coefficient of $f_r$ is $1-2p$ and the others are $-2p$. Consequently
$$
 H(f_r)=\eta((1-2p)^2)+8p(1-p)(r-1),\qquad
 I(f_r)=2rp,\qquad \eta(u)=-u\log_2 u .
$$
Equations (3) and (4) prove (1) even if one uses the lower or upper limit at any fixed error in $(0,1)$. Already at $r=32$ the upper estimate $6pr+35p$ is strictly below $8p(1-p)(r-1)$. In particular a universal inequality $H(f)\le c r_1(f)$ would require $c\ge4/3$.

The actual entropy-to-influence ratios here tend to four. The separation concerns the proposed approximation argument. It supplies neither a counterexample to FEI nor a proof of a finite upper bound on the weaker minimum-entropy constant.
