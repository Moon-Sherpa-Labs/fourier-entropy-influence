# A sharp ambient logarithm for real graph eigenvectors

This result distinguishes the contribution of a positive eigenvalue from the Boolean FEI question. Use [SWITCH](SWITCH.md) conventions. In the $n$-cube delete a graph $A$ of maximum degree at most $d$, and let $B$ consist of all other edges. Suppose $v$ is a mean-zero probability-unit eigenvector of $L_B$ at $\beta\ge0$. Write $p_S=\widehat v(S)^2$, $I_v=\mathbb E_p|S|$, $H_v=H(p)$ in nats. No gap or amplitude hypothesis is needed for the upper bound. With zero times its logarithm set to zero,
$$
 \boxed{\displaystyle
 H_v\le \frac{\beta}{2}\ln\frac{2n}{\beta}
      +\frac d e+\big[9+\ln2+2\ln\max(1,d+\beta)\big]\,(d+\beta/2).}   \tag{1}
$$
This uses no unknown FEI constant. The last term is still logarithmic in $d$ after division by $d$ at bounded $\beta$.

**Sharpness in the first term.** There are connected $(n-d)$-regular examples with $d\to\infty$, $\beta=\lambda_2\to0$, $\lambda_3\ge1/6$ and
$$
       \frac{\beta\ln n}{d\ln d}\to\infty,\qquad
       \boxed{\displaystyle H_v\sim\frac{\beta}{2}\ln n.}          \tag{2}
$$
In particular no universal $O(d)$ bound for real unit second eigenvectors can ignore both the growth of $n$ and the rate of $\beta$. Even $\beta/\lambda_3\to0$ alone is insufficient. This sequence uses much larger cubes than $n=d^2$. It does not refute [PROFILE](PROFILE.md). The rounded signs in (2) have bounded entropy.

## 1. Upper estimate

Apply the scalar case of [the local entropy inequality (2)](../collars/LOCAL.md) with $D_v=\mathbb E_p[|S|(|S|-1)]$. For each unoriented edge $xy$ take
$$
        Q=(v(x)-v(y))^2/4,\quad W=(v(x)^2+v(y)^2)/2,\qquad
        L=\frac2N\sum_{xy}Q\ln(W/Q).
$$
Zero summands are omitted. The inequality there gives $H_v\le L+[9+\ln2+2\ln\max(1,D_v/I_v)]I_v$. On $A$ use $Q\ln(W/Q)\le W/e$ and $(2/N)\sum_A W\le d$. On $B$ the corresponding total weights are $\beta/2$ for $Q$ and at most $n$ for $W$. Jensen with weights proportional to $Q$ gives the first term of (1). No sign approximation has been used.

Let $L_\square=L_A+L_B$ denote the full Laplacian. Then $2I_v=\beta+\mathcal E_A(v)\le\beta+2d$ and $I_v\ge1$. Since $0\le L_A\le2d\,\mathrm{Id}$,
$$
 4\mathbb E_p |S|^2
    =\|L_A v+\beta v\|_2^2
    \le (2d+2\beta)(2I_v-\beta)+\beta^2
    \le4(d+\beta)I_v.
$$
This proves (1).

## 2. Creating a symmetric potential on extra bits

Let $k$ be a positive integer tending to infinity and take the even integer
$m=2^{\,2^{100k}}$. This deliberately large choice simplifies comparison of rates. Put
$$
  t=\lceil\sqrt{km}\rceil,\quad T=m/2+t,\quad
  D=\{y:\ |y|\ge T\}\subseteq\{0,1\}^m,\quad p=\Pr(D).
$$
The weight $|y|$ counts ones. Let $L_m$ be the counting Laplacian on these $m$ bits. For positive integers $h$ denote by $\beta_h$ the minimum Rayleigh quotient of
$$
                  K_h=L_m+2h\mathbf1_D
$$
with the second term acting by multiplication. Choose a unit positive ground state $w_h$. Indeed replacing a minimizer by its absolute value cannot increase the energy. A zero of a nonnegative ground state forces every neighbor to be zero by the equation. The cube is connected, so the ground state is strictly positive. Simplicity follows by subtracting a suitable multiple of this positive vector from any other eigenvector at the same eigenvalue to obtain a nonnegative one with a zero. Thus $w_h$ is invariant under permutations of the $m$ sites. Also $\beta_h>0$ since vanishing of both energies would require a constant zero on a nonempty set.

Use two copies of a parity on $h$ fresh bits each, with selector as in SWITCH, obtaining $F$. Take $d=h+1$, append $d$ unused bits to each copy and the $m$ common marker bits $y$, so $n=m+1+2(h+d)$. Always $s_F\le d$. Put every changing edge in the deleted set $A$ **except** all $h$ active parity flips when $y\in D$. Complete $A$ to be exactly $d$-regular with unused active directions as in SWITCH. This works since the needed filling is independent of dummy bits. The proof of SWITCH (3) in each marker slice and the marker Poincaré comparison of [FIXED §2](FIXED.md) give $\lambda_3\ge1/6$. There are retained changing edges and within-class connectivity, so $B$ is connected. All markers are free in $B$ and
$$
             L_B(F w_h)=F K_h w_h .
$$
Thus if $\beta_h<1/6$, this is the simple second eigenvalue. The eigenvector $v=F w_h$ has sign $F$, entropy $H_v=\ln4+H(\widehat w_h^2)$ by the disjoint variables, and probability norm one. No bound on its maximum amplitude is required.

## 3. Bounds uniform in the potential strength

For absolute constants $c,C_1>0$, eventually
$$
             e^{-30k}\le p\le e^{-2k},\qquad
               c k p\le \beta_k\le\beta_h\le C_1 k p
                      \quad (h\ge k).                            \tag{3}
$$
We give the details to avoid importing a uniform central limit approximation into this tail.

Write $P_j=2^{-m}\binom mj$ and $W=\lfloor\sqrt{m/k}/4\rfloor$. The upper bound on $p$ is the bounded-sum exponential estimate in [PROFILE §3](PROFILE.md). By Chebyshev, at least $3/4$ of the mass lies within $\sqrt m$ of the mean, so $P_{m/2}\ge 1/(4\sqrt m)$ by maximality. For all $m/2\le j\le T+W$,
$$
            P_{j+1}/P_j=(m-j)/(j+1)\ge e^{-16\sqrt{k/m}}
$$
eventually. For example $j-m/2+1\le 2\sqrt{km}$ and $(1-4x)/(1+4x)\ge e^{-16x}$ for $x=\sqrt{k/m}$ sufficiently small, by integrating $8/(1-16x^2)$. Multiplying up to $t+W\le(3/2)\sqrt{km}$ steps and keeping $W$ terms from $T$ onwards gives $p\ge W e^{-24k}/(4\sqrt m)\ge e^{-30k}$ eventually. Comparing the $W$ terms immediately below $T$ to the corresponding ones shifted up by $W$ gives $\Pr(|y|\ge T-W)\le(1+e^4)p$.

For the upper estimate on $\beta_h$, use $u(y)=\min(1,(T-|y|)_+/W)$. It vanishes on $D$, has squared norm at least $1-(1+e^4)p$ and differences at most $1/W$. Changing edges touch the upper tail starting at $T-W$. Its energy is at most $m(1+e^4)p/W^2=O(kp)$, proving the uniform upper bound. Monotonicity in $h$ follows by minimizing Rayleigh quotients.

For the lower estimate at $h=k$, write $w=w_k=c_0+u$ with $c_0=\mathbb E w>0$. The trial constant gives $\beta_k\le2kp$. Hence $\|u\|_2^2\le\beta_k/2\le kp$ and $c_0\to1$. Split $u$ into Fourier degrees at most $k/2$ and larger. Then
$$
 \begin{aligned}
 \|\mathbf1_D u_{\rm low}\|_2
      &\le p^{1/4}\|u_{\rm low}\|_4
       \le p^{1/4}3^{k/4}\sqrt{kp}=o(\sqrt p),\\
 \|u_{\rm high}\|_2^2&\le\beta_k/k,\qquad
 \|\mathbf1_D w\|_2^2\le\beta_k/(2k).
 \end{aligned}
$$
For the fourth moment bound, a polynomial $a+x_i b$ at degree at most $r$ has fourth moment $\mathbb E(a^4+6a^2b^2+b^4)\le(\|a\|_4^2+3\|b\|_4^2)^2$. Induction on variables with degrees $r$ and $r-1$ gives $\|a+x_i b\|_4^2\le3^r\|a+x_i b\|_2^2$, including constants. The little-oh follows since $p\le e^{-2k}$. Thus
$$
     c_0\sqrt p\le o(\sqrt p)+
                  (1+1/\sqrt2)\sqrt{\beta_k/k},
$$
which gives (3), for example with $c=1/16$ eventually.

## 4. Forcing almost all the eigenvalue into the marker gradient

Let $J=\lfloor\log_2 k\rfloor$. Among the integers $h=2^j k$ for $1\le j\le J$, some one satisfies
$$
  h\,\mathbb E\mathbf1_D w_h^2\le \beta_h-\beta_{h/2}
                     \le C_1 k p/J .
$$
The first inequality tests $K_{h/2}$ on $w_h$. The second holds for at least one step by telescoping and (3). Fix such a step. Now $h\le k^2$, $\beta=\beta_h\to0$, and the Fourier law of $w=w_h$ on the marker bits has mean degree
$$
           I_w=\tfrac12\mathcal E_m(w)
                   =\beta/2-h\mathbb E\mathbf1_D w^2
                   =(1-o(1))\beta/2 .
$$
Its second moment satisfies $4\mathbb E |S|^2=\|L_m w\|_2^2=\|(\beta-2h\mathbf1_D)w\|_2^2\le\beta^2+2h\beta$. These estimates also show why a fixed fraction of energy in the potential would lose part of the leading coefficient.

Conditional on its size, the label of $w$ is uniform by permutation symmetry. Since $\binom mj\ge(m/j)^j$ for $1\le j\le m$, Jensen applied to $\ln |S|$ in the size-biased law yields
$$
    H(\widehat w^2)\ge I_w\ln\frac{m I_w}{\mathbb E |S|^2}
                \ge (1-o(1))\frac{\beta}{2}\ln m.
$$
We used $\ln h=o(\ln m)$. By (3), $\beta\ln m\gg d\ln d$, $\ln(1/\beta)=o(\ln m)$ and $\ln n\sim\ln m$. Apply (1) for the reverse bound. This proves (2).

The same proof works for much smaller $m$ when these comparisons hold. No finite experiment attempts to build cubes on this scale. The witness takes advantage of a real amplitude on the common marker cube. Its sign is the selector of two parities, with $H(F)=\ln4$ and $I(F)=h+1/2$. The case $n=d^2$ still lacks a numerical uniform bound.
