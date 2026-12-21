# A uniform additive comparison of the two extremal ratios

Use bits and the notation of [CHAIN](CHAIN.md). For each $n\ge1$ put
$$
 K_n=\max_{d\le n,\ D>0}\frac{B}{D},\qquad
 L_n=\max_{d\le n,\ m>0}\frac{h+b}{m}.
$$
Use $K_1=0$ for the empty maximum. These maxima over nonempty sets are finite. We have $L_n\ge2$ by a single point. Let $C_b$ be the optimal FEI constant in bits for signs in arbitrary dimensions, possibly infinite. By the [indicator identity](../vector/INDICATORS.md), $\sup_n L_n=C_b/2$. We obtain
$$
 \begin{gathered}
 L_n\le\max(2,K_n),\qquad K_n\le L_n+2,\\
 \boxed{\displaystyle
 K_n\ge4\quad\Longrightarrow\quad
 K_n\le L_n+c+(K_n-3)2^{7-2K_n},\qquad c=1/\ln2 .}                 \tag{1}
 \end{gathered}
$$
This sharpens the conditional comparison of [DEFICIT](../symmetry/DEFICIT.md) and works in each dimension for the two set ratios. In particular, if $C_b<\infty$ then $C_b/2\le\sup_n K_n<C_b/2+2$. This does not supply a value for $C_b$.

## 1. At a finite maximum

The first inequality follows directly by writing $(h+b)/m=(B+2b)/(D+b)$. Suppose $K=K_n\ge4$. Choose a maximizing set $A$ in the smallest possible dimension. Every coordinate has $g_i>0$. Otherwise it is independent fair or fixed by CHAIN (3) and $B,D$ are unchanged on average by restriction. Since $D>0$ and both children satisfy $B'\le K D'$ even at $D'=0$, some positive-deficit child must attain $K$, contrary to the choice. At any coordinate
$$
            K g_i\le\delta_i B
              \le \min\{\Phi(e_i)-2\Delta_i,\
                              g_i[3+\tfrac12\log_2(1/g_i)]\}.     \tag{2}
$$
Hence $g_i\le 2^{6-2K}\le1/4$. The case $e_i\ge3/4$ is impossible by the stronger $26/7$ estimate in CHAIN §2. On $1/2\le e_i\le3/4$ we have $g_i\ge h_2(q/2)-q$ for $q=1-e_i\in[1/4,1/2]$. The concave right side exceeds $1/4$ at both endpoints. Thus
$$
        0<e_i<1/2,\qquad e_i\le2g_i\le 2^{7-2K},\qquad
                      \Delta_i\le e_i^2 .                          \tag{3}
$$
In particular every coordinate has small outside-neighbor probability under the uniform measure on $A$ when $K$ is large.

## 2. Adding the one-bit estimates

Write $D_S=h-\sum_i H(S_i\mid S_{-i})\ge0$ for the dual total correlation of the Fourier label. The spatial quantity $\tau=b-\sum_i\Delta_i=\sum_i H(X_i)-H(X)$ is also nonnegative. Put
$$
                 R=\sum_i\left[ce_i-\sum_T w_{i,T}F(2u_{i,T})\right].
$$
This is nonnegative by $F(y)\le cy$ in CHAIN. In fact $R\ge (c/6)\sum_{i,T}w_{i,T}(2u_{i,T})^2$ by the second derivative bound there. Equation (1) of CHAIN gives, with $s_i=\delta_i B-Kg_i\ge0$,
$$
 \sum_i s_i=h-D_S+cm-R-Km+(K-2)\sum_i\Delta_i.
$$
Using $h+b\le L_n m$ we obtain the more precise inequality
$$
         (K-L_n-c)m+D_S+R+\tau+\sum_i s_i
                          \le (K-3)\sum_i\Delta_i .                 \tag{4}
$$
Since $\sum\Delta_i\le 2^{7-2K}m$, this proves the last line of (1). The extra term there is at most $1/2$ by differentiating for $K\ge4$, and $c+1/2<2$. At $K_n<4$ use $L_n\ge2$. Also, substituting $h=K(m-b)+b$ directly gives
$$
        (K-1)b+D_S+R+\sum_i s_i=cm+(K-2)\sum_i\Delta_i .           \tag{5}
$$
In particular $b/m\le[c+(K-2)2^{7-2K}]/(K-1)$. Hypothetical maximizing sets with diverging ratios must have very small codimension relative to boundary per point. This restriction concerns exact maxima after deleting inessential bits. Appending an arbitrary collection of fixed bits would preserve $B,D$ and could destroy it.

For strictness after taking suprema, below four we may use $C_b/2>2$. Here is an elementary witness independent of earlier numerical certificates. On three selector bits and a fourth bit $y$, return the common sign of the three when they agree and $y$ otherwise. Its mean vanishes. The coefficient on $y$ is $3/4$ and the other seven nonzero coefficients have magnitude $1/4$, as seen by expanding the two exceptional events. The influence is $3/4+3/4=3/2$. Its entropy exceeds two since $7/4+(9/16)\log_2(16/9)>2$ by $16^9>2^4 9^9$. Composing a balanced sign repeatedly on disjoint inputs yields ratios tending to its entropy divided by its influence minus one, by the product rule on occupied blocks. This proves $C_b>4$. The lower comparison $\sup_n K_n\ge C_b/2$ also follows from the graphs of signs.

## 3. A necessary restriction test for arbitrary blocks

For any set of directions $P$ at the same maximizing set, write $Q=P^c$, $m_P=\sum_{i\in P}e_i$, $\Delta_P=|P|-H(X_P)$ and $g_P=m_P-\Delta_P$. Fixing $P$ loses exactly $g_P$ in expected $D$. The mixed observation argument in DEFICIT gives
$$
  K g_P\le H(S_P\mid S_Q)+I(X_P;S_Q)-\Delta_P,\qquad
  I(X_P;S_Q)\le12g_P .
$$
One can replace the second upper bound by $cm_P-\Delta_P$. To see this, reveal $P$ successively. At each bit, its information about $S_Q$ is no greater than the information about the Fourier label of **all** the remaining directions in the current fiber. The latter is bounded by $ce_i-\Delta_i$ by CHAIN (2). The two observations have the same marginal on the bit and $S_Q$ by Parseval on the intermediate coordinates. The expected $e_i$ at its reveal equals its original value by counting neighbors, while the expected $\Delta_i$ sum is $\Delta_P$ by the chain rule. Hence
$$
          H(S_P\mid S_Q)\ge(K-c)m_P-(K-2)\Delta_P .                 \tag{6}
$$
Summing the singleton lower bounds is stronger because $\sum_{i\in P}\Delta_i\le\Delta_P$. The new opportunity is to exploit the actual slack of these comparisons for sets with complicated restrictions. The estimates above still allow arbitrarily small $e_i$ and large $K$.
