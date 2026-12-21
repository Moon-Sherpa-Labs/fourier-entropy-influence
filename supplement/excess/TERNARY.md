# Signed supports and a restriction on finite maximizers

This note uses bits. Allow $Z$ on a uniform $d$-cube to take values in $\{0,1,-1\}$ and exclude the identically zero function. Write
$$
 \mu=\mathbb E Z^2,\quad b=\log_2(1/\mu),\quad p_S=\widehat Z(S)^2/\mu,
 \quad h=H(p),\quad m=2\mathbb E_p |S|,\quad D=m-b,\quad B=h-b.
$$
Define $\mathcal K_n$ as the largest $B/D$ over these functions through dimension $n$ with $D>0$ (use zero for an empty maximum), and $\mathcal K=\sup_n\mathcal K_n$. Let $K_n$ denote the corresponding set optimum from [MAXIMA](MAXIMA.md). We prove
$$
 \boxed{\quad K_n\le\mathcal K_n\le 2K_{n+1},\qquad
        B\le D\left[3+\tfrac12\log_2(d/D)\right] .\quad}            \tag{1}
$$
At $D=0$ take the bound as zero. Moreover, for $n\ge3$ there is an exact maximizer in dimension at most $n$ with
$$
                 \boxed{D\ge m/8,\qquad b/D\le7.}                  \tag{2}
$$
This claim is about optimizing the ratio. It is false for arbitrary sets after appending fixed bits.

## 1. The graph and the energy

Put $A=\{Z\ne0\}$ and $X$ uniform on $A$. Define $e_i=2\Pr_p(i\in S)$. An undirected edge from $A$ to its complement contributes $1/|A|$ to $m$. An edge joining opposite nonzero values contributes $4/|A|$. All other edges contribute zero. Indeed the squared half-differences are $1/4$ and $1$ on those two kinds of edges respectively, and both endpoints occur in the average, multiplied by $2/\mu$. This is an auxiliary normalized quadratic energy. For a full sign, $m=2I(f)$ in [the ordinary convention](../reconciliation/TRACE.md). In particular $0\le e_i\le2$ and it dominates the fraction of $X$ leaving $A$ in that direction.

The inequality $p_S\le\mu$ gives $B\ge0$. Since $m\ge m(|Z|)$, the indicator result gives $D\ge D(|Z|)\ge0$. Equality $D=0$ means a coordinate subcube with constant sign on it. Indeed equality for the support is the elementary subcube equality in [PRUNING §2](../extremal/PRUNING.md), also obtained by the reveal proof, and there can be no opposite signs on an internal edge of the connected subcube. Then $B=0$.

A useful comparison lifts to the graph $A'=\{(x,s): Z(x)=s\}$ on one extra fair sign $s$, with indicator $(|Z|+sZ)/2$. Its normalized spectrum consists of equally weighted copies of the laws for $|Z|$ and $Z$ separated by the new bit. Its $b$ is $b+1$ and the extra bit contributes one to $m(A')$. Consequently
$$
  B(A')=\tfrac12[B(|Z|)+B(Z)],\qquad
  D(A')=\tfrac12[D(|Z|)+D(Z)]\le D(Z).
$$
This proves the comparison in (1). In particular for the optimal Boolean FEI constant $C_b$ in bits,
$$
                   C_b/2\le\mathcal K\le C_b+4
$$
by [MAXIMA](MAXIMA.md), with infinity possible. For the lower comparison one can also just use signs.

## 2. Reveals

Use the notation of [CHAIN](CHAIN.md) for $p$ the smaller spatial bit probability in the current support, $\Delta=1-h_2(p)$, $e=e_i$ and $g=e-\Delta$. All identities in CHAIN (1) and (2) hold for $Z$, using its real coefficients and choosing a child with probabilities proportional to the two support sizes. No positivity of coefficients or function values is used in the partial transform. For $e\le1$ the support imbalance still gives $\Delta\le d_0(e)$ since $e$ dominates the exterior-neighbor probability. For $e>1$ use $0\le\Delta\le1$ and $0<g\le2$. Then
$$
   \delta B\le\Phi(e)-2\Delta\le 2-2\Delta\le2g
                           \le g[3+\tfrac12\log_2(1/g)] .
$$
The scalar argument of CHAIN covers $e\le1$. Summation and Jensen on $[0,2]$ give (1). For $g=0$ we have $e=0$ or $e=\Delta=1$. The first means the function is independent of this bit. The second means the support fixes the bit. Both have $\delta B=0$.

## 3. Excluding large directional energies at a maximum

Fix $n\ge3$ and let $K=\mathcal K_n$. The indicator of masks $\{3,4,5,6,7\}$ on three bits has Walsh numerators $(5,-1,-1,1,-3,-1,-1,1)$, $m=1$, $D=\log_2 5-2$ and $B=(3/4)\log_2 5-(9/20)\log_2 3$. Thus $K>19/6$ by $5^{145}3^{27}<2^{380}$.

Choose a maximizer in its smallest dimension. The child comparison gives $K g_i\le\delta_i B$ in every coordinate, and $g_i>0$ by minimality as in MAXIMA. We show $e_i<3/4$. The range $e_i\ge1$ is excluded by $\delta_i B\le2g_i$. Suppose $3/4\le e_i<1$ and put $q=1-e_i$. The inequalities
$$
 K g_i\le\Phi(1-q)-2\Delta_i,\qquad \Delta_i\le1-h_2(q/2)
$$
imply $\Psi(q)\ge0$, where, writing $K_0=19/6$,
$$
          \Psi(q)=\Phi(1-q)-2+K_0 q-(K_0-2)h_2(q/2).
$$
We prove instead that $\Psi(q)<0$ on $0<q\le1/4$. It vanishes at zero. At $q=1/4$, $(1-\sqrt{15}/4)/2>1/64$, so
$$
 \Psi(1/4)\le h_2(3/8)+1-h_2(1/64)-2+K_0/4-(K_0-2)h_2(1/8)<0.
$$
For the last inequality use $h_2(3/8)<0.955$, $h_2(1/64)>0.116$, $h_2(1/8)>0.543$. All three comparisons follow by integer powers, checked in [ternary_checks.py](ternary_checks.py).

It remains to prove convexity. With $z=\sqrt{1-q^2}$ and $c=1/\ln2$, differentiation as in CHAIN gives
$$
 \Psi''(q)/c=\frac{K_0-2}{q(2-q)}
            -\frac1{1-q^2}-\frac{\operatorname{atanh}(z)-z}{z^3}.
$$
Here $z>0.96$ and $\operatorname{atanh}(z)=\ln((1+z)/q)\le\ln(2/q)$. Multiplying the two subtracted terms by $q(2-q)$ gives at most
$$
 \frac7{16}\frac{16}{15}+
          \frac{2q(\ln(2/q)-0.96)}{0.96^3}
 \le \frac7{15}+\frac{(2.08-0.96)/2}{0.96^3}<7/6 .
$$
The function $q(\ln(2/q)-0.96)$ increases up to $1/4$ since $1.96<\ln8<2.08$. Thus $\Psi$ is strictly convex, completing the exclusion.

## 4. Recovering (2)

Sum the maximality inequalities and use $h-\sum_i H(S_i\mid S_{-i})\ge0$ together with Jensen on $F$. This gives
$$
         (K-1)b\le\sum_i[(K-2)\Delta_i+F(e_i)] .
$$
Indeed $K\sum g_i\le h+\sum F(e_i)-2\sum\Delta_i$ and $h=K(m-b)+b$. For $x\in[0,3/4]$ the function $P(x)=(K-2)d_0(x)+F(x)$ is convex. For $0<x<3/4$, put $z=\sqrt{x(2-x)}$. Then
$$
  -F''(x)/c=\frac{\operatorname{atanh}(z)-z}{z^3}
     =\int_0^1\frac{t^2}{1-t^2+(1-x)^2t^2}\,dt
     \le\frac1{2(1-x)}\int_0^1\frac{t}{\sqrt{1-t^2}}\,dt
     =\frac1{2(1-x)}.
$$
The denominator estimate is arithmetic-geometric mean. Since $d_0''(x)/c=1/(1-x^2)$ and $K-2>1$, convexity follows. Thus $P(x)\le x P(3/4)/(3/4)$. The same two lower bounds for binary entropy give
$$
 P(3/4)\le0.457(K-2)+0.884 < \tfrac78\cdot\tfrac34(K-1)
                    \qquad(K\ge19/6).
$$
The last affine comparison holds at $19/6$ and the right slope is larger. Combining these estimates gives $b\le7m/8$ as claimed.

## 5. Consequence for the best constant as a function of support

Let $\mathcal K(s)$ be the supremum over ternary $Z$ with $D>0$, $b/D\le s$ for $s\ge0$. At $s=0$ it equals $C_b/2$. The quantities $b,B,D$ add under independent products. Therefore mixing ratios in proportion to their deficits by products and approximating weights from below gives a nondecreasing concave function on $s>0$ when finite. More explicitly, for seeds with support ratios $s_1\le s_2$, use integer copy counts making the fraction of total deficit from the second tend to $\lambda$ from below. The support ratio is at most $(1-\lambda)s_1+\lambda s_2$, and the objective tends to the corresponding weighted average. Supremizing proves concavity. Equations (1)–(2) show
$$
             \boxed{\mathcal K(s)=\mathcal K\quad(s\ge7).}
$$
If $C_b$ is infinite all these suprema are infinite. If finite, $\mathcal K(s)$ is continuous at each positive $s$ by concavity. No continuity at zero is assumed. See [the application to the earlier symmetric problem](PROFILE.md).
