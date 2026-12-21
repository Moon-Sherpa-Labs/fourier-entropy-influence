# A deterministic input partition with no additive cost

Use **bits**. For a nonempty set $A$ on a fair cube put $\mu=\Pr(A)$, $b=\log_2(1/\mu)$, and let $X$ be uniform on $A$. If $m=|\partial A|/|A|$ counts missing neighbors per point from inside, put $D=m-b$. For a coordinate subcube $C$ write $k(C)$ for its number of fixed coordinates and
$$
            \Gamma(A)=\max_C\frac{\Pr(A\cap C)^2}{\Pr(A)\Pr(C)} .
$$
We prove
$$
 \boxed{\ \Gamma(A)\ge 2^{-9D}.\ }                                  \tag{1}
$$
Furthermore there is a deterministic partition of $A$ with index $J=J(X)$, having each piece $B_j$ contained in a coordinate subcube $C_j$, such that for $k_j=k(C_j)$,
$$
 \boxed{\ H(J)+\mathbb E|k_J-b|\le93D .\ }                         \tag{2}
$$
This improves the exponent 340 of [the overlap bound](../vector/SUBCUBE.md) and removes the additive term of [the earlier partition](../lattice/TRANSPORT.md). No efficiency of finding a code is asserted. Piece probabilities $p_j=\Pr_X(B_j)$ are measured inside the original set. Subcubes may overlap and need not exhaust the ambient cube.

## 1. A random true pattern

Use a split of the coordinates into $U,V$ from [MASKS §1](../lattice/MASKS.md), with $X=(Z,Y)$ in those two blocks, $M=I(Z;Y)\le D$ and
$$
       \mathbb E(b_U(Y)+b_V(Z))=b+M,\qquad
       \mathbb E(d_U(Y)+d_V(Z))\le2D.
$$
For clarity, $b_U(y)=|U|-H(Z\mid Y=y)$, $s_i(y)=H(X_i\mid Z_{-i},Y=y)$ and $d_U(y)=\sum_{i\in U}[H(X_i\mid Y=y)-s_i(y)]$. The other side uses exchanged roles. A fair independent split has the asserted upper bound on average by differentiating the entropy of a random projection. We fix one qualifying split, allowing an empty block.

In a nonempty fiber at $y$, choose $F_U(y)$ as the coordinates whose smaller bit probability $p$ is at most **one eighth**. Then
$$
  2H(X_{F_U(y)}\mid Y=y)-|F_U(y)|+b_U(y)\le3d_U(y).                \tag{3}
$$
Indeed write $s=s_i(y)$ and $h=h_2(p)$. Then $s\le2p$ by counting the free pairs. By the entropy chain rule $b_U(y)\le\sum_{i\in U}(1-s_i(y))$. On chosen coordinates the left side of (3) costs at most $2h-s$, bounded by $3(h-s)$ since $h\ge4p\ge2s$ on $[0,1/8]$. On the others $1-s\le3(h-s)$ since $3h\ge 1+4p\ge1+2s$ on $[1/8,1/2]$. Both scalar inequalities follow by concavity from $h_2(1/8)\ge1/2$, checked by $7^7\le 2^{20}$.

Given $X=(Z,Y)$ draw $Y'$ according to $Y$ given $Z$, and $Z'$ according to $Z$ given $Y$, independently conditional on $X$. Specify the actual values of $Z$ on $F_U(Y')$ and the actual values of $Y$ on $F_V(Z')$. Denote the resulting subcube by $C$ and let $k=k(C)$. It contains $X$. As in [TRANSPORT §1](../lattice/TRANSPORT.md),
$$
       I(X;C)\le 2M+
            H(Z_{F_U(Y')}\mid Y')+H(Y_{F_V(Z')}\mid Z').
$$
Indeed for the first message one can first send $Y'$ with mutual information $M$ about $X$, then the indicated values. The two messages are conditionally independent given $X$. Each of $(Z,Y')$ and $(Z',Y)$ has the original joint law. Consequently, by (3),
$$
                2I(X;C)+b-\mathbb E k\le3M+6D\le9D .              \tag{4}
$$
For every message $c$ of positive probability set $I_c=\mathrm{KL}_2(P_{X\mid C=c}\Vert P_X)$. Because $X\in c$ in that conditional law, $I_c\ge-\log_2 P_X(c)\ge k(c)-b$. In particular
$$
  -\log_2\Gamma(A)\le b-k(c)-2\log_2 P_X(c)
                        \le b-k(c)+2 I_c.
$$
Average and use (4) to prove (1). The same calculation gives a useful joint price, with $a(c)=(b-k(c))_+$,
$$
    I(X;C)+\mathbb E a(C)\le2I(X;C)+b-\mathbb E k\le9D,           \tag{5}
$$
since $(k(c)-b)_+\le I_c$.

## 2. Making the code deterministic

Draw an infinite sequence of independent messages from the tilted law
$Q(c)=P_C(c)2^{-a(c)}/Z_0$ with $Z_0=\sum_cP_C(c)2^{-a(c)}\le1$. For input $x$ stop at the first index $J$ with $x\in C_J$. Before fixing the sequence, let $s_x=Q\{c:x\in c\}>0$. The mean index is $1/s_x$, so the mean of $\log_2 J$ is at most $\log_2(1/s_x)$. The accepted message has law $Q_x=Q(\cdot\mid x\in c)$. Both the tilt and the stopping rule enter the bound
$$
 \mathbb E_{Q_x}a\le\log_2\frac1{Z_0s_x}
       \le \mathrm{KL}_2(P_{C\mid X=x}\Vert P_C)
                            +\mathbb E[a(C)\mid X=x].
$$
The first follows from nonnegativity of $\mathrm{KL}_2(Q_x\Vert P_C)$ and the second from that of $\mathrm{KL}_2(P_{C\mid X=x}\Vert Q_x)$. Thus the mean over the sequence and $X$ of $4\log_2 J+a(C_J)$ is at most $45D$. Fix a sequence attaining at most this mean, with every input in the finite support assigned a finite index.

Now $H(J)\le1+2\mathbb E\log_2 J$ by comparison to the probability law proportional to $j^{-2}$ on positive integers. For each used index, $p_j\le P_X(C_j)\le2^{b-k_j}$, so $\mathbb E(k_J-b)_+\le H(J)$. We have proved
$$
                 H(J)+\mathbb E|k_J-b|\le 2+45D .                 \tag{6}
$$
This proves (2) when $D\ge1/24$.

## 3. Removing the constant even for very small deficits

When $D<1/24$, choose a subcube attaining (1). Its codimension $k$ has $|k-b|\le9D$ by bounding the intersection by the smaller of the two sets. The fraction $\delta=P_X(X\notin C)$ is at most $1-2^{-9D}<1/4$ since the overlap is at most $P_X(C)$. Here $2^{-3/8}>3/4$ by raising to the eighth power. If $\delta=0$ use one piece. Otherwise split into $A_0=A\cap C$ and $A_1=A\setminus C$. Each point outside a coordinate subcube has at most one neighbor inside it, so the number of undirected edges between these two pieces is at most $\delta|A|$. Thus
$$
    (1-\delta)D_0+\delta D_1
       =D+2\,\frac{|E(A_0,A_1)|}{|A|}-h_2(\delta)
       \le D+2\delta-h_2(\delta).
$$
The sign of the edge term is positive because cutting creates a missing neighbor at both endpoints. Since $h_2(\delta)\ge3\delta$ up to $1/4$, we get $\delta\le D$, $h_2(\delta)\le3D$ and $\delta D_1\le D$.

Use the first piece with the chosen pattern, and use (6) on the second piece, whose own codimension is $b+\log_2(1/\delta)$. The full left side of (2) is at most
$$
       h_2(\delta)+9D+\delta[2+45D_1+\log_2(1/\delta)]\le62D .
$$
This also settles the degenerate case $D=0$, which produces a single subcube. None of these steps assumes a bound for the total boundary after the deterministic coding of §2.
