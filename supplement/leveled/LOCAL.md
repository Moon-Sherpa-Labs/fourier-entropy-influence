# Pointwise consequences of a small graph eigenvalue cutoff

Use the graphs and cutoff of [SPECTRAL](SPECTRAL.md). Throughout $g=\Pi_\lambda g$ with $\lambda=e^{-\sqrt d}$, $d\ge2$, $M=\|g\|_\infty$. Write $L$ for the unweighted full cube Laplacian. We obtain
$$
  \|L_Bg\|_\infty\le16 e(d+1)\lambda M,\qquad
  \|Lg\|_\infty\le (2d+16e(d+1)\lambda)M,                           \tag{1}
$$
and
$$
      \max_x\sum_{y\sim x}|g(x)-g(y)|^2
                   \le 8 M\|Lg\|_\infty .                          \tag{2}
$$
The bounds are valid without assuming $g$ is a single eigenfunction. In particular (2) is $O(d)M^2$ even at inputs where $|g|$ is small. The constants are not optimized.

## 1. An endpoint estimate for the graph semigroup

Take $M=1$ by homogeneity, with the zero case immediate. At time $2\ln d$, [HEAT (2)](HEAT.md) gives $N\Pi_\lambda(x,x)\le e^3 2^d$. Indeed $\lambda\,2\ln d\le2$ since $\ln d\le\sqrt d$, and $(d^2-d)d^{-4}\le1$. Thus for every integer $j\ge0$
$$
           |((L_B/\lambda)^j g)(x)|\le e^{3/2}2^{d/2}.
$$
The ordinary counting norm of the vector is at most $\sqrt N$ since the eigenvalue multipliers on this spectral subspace have absolute value at most one. Evaluate against the projected coordinate vector, whose norm is $\sqrt{\Pi_\lambda(x,x)}$.

Now $F(r)=(e^{-r L_B/\lambda} g)(x)$ has $|F(r)|\le1$ for all $r\ge0$. Let $l=d+1$, $R=l/(4e)$ and $P$ be the Taylor polynomial of $F$ of degree $l$ at zero. On $[0,R]$ the tail is at most
$$
             e^{3/2}2^{d/2}\sum_{j>l}4^{-j}<1
$$
by $j!\ge(j/e)^j$ from the integral estimate for $\ln(j!)$. Thus $|P|\le2$ there. The endpoint derivative bound for a polynomial of degree at most $l$ on this interval is $|P'(0)|\le(2l^2/R)\max|P|$. Here is a proof. On $[-1,1]$ interpolate at $x_j=\cos(\pi j/l)$, $j=0,\ldots,l$. The derivative weights at 1 in the Lagrange formula have signs $(-1)^j$. For $j>0$ this follows by differentiating the factor vanishing at $x_0$, and the weight for $j=0$ is $\sum_{j>0}(1-x_j)^{-1}>0$. Their absolute sum equals the derivative at 1 of $\cos(l\arccos x)$, a polynomial by the cosine recurrence, with the alternating prescribed values. This derivative is $l^2$ by the sine limit. Rescale with reflection to $[0,R]$.

Since $P'(0)=F'(0)$ this proves the first part of (1). The second follows by adding $L_A$, whose absolute row sum is $2d$. Also the same estimate iterates on the subspace, giving $\|L_B^k g\|_\infty\le(16 e(d+1)\lambda)^k M$.

## 2. Pointwise gradient bound on the full cube

Write $(\nabla g)_i(x)=g(x)-g(x+e_i)$ and $T_t=e^{-tL}$. Differentiating $T_{t-u}(T_u g)^2$ in $u$ and summing the edge squares yields
$$
 T_t(g^2)-(T_tg)^2
        =\int_0^t T_{t-u}\|\nabla T_u g\|^2\,du
        \ge t\,\|\nabla T_t g\|^2 .
$$
For the inequality, full cube translations commute with $T_s$, and Jensen applies pointwise to the vector of differences. This gives $\|\nabla T_t g\|_\infty\le M/\sqrt t$, with Euclidean norm on the gradient values. From $g=T_tg+\int_0^t T_u Lg\,du$ it follows that
$$
       \|\nabla g\|_\infty\le M/\sqrt t+2\sqrt t\,\|Lg\|_\infty .
$$
Use $t=M/(2\|Lg\|_\infty)$ if both norms are positive. If $\|Lg\|_\infty=0$ then $g$ is constant by the full edge energy identity. This proves (2). The argument did not assume translation invariance of the subgraph walk.

At an input with $|g(x)|\ge (1-\epsilon)M$ we also have
$$
   \sum_{xy\in B:\,y\sim x}|g(x)-g(y)|
           \le (16e(d+1)\lambda+2(n-d)\epsilon) M.
$$
For positive $g(x)$ the total signed sum is $L_B g(x)$ and the negative part has magnitude at most $(n-d)\epsilon M$. Negate $g$ for the other case. The result controls all large-amplitude vertices, but it need not force near-unit magnitude everywhere for the construction of SPECTRAL.

## 3. Small positive eigenvalues really occur

Take $d$ light coordinate directions and $m=d^2-d$ heavy directions. Originally the heavy graph is the union of $m$-cubes indexed by the $d$ light bits. Use the first light direction to pair these cubes into two sheets at each fixed assignment of the other $d-1$ light bits. In each sheet delete from $B$ the edge between the all-zero $m$-word and the word with just the first heavy bit set. At those two words add both edges joining the sheets to $B$. This square exchange keeps the degree $m$ everywhere in $B$, and the degree $d$ in its complement $A$. Since $m\ge2$, removing the single edge leaves each sheet connected by a three-step detour. The two sheets together are connected.

Let $f$ be the sign of the first light bit. It is orthogonal to the entire kernel of $L_B$ because it has mean zero on every component. Yet its influence in $B$ is $2^{1-m}$, from the two bridging edges per pair of sheets. Its Rayleigh quotient is $2^{2-m}$. Thus there is a positive eigenvalue at most $2^{2-m}$. The projection onto the exact kernel is identically zero on this sign, while the squared mass outside $\Pi_{\lambda_d}$ is at most $2^{2-m}/\lambda_d$ by the Rayleigh bound. One can multiply by parity on all other light bits to make $I_A=d-2^{1-m}$ and keep every assertion about $I_B$ and orthogonality. This meets the near-saturation condition for large $d$.

This is a failure of a proposed projection step. Both signs are characters and have zero entropy. The example does not disprove a separate reduction to exact kernels.
