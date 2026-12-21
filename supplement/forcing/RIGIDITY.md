# What equality of the distance bound forces

Use a sequence of graphs of maximum degree at most $n\to\infty$ with eigenvectors and notation as in [DISTANCE](DISTANCE.md). Suppose $\beta\to b\in(0,1]$, $\|v\|_2=1$, $n\delta\to R/a$, where
$$
             q=b/2,\quad R=2\sqrt{q(1-q)},\qquad a=1/(1-q).
$$
All limits below hold for **any** tie choices for $g=\operatorname{sgn}v$. Write $M=\{x:s(x)>0\}$, $m=\mathbf1_M$, with $s=s_B(g)$ the sensitivity count on retained edges. Then
$$
 \boxed{\begin{aligned}
   &\mathbb E[s(s-1)]\to0,\qquad \Pr(M)\to q,\\
   &\left\| n(g-v)-\frac{2}{a}\,g(m-q)\right\|_2\to0,\\
   &\left\|(L_B/n-a)(m-q)\right\|_2\to0 .
 \end{aligned}}                                                    \tag{1}
$$
Here subtracting a scalar from an operator means subtracting that multiple of the identity. The first line controls even the contribution of exceptional vertices to the second moment, beyond the first moment used in the distance proof.

## Proof

Write $a_n=1/(1-\beta/2)$, $u=n(g-v)$, $A=(L_B-\beta)/n$, $G=2a_n\,\mathrm{Id}-A$, $r=A u$. For the clipped $h$ of DISTANCE and $D=\|h\|_2$, that proof gives
$$
   a_n^2\|u\|_2\ge\|G A u\|_2\ge a_n D-o(1),\qquad
                                     \liminf D\ge R .
$$
The two outside limiting bounds are both $a R$. On the spectrum of $A$, for all large $n$,
$$
       a_n^4-[x(2a_n-x)]^2
       =(x-a_n)^2[a_n^2+x(2a_n-x)]
       \ge (a_n^2/2)(x-a_n)^2 ,
$$
using $-\beta/n\le x\le2$. Thus $\|(A-a_n)u\|_2\to0$. In particular $r=a u+o_{L^2}(1)$, $\|r\|_2\to R$, and $\|(A-a)r\|_2\to0$ by boundedness of $A$.

Now $r=(2s-\beta)g$ and $\mathbb E s\to q$ by DISTANCE, so $\mathbb E s^2\to(R^2+b^2)/4=q$. Integrality gives $\|s-m\|_2^2\le\mathbb E s(s-1)\to0$. This proves the first two conclusions. For any bounded $h_0$,
$$
   |L_B(g h_0)(x)-g(x)L_B h_0(x)|
                       \le 2 s(x)\|h_0\|_\infty.
$$
Since $\|s\|_2$ stays bounded, dividing by $n$ and taking $h_0=m-q$ transfers the equation for $r$ to the last line of (1).

At vertices of $M$, $L_B m$ counts neighbors outside, and $a(1-q)=1$. At other vertices it is minus the number of neighbors in $M$. Thus in root mean square, divided by $n$, the two counts tend to $1$ and $q/(1-q)$ on their respective sets. In particular $M$ spans $o(nN)$ edges. These are mean-square constraints, not exact local identities. The upper endpoint $b=1$ corresponds to the largest possible value of $q/(1-q)$.

## Fourier consequences for cube subgraphs

Suppose $B$ is a spanning subgraph of the $n$-cube with maximum **missing** degree $d=o(n)$. Then $\|L_{\rm cube}-L_B\|\le2d$ and the conclusions giving approximate eigenvectors transfer to the cube. For the normalized squared Walsh spectra of $u$ and $m-q$,
$$
                 2|S|/n\ \longrightarrow\ a\quad\text{in }L^2.
$$
Indeed these vectors have norms bounded away from zero, and full cube eigenvalues are $2|S|$. The sign $g$ itself has mean frequency size at most $d+q+o(1)$. So in (1) a small error of order $1/n$ in norm has an asymptotically high Fourier degree after normalization. The small error does not imply small **normalized** entropy of the error.

The gap at $b=1/16$ is not resolved by this separation of scales. [MARKERS](MARKERS.md) constructs examples where the normalized error has a positive entropy per ambient coordinate and others where it has zero limiting entropy per coordinate, both at any fixed seed ratio.
