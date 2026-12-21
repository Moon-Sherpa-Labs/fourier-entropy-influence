# How close can a positive graph eigenvector be to a sign?

Here “positive” refers to the eigenvalue. Use [the uniform normalization](SWITCH.md) on any unweighted finite undirected simple graph $B$ with maximum degree at most $n$. The graph need not be regular, connected or part of a cube. Put $L=L_B$. For any probability-unit real eigenvector $v$ at $0<\beta<2$ let
$$
      \delta=\min_{g:\,g(x)\in\{-1,1\}}\|v-g\|_2
             =\sqrt{2-2\mathbb E|v|}.
$$
A minimizing $g$ is the pointwise sign with arbitrary ties. For a sequence with $n\to\infty$ and $\beta\to b\in(0,2)$,
$$
 \boxed{\displaystyle
       \liminf n\delta\ \ge\ (1-b/2)\sqrt{b(2-b)} .}               \tag{1}
$$
There is no restriction on vertices of large sensitivity or spikes in the eigenvector. The constant is attained asymptotically for $b=1/16$ even in a regular cube subgraph with a simple second mode separated from the rest. See [FIXED](FIXED.md).

## 1. Integer sensitivities and a clipped test

It suffices to work along any subsequence with $n\delta\le K$ for fixed $K$. Write $s(x)$ for the count of sign-changing neighbors in $B$ and $\mu=\mathbb E s$. Thus
$$
   Lg=2sg,\quad
   r=(L-\beta)g=(L-\beta)(g-v)=(2s-\beta)g,\quad
   2\mu-\beta=\langle g-v,(L-\beta)(g-v)\rangle .
$$
These are exact identities, including ties. From $0\le L\le 2n\,\mathrm{Id}$ by the edge energy formula, we get $\mu=\beta/2+O_K(1/n)$, $\|r\|_2\le2K$, and $\mathbb E s^2\le(K+1)^2$. A second moment bound alone need not make the **second** moment in a moving tail negligible.

Let $T=\lfloor n^{1/3}\rfloor\ge2$, $s'=\min(s,T)$, $h=(2s'-\beta)g$ and $D=\|h\|_2$. Then
$$
 \mathbb E(s-s')\le (K+1)^2/T,\quad
 D^2=4\mathbb E(s')^2-\beta^2+O_K(1/T)
       \ \ge\ \beta(2-\beta)-O_K(1/T).                           \tag{2}
$$
Here $\mathbb E(s')^2$ denotes the second moment. The inequality uses $s'^2\ge s'$ for integer counts.

Set $A=(L-\beta)/n$ and $a=1/(1-\beta/2)>1$. Then
$$
  \| (2a\,\mathrm{Id}-A) r\|_2\le a^2 n\delta
$$
for all sufficiently large $n$. Indeed $r=n A(g-v)$ and $|x(2a-x)|\le a^2$ throughout $[-\beta/n,2]$ eventually, directly by the maximum on $[0,2a]$ and the value at the small negative endpoint. This polynomial avoids inverting an operator with a kernel.

Write $G=2a\,\mathrm{Id}-A$. At every vertex with $s>T$ we have $h(x)=(2T-\beta)g(x)$ and $\|h\|_\infty\le2T-\beta$. Consequently
$$
       g(x)(Gh)(x)\ \ge\
       (2a-2\deg_B(x)/n+\beta/n)(2T-\beta)\ge0 .
$$
The off-diagonal entries on neighbors are $1/n$. This proves $\langle Gh,r-h\rangle\ge0$, even if $s$ is as large as $n$ on a small exceptional set. It is the reason clipping only one side of the pairing is safe.

## 2. The energy estimate and the constant

On each unchanged edge the squared difference of $h$ is $4(s'(x)-s'(y))^2\le4(s'(x)^2+s'(y)^2)$. Each changing edge contributes at most $16T^2$, and there are $N\mu/2$ of them. Hence
$$
   \langle h,A h\rangle
       \le 4\mathbb E(s')^2 +8\mu T^2/n
       \le D^2+\beta^2+O_K(n^{-1/3}).
$$
Here and in (2) the constants can be chosen uniformly on compact subintervals of $(0,2)$. Combining the estimates yields
$$
 a^2 n\delta D\ge\langle h,G r\rangle
   \ge\langle h,G h\rangle
   \ge (2a-1)D^2-\beta^2-O_K(n^{-1/3})
   \ge a D^2-O_K(n^{-1/3}),
$$
because $(a-1)\beta(2-\beta)=\beta^2$. Divide by $a^2D$ and use (2). This proves (1), even with an $O_K(n^{-1/3})$ error below the expression at the current $\beta$ on such compact subintervals.

In particular a sign cannot itself be a nonzero mode with eigenvalue in $(0,2)$, also immediate from $Lg=2sg$. Merely using the global norm $2n$ and the integer moment gives $\sqrt{b(2-b)}/2$ as a lower bound on $n\delta$. The sharper argument above improves that bound for $b<1$. No optimality is asserted at general $b$.
