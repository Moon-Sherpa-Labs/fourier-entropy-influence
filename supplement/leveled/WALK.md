# A sharp entropy estimate with average degree

Let $B$ be any spanning edge subgraph of the $n$-cube and $K_t=\exp(-t L_B)$. Let $m=2\#B/2^n$ be the average **retained** degree. Run the walk from a uniform vertex $X$ for time $t$ and call the endpoint $Y$. In nats,
$$
         \boxed{\quad H(Y\mid X)\ge m\,h((1-e^{-2t})/2).\quad}     \tag{1}
$$
It is sharp for unions of parallel full $m$-cubes for integral $m$. Unlike [the return estimate](HEAT.md), this entropy bound needs no minimum degree assumption. Unlike [the eigenvalue estimate](ENTROPY.md) it concerns a classical transition law.

For a fixed starting vertex let $u_y=K_t(x,y)$. The chain rule and reduction of conditional entropy under extra conditioning give
$$
 H(u)\ge\sum_i H(Y_i\mid Y_{-i},X=x)
       =\sum_{yz\ {\rm cube\ edge}} (u_y+u_z)
                                     h(u_y/(u_y+u_z)).
$$
Zero pairs are omitted. Discard all missing edges. Average over $x$ and let $F(t)=H(Y\mid X)$. Because the uniform law is stationary, $\mathbb E_x\sum_{yz\in B}(u_y+u_z)=m$. At $t>0$ every reachable vertex has positive probability by the walk expansion. There is no retained edge between the positive and zero sets. Differentiating on the positive set and using the Laplacian yields
$$
 F'(t)=\mathbb E_x\sum_{yz\in B}(u_y-u_z)\ln(u_y/u_z).
$$
For an edge pair let $r=|u_y-u_z|/(u_y+u_z)$. Per unit of weight $u_y+u_z$, the available lower bound for $F$ has integrand $s(r)=h((1-r)/2)$ and the exact derivative has integrand $j(r)=2r\operatorname{atanh}r$.

As a function of $s$, $j$ is decreasing and convex on $0<s\le\ln2$. Indeed
$$
      \frac{dj}{ds}=-2-2\frac{r}{(1-r^2)\operatorname{atanh}r}.
$$
The fraction increases in $r$ by differentiation since $(1+r^2)\operatorname{atanh}r\ge r$. As $r$ increases, $s$ decreases. The endpoint at $r=0$ follows by continuity. Set $\Psi(s(r))=j(r)$ and extend by zero for $s\ge\ln2$. For $m>0$ Jensen and monotonicity give $F'(t)/m\ge\Psi(F(t)/m)$. Now $s(e^{-2t})$ solves the corresponding equality, and both sides of (1) start at zero by continuity. On any open interval with $F(t)/m<s(e^{-2t})$ the difference has nonnegative derivative, impossible from its zero value at the left endpoint. This proves (1), with $m=0$ immediate. For parallel subcubes the retained bits flip independently, giving equality.

The mutual information of the endpoints is therefore at most $(n-m)\ln2+m(\ln2-h((1-e^{-2t})/2))$. The second term is at most $m(\ln2)e^{-4t}$ by the positive even-power series for the entropy deficit, including the endpoint. For a sign constant on every component, $f(X)=f(Y)$, but its output entropy is only the binary entropy of a single sign. This result does not upper bound the entropy of its Walsh law.

## A failed return-probability extension

One might ask for
$$
            \frac1N\sum_x\ln K_t(x,x)\le m\ln((1+e^{-2t})/2).
$$
This is false even on two bits. Keep two edges forming a path on three vertices and an isolated fourth vertex, so $m=1$. The path Laplacian has eigenvalues $0,1,3$ with eigenvectors proportional to $(1,1,1),(1,0,-1),(1,-2,1)$. At $e^{-t}=2/3$ its center return is $1/3+(2/3)e^{-3t}=43/81$ and each endpoint return is $1/3+e^{-t}/2+e^{-3t}/6=58/81$. The isolated return is one. The product exceeds the proposed fourth power exactly by
$$
                  (43/81)(58/81)^2-(13/18)^4=991/8503056>0 .
$$
Taking arithmetic means of the returns fails too. The example does not meet the minimum degree one required for the corresponding comparison in HEAT.
