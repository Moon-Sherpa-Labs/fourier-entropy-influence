# Why an observed label can identify its restriction

Here are two explicit failures of uniform savings in [RESTRICTIONS](RESTRICTIONS.md). All logs are natural. For the sign $g(x,y)=(-1)^{xy}$ the full spectral law is uniform on its four labels. A restriction leaving just one coordinate is a character up to sign, with label selected by the other bit. Each sampled restriction therefore reveals one fair bit of the row on every block with one surviving input.

Take $N$ disjoint copies and multiply their outputs. Conditional on a free set $A$ with $d$ doubly free blocks and $b$ singly free blocks, the $m$ row laws have independent uniform words of length $b$ and are otherwise uniform on the $2d$ doubly free positions. Thus $P$ is a product of the uniform law on the doubly free positions and the empirical distribution of the words. For an occupied bit in a doubly free block, the posterior in (3) of RESTRICTIONS is uniform on the rows with the observed word. For a given initial row this count has law
$$
                         K=1+\operatorname{Bin}(m-1,2^{-b}).
$$
On the singly free bits all row pair products $a_j b_j$ vanish. In particular,
$$
   \mathbb E[U_m\mid A]=2d\,\mathbb E[\ln2-h(L/K)],
                \qquad L\mid K\sim\operatorname{Bin}(K,1/2).
$$
The two posterior vectors at a nonempty pair in a doubly free direction agree, and their overlap is $1/K$. If $b>0$ and $m$ is much smaller than $2^b$, increasing $m$ need not buy a comparable factor in (3). In fact
$$
 \Pr(K>1)\le (m-1)2^{-b},\qquad
 \mathbb E(1/K)=\frac{1-(1-2^{-b})^m}{m\,2^{-b}} .
$$
The second identity follows by binomial expansion or integration. The loss per doubly free direction is between $\ln2\Pr(K=1)$ and $\ln2\,\mathbb E(1/K)$ by (1) there.

For fixed $0<t<1$, $b/N$ converges in probability to $2t(1-t)$ and $d/N$ to $t^2$. If $\limsup N^{-1}\ln m<2t(1-t)\ln2$, then $\mathbb E U_m/N\to2t^2\ln2$. If $\liminf N^{-1}\ln m>2t(1-t)\ln2$, then $\mathbb E U_m/N\to0$. To see both limits use the displayed bounds on a fixed-width typical interval for $b/N$, shrinking the width below the strict margin in the assumption. All conditional costs per block are bounded by $2\ln2$. This is an interference transition under exponential growth of the number of samples. The sign's actual entropy-to-influence ratio is $2\ln2$ throughout.

For a failure of a positive-only integrated bound already with just one block, let $f_n=(-1)^{\sum_{i<j}x_i x_j}$ on $n\ge2$ bits. In a restriction on $k$ bits the exponent has the same quadratic part and an affine term. The adjacency matrix over $\mathbb F_2$ has kernel zero when $k$ is even and the span of the all-ones vector when $k$ is odd. By the [quadratic calculation](../splitting/OSCILLATIONS.md) the restricted spectrum is uniform on the full cube for even $k$. Thus for even $k\ge2$ every pair has equal masses in all $m$ rows, and $\mathbb E_\epsilon\psi(\sum r_j\epsilon_j c_j)\ge1/(2m)$ by the first inequality of (1). Hence
$$
 \mathbb E U_m\ge\frac{nt}{4m}\big[1-(1-2t)^{n-1}\big] .
$$
Here $\mathbb E[k\mathbf1_{\{k\text{ even}\}}]=nt[1-(1-2t)^{n-1}]/2$ by differentiating the binomial generating function. On $1/n\le t\le1/2$ the bracket is at least $1-e^{-1}$. As $I=n/2$, the integral of $\mathbb E U_m/t^2$ per unit influence is at least $(1-e^{-1})\ln(n/2)/(2m)$. This rules out controlling that integral or the larger one with $2A_m$ by a uniform multiple of influence for any **fixed** sample count. [An obstruction with arbitrary weights](VARIATION.md) also handles the optimization of the number of samples and retains the signed cancellation at each individual scale.
