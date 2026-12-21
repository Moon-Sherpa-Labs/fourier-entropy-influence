# A uniform obstruction to the single translation charge

For sign $f$ consider the right hand side of [ENTROPY (4)](ENTROPY.md),
$$
 U_\mu(f)=n\ln2-H(\mu)+\frac2N\sum_{e} h((\mu*a)_e),\qquad
       a_{xy}=\mathbf1_{f(x)\ne f(y)} .
$$
The infimum over **all** shift laws, including laws with arbitrary correlations, can be arbitrarily large relative to influence. This persists for the balanced nearly saturated [regular tests](REGULAR.md). The following proof gives its exact value for a family.

On a $k$-cube take a single negative point at zero, with $k\ge3$. Put $a=2^{1-k}$, $I_0=ka<1$. Use $m$ disjoint copies, an extra parity bit, and arbitrary unused coordinates. Let $F$ be the product of their signs. Then
$$
                   \inf_\mu U_\mu(F)=mk h(a).                      \tag{1}
$$
For the proof, in block $j$ the edge in direction $i$ changes if and only if the other $k-1$ bits are zero. Under a random shift the conditional changing probability is the mass of the corresponding word under the shift marginal $\nu_{ji}$ on those $k-1$ bits. The mean of the binary entropy over such edges is $a\sum_z h(\nu_{ji}(z))$. For uniform shifts this equals $h(a)$. For an arbitrary law the reduction compared with uniform shifts is at most
$$
             2a\big((k-1)\ln2-H(\nu_{ji})\big).                   \tag{2}
$$
To prove this let $\nu$ be a law on $1/a$ sites and put $D=\ln(1/a)-H(\nu)$. The reduction divided by $a$ is $D+\sum_z(1-\nu(z))\ln((1-\nu(z))/(1-a))$. The latter sum is at most $D$. Indeed $u\ln u-(1-u)\ln(1-u)$ summed over a probability vector is minimized at the uniform law. Its derivative on the open interval is $2+\ln(u(1-u))$. For any pair $u>v$ from the same probability vector, $u+v\le1$ implies $u(1-u)\ge v(1-v)$. Thus moving mass from a larger value to a smaller one until equality can only decrease the sum, including boundary cases by continuity. One can make the law exactly uniform by repeatedly pairing values straddling $a$ and stopping a transfer as soon as one of them reaches $a$.

Write $D_j=k\ln2-H(\mu^{(j)})$ for the deficiency on the full block. Summing the marginal deficiencies in (2) over $i$ gives at most $(k-1)D_j$ by the entropy chain rule. In a common bit order each bit occurs $k-1$ times, and conditioning on fewer earlier bits never decreases its entropy. Also $\sum_j D_j\le\Delta_\mu$ by subadditivity, even with the extra bits. The parity and unused bits have zero binary entropy term. We obtain
$$
 U_\mu(F)\ge mk h(a)+(1-2a(k-1))\Delta_\mu\ge mk h(a)
$$
because $2(k-1)2^{1-k}\le1$ for all $k\ge3$. Uniform shifts attain equality, proving (1).

**Failed stronger step.** The suggested coefficient $a/(1-a)$ in place of $2a$ in (2) is invalid. At $a=1/4$ and a point mass $\nu$, it would say $h(1/4)\le(\ln4)/3$. In fact the left side is larger, equivalently $4^8>3^9$. The binary divergence compared to $p\ln(p/a)-p+a$ by a second-derivative bound valid for $p\le a$ cannot be treated that way on the remaining interval.

## Regularization and the actual entropy

Fix $k$ first. Use exactly the $m=m(d)$ and the graph completion of REGULAR. It preserves the sign and the unused coordinates in (1). Consequently
$$
             \lim_{d\to\infty}\frac1d\inf_\mu U_\mu(F)
                 =\frac{h(a)}a\ge(k-1)\ln2 .
$$
Now $k$ can be arbitrarily large. This order of limits avoids a uniform concentration assumption on seeds. The argument also obstructs the specific bound from [ENTROPY (5)](ENTROPY.md) for the conductances of REGULAR. For every choice of $\mu,b$ its right side is at least $U_\mu(F)-E_c(K_F)$, directly by $h(u)\le 2b_e u+\ln(1+e^{-2b_e})$ on each edge and the positive part comparison. Here $E_c(K_F)/d\to2$. Likewise if (7) gave a uniform $O(d)$ bound via the stated approximations it would upper bound $U_\mu(F)$ for the subspace law in its proof. Such approximations cannot always exist with absolute constants.

The actual one-block probabilities are $(1-a)^2$ at zero and $a^2$ on each nonzero label. Thus the entropy per block is at most $2a+4a\ln(1/a)$, and
$$
             H(F)/I(F)\le (2+4(k-1)\ln2)/k\le4\ln2 .
$$
The last inequality follows from $2<4\ln2$. There is no obstruction to FEI here.

In this example [the refinement (8)](ENTROPY.md) does avoid the loss. Partition the labels according to which blocks carry a nonempty label, take $\mu$ concentrated at zero, and put $v=2a-a^2$. The active indicators are independent of each other with probability $v$, and a piece with $l$ active blocks has size $(2^k-1)^l$. The resulting bound $m h(v)+mv\ln(2^k-1)$ is the exact entropy, since all labels in each piece are equiprobable. This uses knowledge of the spectral structure of these products.
