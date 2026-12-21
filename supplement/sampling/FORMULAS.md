# Uniformity in the depth and dependence on the maximum gate arity

Let $C_r$ be the optimal ordinary ratio in nats on $r\ge1$ fair bits. Allow finite formulas with arbitrary sign gates of at most $r$ inputs, signs of independent fair bits at the leaves, and constants. No underlying bit occurs twice. For the supremum $\mathcal F_r$ of the resulting nonconstant ratios we have
$$
                  \boxed{C_r\le\mathcal F_r\le C_r+209 .}          \tag{1}
$$
The first inequality takes a single gate. The second uses the [comparison on arbitrary product spaces](EXCESS.md). In particular if $C_r$ diverges, $\mathcal F_r/C_r$ tends to one. The formula result controls growth relative to the unknown optimum. It gives no bound independent of $r$. For fixed $r$ the [earlier formula argument](../composition/GATES.md) gives stronger information on moments.

## 1. A gate with biased inputs

For a gate $g$ on independent sign inputs with means $x_j$, remove deterministic inputs. Set $u_j=1-x_j^2$, $u_A=\prod_{j\in A}u_j$. Use
$$
 g(X)=\sum_A b_A\prod_{j\in A}(X_j-x_j),\qquad
 p_A=u_A b_A^2,\quad v_j=\sum_{A\ni j}p_A=u_j\pi_j ,
$$
where $\pi_j$ is the probability that flipping input $j$ changes the output. The centered products are orthogonal, and taking the signed half-difference in input $j$ and squaring in mean proves the last identity. The same half-difference has mean $b_{\{j\}}$, whence $|b_{\{j\}}|\le\pi_j$. Set $D=\sum v_j-\operatorname{Var}g$.

For the raw averaged derivatives $b_A$ we obtain
$$
            \boxed{\sum_{A\ne\emptyset} p_A\ln(1/b_A^2)
                                      \le(C_r+209)D.}               \tag{2}
$$
Zero terms are omitted. On each centered bit the squared normalized basis function has entropy relative to the original input law equal to
$$
           k(t)=(1-2t)\ln((1-t)/t),\qquad t=\Pr(X_j=1).
$$
Indeed the tilted law interchanges the two probabilities. For a product these relative entropies add. Therefore the difference of the left side of (2) at $|A|\ge2$ from $G_2^+$ of [EXCESS](EXCESS.md) is
$$
 \sum_{|A|\ge2}p_A\sum_{j\in A}\big[\ln u_j+k(t_j)\big]
 =\sum_{|A|\ge2}p_A\sum_{j\in A}\big[\ln4-2h(t_j)\big]
 \le 2(\ln4)D .
$$
On singletons use $z^2\ln(1/z^2)\le2z(1-z)$ on $0\le z\le1$, with $z=|b_{\{j\}}|$. The resulting sum is at most
$$
       2\sum_j u_j(\pi_j-b_{\{j\}}^2)
             =2\sum_{|A|\ge2}|A|p_A\le4D.
$$
Now $202+2\ln4+4<209$. This proves (2) including the zero-excess case. The coefficient of $\ln u_j$ is important. Without a bias correction the ordinary entropy of a biased dictator can be positive when $D=0$.

## 2. Composition

Let the children $f_j$ have means $x_j$ and disjoint fair input sets. For a fair sign $f$ let $E(f)$ denote its nonempty Walsh entropy contribution in nats. Define $D(f)=I(f)-\operatorname{Var} f$. Then for $f=g((f_j)_j)$,
$$
 \begin{aligned}
 E(f)&=\sum_{A\ne\emptyset}p_A\ln(1/b_A^2)+\sum_j\pi_j E(f_j),\\
 D(f)&=D+\sum_j\pi_j D(f_j).
 \end{aligned}
$$
To verify this, for each nonempty Walsh label take $A$ to be its set of occupied children. Its coefficient is exactly $b_A$ times the product of its nonempty child coefficients, since centered children have no constant term. The mass of all labels with this $A$ is $p_A$. For the log contribution of one child the multiplier is $v_j/u_j=\pi_j$. Likewise a changing edge of child $j$ changes the whole sign with the independent probability $\pi_j$. The variance at the root is the variance of the gate evaluated at the actual product bias. This proves both identities. Constant children were substituted first.

Induction from $E=D=0$ on leaves and constants yields $E(f)\le(C_r+209)D(f)$. The missing empty-label entropy is at most $\operatorname{Var}f$, proving (1). Repeated children or overlapping inputs need not obey either identity. The [failure record](FAILURES.md) includes a two-use example.
