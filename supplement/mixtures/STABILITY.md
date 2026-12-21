# The same failure near any attained ratio

Fix any nonconstant sign $h$ on $d$ inputs. There are signs $u_J$ on these inputs and additional independent ones such that
$$
 \Pr(u_J\ne h)\to0,\qquad
 \sum_i|\mu_i(u_J)-\mu_i(h)|\to0,\qquad
 H(u_J)\to H(h),\qquad H(u_J)/I(u_J)\to H(h)/I(h).
$$
Here $h$ is extended by ignoring the new bits. Yet uniformly in all choices of the shift law admitted in [VARIATION](VARIATION.md),
$$
   \frac{B_{u_J}(0)+\int_0^1[B_{u_J}'(t)]_+\,dt}{I(u_J)}
                  \longrightarrow\infty .
$$
If $h$ is balanced, so is $u_J$. A bound on its largest single influence is preserved for large enough $J$.

Use $n=4096^J$, $r=12J+\lfloor\frac12\log_2 J\rfloor$, $p=2^{-r}$, and let $f$ be the sign there. Thus $J^{-1/2}\le pn<2J^{-1/2}$. Take $u_J=hf$ on disjoint inputs. The disagreement is $p/2$. The original influences are unchanged by multiplication and the additional ones sum to at most $2pn$. The entropy is additive since the unrestricted Fourier law is a product, and $H(f)\le5pn\ell$ with $\ell=\ln2$. These give the convergence statements.

For a fixed weight law on shifts of the product cube, project it onto each factor, merging duplicates. Each projected law satisfies the conditions of VARIATION. Given a mask, shifts, weights and common word, the two labels are conditionally independent given the chosen row. Thus the entropy of the pair is between the sum of the two individual mixed entropies and the sum of the mixed entropy on $h$ and the **mean individual row entropy** on $f$. More precisely the latter is the lower bound, by conditioning on the row in the second term of the chain rule. After averaging,
$$
    B_h(t)+F^f_1(t)/t\ \le\ B_{u_J}(t)\ \le\ B_h(t)+B_f(t).
                                                                    \tag{1}
$$
At zero the base is additive since each one-bit experiment concerns just one factor.

Uniformly in the projected law, $|B_h(t)-B_h(0)|\le 2d(d-1)t\ell$. Indeed the singleton contribution is $(1-t)^{d-1}B_h(0)$ with $B_h(0)\le d\ell$. The remaining contribution is at most $\ell\mathbb E[|A|\mathbf1_{|A|\ge2}]/t\le d(d-1)t\ell$. These arguments also apply if the optimizing law varies with $J$.

If the projected light mass on $f$ is at least $1/100$, its base is at least $pn\ln n/800$ by (5) there, which diverges. Otherwise use the lower bound in (1) at $t_j$ and upper bound at $s_j$ for
$\lceil J/4\rceil\le j\le\lfloor J/2\rfloor$. Both $F_1^f(t)/t$ and $B_f(t)$ are within $pn\ell/20$ of $pn\ell Q(t)$ there. The change of $B_h$ between endpoints is at most $4d(d-1)t_j\ell=o(pn)$ uniformly on this range since $t_j\le2n^{-1/4}$. Each rise on the product is therefore at least $pn\ell/20$ for all sufficiently large $J$. The number of disjoint intervals grows linearly in $J$, proving divergence in this case too.

This shows why restricting a proposed positive-variation argument to near-maximal ratios, even with balance if imposed on the starting examples, would require an additional hypothesis. The construction does not assert that any $u_J$ maximizes the ratio in its own dimension. The full signed integral retains its exact value.
