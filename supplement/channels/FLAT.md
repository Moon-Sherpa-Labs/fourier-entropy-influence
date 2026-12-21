# Why adding arbitrary parity queries still has a limitation

For a Walsh law $p$ on $n$ bits put
$$
  B_p(s)=\max_{U\ni s}
       \left[\ln\frac1{p(U)}-(\operatorname{codim} U-1)_+\ln2\right]
$$
for $p_s>0$. Here $U$ ranges over **all affine subspaces** of the label cube, chosen separately for every atom. This includes all transcripts of successful equality tests on individual bits or parities, even when chosen adaptively on a path. The full space gives zero. By [WITNESS (1)](WITNESS.md), $0\le B_p(s)\le\tfrac12\ln(1/p_s)$. In that note the upper bound on entropy comes from a **lower** estimate for $\mathbb E B_p(S)$ using occupancy probabilities. Could one consistently recover enough entropy this way?

**Obstruction.** For every fixed nonconstant Boolean sign $f$ there are signs $g_m$ in growing dimensions with
$$
    \frac{H(g_m)}{I(g_m)}\longrightarrow\frac{H(f)}{I(f)},\qquad
    \frac{\max_s B_{p^{g_m}}(s)}{I(g_m)}\longrightarrow0.           \tag{1}
$$
The spectra can have full support. In particular for every $\gamma>0$,
$$
 \sup_g\frac{H(g)-\gamma\,\mathbb E B_{p^g}(S)}{I(g)}
                         =\sup_f H(f)/I(f)
$$
over nonconstant signs, including if infinite. This follows from (1) in one direction and nonnegativity in the other. Thus subtracting any fixed multiple of this best adjusted log mass does not lower the supremum. This does not preclude a bound on exact maximizers or an argument that uses additional Boolean structure.

## Deterministic construction

Take $F$ the product of $m\ge1$ independent copies of a sign on $a\ge1$ inputs. The positive base dimension is needed even for the auxiliary floor calculation. Put $d=ma$. Append $d$ unused inputs, calling the two binary words $x,y$ of length $d$. On these $2d$ bits put $b(x,y)=(-1)^{x\cdot y}$. Its Fourier coefficients are $2^{-d}(-1)^{u\cdot v}$ by summing in $x$ first. Each nonzero coefficient of $F$ has magnitude at least $2^{1-d}$, since the unnormalized sum on its $d$ original bits is even. Introduce $r=\lceil 4\log_2(m+1)\rceil$ selector bits, $D$ the indicator of all zeros, $\delta=2^{-r}$, and set
$$
                g_m=(1-D)F+D b,\qquad n=2d+r .
$$
For each data label let $A$ and $E$ be the respective coefficients of $F,b$. The selector coefficients are
$$
       (1-\delta)A+\delta E\quad\text{at zero},\qquad
          \delta(E-A)\quad\text{at every other selector label}.
$$
For $A=0$ their absolute values equal $\delta 2^{-d}$. Otherwise $|A|\ge2|E|$ so all their absolute values are at least $\delta 2^{-d}$ since $\delta\le1/2$. In particular
$$
                  p_s^{g_m}\ge \delta\,2^{-n}\qquad\text{for every }s .
$$
Every codimension $k$ affine subspace has mass at least $\delta 2^{-k}$. This gives $B_{p^{g_m}}(s)\le(r+1)\ln2$ **simultaneously**.

The change from the padded product takes place on at most a $\delta$ fraction of inputs. Each influence changes by at most $2\delta$ by the union bound at the endpoints. The total variation distance of Walsh laws is at most $2\sqrt\delta$ by Cauchy-Schwarz applied to the difference of squares and Parseval. In a maximal coupling record the disagreement indicator and then at most $n$ bits on disagreement. Thus $|H(g_m)-mH(f)|\le h(2\sqrt\delta)+2\sqrt\delta\,n\ln2=o(1)$. Also $|I(g_m)-mI(f)|\le2n\delta=o(1)$. This proves (1).

For an explicit subclass take $f$ exceptional at one point of a square. Its $m$-fold product has independent spectral bits and $H/I=2\ln2$. It satisfies (2) of [WITNESS](WITNESS.md) with no parents. On the perturbed signs even the most favorable affine measurements have adjusted log mass $o(I)$. This shows the loss of a particular proof mechanism under small edits, with no counterexample to the desired entropy inequality. The padding, selector and switch are part of this construction. [The earlier parity example](../smoothing/CONTAINMENT.md) concerned containment tests and would admit an inexpensive way to exclude the added branch by fixing a missing bit.
