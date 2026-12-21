# An obstruction to rounding derivatives after a sharp degree cutoff

**Result.** The sufficient derivative condition in [DERIVATIVES.md](DERIVATIVES.md) fails at every fixed finite cutoff ratio $L>1$ for the particular choice $g_m=P_{\le\lfloor LmI\rfloor}F_m$. This includes the version using only typical Fourier labels. The obstruction concerns the derivative rounding argument. The functions used here have bounded entropy divided by influence.

This is a mathematical argument for review. The large products below are analyzed by inequalities, without enumerating their truth tables.

## 1. Precise assertion

Fix $L>1$. There is a nonconstant sign $f$ on a fixed finite cube, depending on $L$, with the following property. Use $H=H(f)$, $I=I(f)$, $F_m=f^{\otimes m}$, $a_T=\widehat F_m(T)$, $d_m=\lfloor LmI\rfloor$ and the projection $g_m$ defined above. Write $D_T$ for the signed face average against $\chi_T$ and $\Lambda_T=2^{1-|T|}\mathbb Z$. There are constants $\eta>0$ and sets of labels $\mathcal B_m$ of Fourier probability tending to one such that, for all sufficiently large $m$ and every $T\in\mathcal B_m$,
$$
\mathbb E\,\mathrm{dist}(D_T g_m,\Lambda_T)^2
\ \ge\ 2^{\eta m} a_T^2 .
$$
In particular the sum of these errors diverges exponentially even if restricted to **any** sequence of families with Fourier mass bounded away from zero. The quantifiers place $L$ first and take $m$ to infinity with the resulting sign fixed.

## 2. Two independent factors

Let $h$ be one except on the all-positive input of three signs, where it is negative. Its constant coefficient is $3/4$, and its seven nonconstant coefficients are all $-1/4$. Thus $I(h)=3/4$ and $H(h)/2>7/8$ by the nonconstant terms alone.

Choose an integer $r\ge512$ sufficiently large. Set $N=2^r$, $q=2^{-2r}$ and $\eta=1/r^2$. Require
$$
\eta<(L-1)/4,\qquad 4rL/N<\eta/4.
$$
These hold eventually for every fixed $L>1$. On other signs let $v$ be the parity of $N$ data coordinates if $2r$ controls are all positive, and one otherwise. Its constant coefficient is $1-q$. Its other nonzero coefficients have magnitude $q$ and occur on the nonempty control sets and on every control set joined to the **entire** data block.

Set $f=hv$. The two factors are disjoint, so the squared Fourier law is a product. In particular
$$
3/4<I=3/4+(N+2r)q<49/64,\qquad H/2>7/8.
$$
The entropy ratio stays bounded as $r$ increases. The entropy of $v$ is $-(1-q)^2\log_2((1-q)^2)+(2/q-1)4r q^2$, tending to zero. Also, whenever $T\subseteq U$ and $a_T\ne0$, one has $|a_U|\le|a_T|$. This follows factor by factor from the displayed spectra. In each copy, a nonzero label either contains no data or contains every data coordinate.

## 3. Typical labels and a further difference

For $\mathcal B_m$ take positive-probability labels with
$$
\big||T|-mI\big|\le m^{2/3},\qquad
\big|-\log_2(a_T^2)-mH\big|\le m^{2/3},
$$
such that at least $m/2$ copies have empty $h$ label and at least $m/2$ have empty $v$ label. The two groups of copies need not coincide. This family has mass tending to one since $9/16>1/2$ and $(1-q)^2>1/2$ and all four conditions follow from the weak law.

Given $T\in\mathcal B_m$, put $k=|T|$ and
$$
j=\left\lfloor\frac{d_m-k-\eta m}{N}\right\rfloor.
$$
For large $m$, $0<j\le Lm/N<m/2$. The numerator divided by $m$ tends uniformly to $(L-1)I-\eta>0$. Choose $j$ copies with empty $v$ label. Take one data coordinate in each and let $R$ be this set of $j$ coordinates. Let $T^+$ be $T$ enlarged by the full data blocks in those copies. It has size $k+jN$. Every nonzero frequency containing $T\cup R$ necessarily contains $T^+$. The remaining degree allowance $b=d_m-k-jN$ satisfies
$$
\eta m\le b <\eta m+N.
$$
Let $z$ be pointwise rounding of $D_T g_m$ to $\Lambda_T$. The operator $D_R$ is an $L^2$ contraction and $D_R z$ takes values in $2^{1-k-j}\mathbb Z$ because it is a signed average of $2^j$ lattice elements. Therefore
$$
\begin{aligned}
\mathbb E\,\mathrm{dist}(D_T g_m,\Lambda_T)^2
&=\|D_Tg_m-z\|_2^2\\
&\ge \|D_{T\cup R}g_m-D_Rz\|_2^2\\
&\ge \mathbb E\,\mathrm{dist}(D_{T\cup R}g_m,2^{1-k-j}\mathbb Z)^2 .
\end{aligned}
$$
This uses no independence of the rounding errors. The further difference is chosen as a function of the label, before evaluating any input.

## 4. The extra difference is smaller than half a lattice step

Let $n=N+2r+3\le 2N$ be the dimension of one copy. There are at most $\sum_{\ell\le b}\binom{mn}{\ell}$ frequencies in $g_m$ containing $T\cup R$ with nonzero coefficient, since all must extend $T^+$. For large $m$, $b\le2\eta m$. The logarithm in base two of the count is at most
$$
2\eta m\log_2(e n/(2\eta))
\le 2m(r+2\log_2 r+2)/r^2
\le 4m/r.
$$
Here we used $\sum_{\ell\le b}\binom{M}{\ell}\le(eM/b)^b$ at $0<b<M/2$ and monotonicity of $(eM/b)^b$ there.

Hence uniformly over the typical labels,
$$
\|D_{T\cup R}g_m\|_\infty
\le |a_T|2^{4m/r}
\le 2^{-7m/8+o(m)+4m/r}<2^{-k-j}.
$$
The last inequality uses $k/m=I+o(1)<49/64+o(1)$, $j/m\le L/N<1/64$ and $r\ge512$. Thus the nearest lattice point after the further difference is zero. The lower bound in Section 3 is exactly $\|D_{T\cup R}g_m\|_2^2$ at its final step.

## 5. Many extensions contribute to the squared norm

In passing from $T$ to $T^+$ the squared coefficient acquires a factor $(q/(1-q))^{2j}\ge 2^{-4rj}$. Put $l=\lfloor\eta m\rfloor$. For each choice of $l$ copies with empty $h$ label, add the first coordinate of that copy of $h$ to $T^+$. This is allowed even if the copy was used for a data block, since the factors have disjoint inputs. The cost is $l\le b$ degrees. Each squared coefficient acquires an additional factor $9^{-l}$. Distinct choices give distinct frequencies, so Parseval implies
$$
\|D_{T\cup R}g_m\|_2^2
\ge a_T^2\, 2^{-4rj}\binom{\lceil m/2\rceil}{l}\,9^{-l}
\ge a_T^2\,2^{-4rj}\left(\frac{1}{18\eta}\right)^l .
$$
The last estimate uses $\binom{a}{l}\ge(a/l)^l$. Now $4rj<\eta m/4$ and $\log_2(1/(18\eta))>3$. For large $m$ the factor on the right is at least $2^{\eta m}$. This proves the claim.

## 6. Scope and next questions

The full tensor product has exactly lattice-valued derivatives. Truncation removes coefficients needed for this cancellation. This example also survives the restriction to typical $T$ because the lower bound holds on each typical label separately. Filtering out atypical test labels alone cannot fix the method.

The proof does not exclude approximants that change coefficients, separate the scales of the two factors, or apply to a restricted class such as extremizers of $H/I$. It also does not exclude using a different scalar functional of the rounding errors. The sufficient theorem in DERIVATIVES.md is valid, but the sharp projection cannot meet its hypothesis uniformly.

[The accompanying test](cutoff_check.py) checks the finite parameter inequalities at sample cutoffs. On a separate small instance it computes the face differences on all inputs, verifies the lattice contraction inequality, and checks the count of extensions and the spectral bound directly. These tests are diagnostics, separate from the asymptotic proof above.


## 7. Extension to signs arbitrarily close to any ratio above two

More generally, fix any nonconstant sign $h$ with $H(h)>2I(h)$ and any $L>1$. Take $f_r=h v_r$ with the same independent rare parity factor from Section 2. The conclusion of Section 1 holds for each sufficiently large fixed $r$, possibly with a smaller positive exponent in place of $\eta$. Moreover $H(f_r)/I(f_r)\to H(h)/I(h)$ since $I(v_r),H(v_r)\to0$.

First there must be a strict inclusion $A\subsetneq B$ of two nonzero Fourier labels of $h$. If not, for each label $A$ in its support the derivative $D_A h$ would be the constant $\widehat h(A)$. The empty label cannot occur in an antichain of size greater than one, and a single label has zero entropy. For nonempty $A$ the lattice then gives $|\widehat h(A)|\ge2^{1-|A|}$, implying $H(h)\le2I(h)-2$, a contradiction.

Write $b_0=|B|-|A|$, $\beta=\widehat h(A)^2/2>0$, $c=\widehat h(B)^2/\widehat h(A)^2>0$ and let $M_h$ be the reciprocal of the smallest nonzero magnitude in the spectrum of $h$. All four quantities are fixed as $r$ grows. Use typical labels with at least $\beta m$ copies of $A$ in the $h$ component. All other conditions in Section 3 are unchanged.

Here $I(f_r)$ is bounded above by some fixed $K>0$ and bounded away from zero. For large $r$, $\eta<(L-1)I(f_r)$, and $j/m\le LK/N$. At Section 4 each forced data completion decreases magnitude. Each additional bit in the remaining degree allowance increases the magnitude by a factor at most $M_h$ in the aggregate sense that at most $b$ copies of $h$ change, and none increases by more than $M_h$. Consequently the extra term in the upper bound for $\log_2\|D_{T\cup R}g_m\|_\infty/m$ is at most $4/r+2\eta\log_2 M_h$ for large $m$. This tends to zero with $r$, while $H(f_r)/2-I(f_r)$ tends to the strictly positive gap for $h$. The strict half-step bound still follows.

In Section 5 take $l=\lfloor\eta m/b_0\rfloor$ and replace $A$ by $B$ in $l$ of the indicated copies. For sufficiently large $r$ and then sufficiently large $m$, the squared-norm lower bound divided by $a_T^2$ is at least
$$
2^{-4rj}\binom{\lceil\beta m\rceil}{l}c^l
\ge 2^{-4rj}(\beta c b_0/\eta)^l .
$$
The base-two exponential rate in $m$ has lower limit at least
$$
\frac{\eta}{b_0}\log_2(\beta c b_0/\eta)-4rLK/N>0
$$
for large $r$ because $\eta=r^{-2}$ and $N=2^r$. This proves the extension with the order of choices $h,L$, then $r$, then $m$.

Thus a requirement that the ratio merely be large cannot rescue the sharp projection argument. The product with $v_r$ need not itself maximize the ratio in its dimension. The extension leaves open whether a different construction works on exact maximizers.
