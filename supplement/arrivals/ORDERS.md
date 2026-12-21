# Large local logarithms survive every fixed order

[The usual address sign](EXCURSIONS.md) refutes a positive power in one order. The example below allows the order to be chosen **after seeing the sign**. It rules out a uniform higher moment of the local logarithms even when one can choose the best fixed permutation. This is a probabilistic existence proof. It uses no asymptotic enumeration and makes no claim about schedules depending on reports.

## 1. Quantities and conclusion

For any sign $f$, subset of tested sites $U$ and next site $j\notin U$, let $y$ denote the remaining input outside $U\cup\{j\}$. Write for $A\subseteq U$
$$
 a_A(y)=\mathbb E_{U\cup\{j\}}f\chi_A,\qquad
 b_A(y)=\mathbb E_{U\cup\{j\}}f\chi_{A+j}.
$$
These are the partial coefficients of [PREFIX](PREFIX.md). In any fixed order, sum over the successive pairs $(U,j)$, $A$ and uniform $y$, with weight $b_A(y)^2$. Denote this unnormalized measure by $\nu$. It has mass $I(f)$. Set $Z=\ln(1+a_A^2/b_A^2)$ on positive weight.

For arbitrarily large $r$, there exists a sign with
$$
    1+r/2\le I\le 1+13r/2,\qquad H\le14r\ln2,\qquad
    \nu\{Z\ge (r\ln2)/8\}\ge2^{-22}
                              \quad\text{in every fixed order}.   \tag{1}
$$
In particular for any $s>1$ the best fixed-order value of $\int Z^s\,d\nu/I$ is unbounded on signs. The same is true for $\int |a_A/b_A|^\gamma\,d\nu/I$ for any $\gamma>0$. Even the normalized first moments are not uniformly integrable across this family, since the first-moment contribution beyond a diverging threshold is bounded below. Their means remain bounded by $H/I\le28\ln2$. An average over independent permutations cannot fix these counterexamples. The bound on the exceptional mass in (1) is for $\nu$, **before** dividing by $I$.

## 2. A finite random family

Take $r$ a sufficiently large multiple of four, $N=2^r$. There are $m=N+r$ core bits and $6r$ selector bits indexing $L=N^6$ alternatives. For each selector assignment $t$, choose independently the following data.

1. Choose a uniform set of $r$ address bits among the core bits.
2. Choose a uniform bijection from the $N$ address words to the other $N$ core bits.
3. Give each address word an independent fair sign.

At this selector assignment the output is the data bit indexed by the address word, times its assigned sign. Conditional on any selector the core influence is $1+r/2$, since changing an address bit goes to a different independent data bit. The selector influence is at most $6r$. For each selector the core Walsh support has at most $N^2$ labels by expanding one address indicator for each word. In the full transform there are at most $L^2N^2$ possible labels, allowing all selector frequencies on the union of the core supports. This proves the influence and entropy bounds without randomness assumptions on the choices beyond the bijections.

Let $P$ be the core part of $U$ and $Q$ its selector part. Call a pair $(U,j)$ eligible if $j$ is an untested core bit and $m/2\le|P|\le2m/3$. Put $B=N^{1/4}/16$ and
$$
        F_{U,j}=\sum_{A\subseteq U}\mathbb E_y
                      \min\{b_A^2,a_A^2/B\}\quad\in[0,1].          \tag{2}
$$
We prove $\mathbb E_f F_{U,j}\ge c/N$ for each eligible pair, with $c=2^{-15}$. Then a concentration argument will make a weakened estimate simultaneous.

## 3. Dealing with cancellation

Fix an eligible pair, all the choices of address sets and bijections, and $y$. For a particular $A$, average over the $2^{|Q|}$ selector assignments consistent with $y$ with the appropriate Walsh signs. For such an assignment $t$ let $k$ be the number of its address bits in $P$, and $D=2^k$. A contribution will be called good if all the following conditions hold.

* $j$ is data, $k\ge r/4$ and the core part of $A$ is a subset of the $k$ tested address bits.
* Among the $D$ words matching the untested address bits of $y$, one selects $j$.
* At least $D/16$ **other** matching words select untested data distinct from $j$.

In a good contribution the part in $b_A$ is a single independent sign times $\pm 2^{-|Q|}/D$. In $a_A$ there are at least $D/16$ independent such terms with the same magnitude and other signs. Indeed the previously tested data average to zero because no tested data bit occurs in $A$ for this contribution. The term using $j$ survives exactly in $b_A$, and untested data distinct from $j$ survive exactly in $a_A$. The Walsh factors and fixed input signs only change orientations.

Condition on the random signs from all other selector assignments at this cell. These may give arbitrary offsets in $a_A,b_A$. The good sign sums are independent of one another, using disjoint signs for $a_A,b_A$. If
$$
               \sigma^2=\sum_{\text{good }t} 2^{-2|Q|}/D_t^2
$$
then their variances are at least $B\sigma^2$ and exactly $\sigma^2$, respectively. For any shifted real sum $X$ of independent fair signs with fixed weights, $\mathbb E X^4\le3(\mathbb E X^2)^2$ by expansion, also with the shift. For positive second moment Cauchy–Schwarz gives $\Pr(X^2\ge\mathbb E X^2/2)\ge1/12$. Thus the expected minimum in (2) at this cell is at least $\sigma^2/288$. The zero-variance case needs no estimate. No assumption on the signs of the other contributions was used.

Summing $\sigma^2$ over labels counts $2^{|Q|}$ selector subsets and $D_t$ admissible core subsets for each contributing $t$. This leaves $2^{-|Q|}/D_t$ per assignment meeting the other conditions. Average over $y$ and the address choices. For each assignment, $j$ is data with probability at least $1/2$. Conditional on that event, $\mathbb E k=r|P|/(m-1)\ge r/2$, so $k\ge r/4$ with probability at least $1/3$ since $k\le r$. Conditional on the address set and untested input, the probability of a match to $j$ is $D/N$ over the independent bijection. Given the match, the other $D-1$ selected data are uniform without replacement among the other $N-1$ data. At least $m/3-1-r\ge N/4$ data are untested and distinct from $j$ for large $r$. The mean number of such matches is at least $(D-1)/4\ge D/8$. Since the count is at most $D$, it reaches $D/16$ with probability at least $1/16$. These estimates show
$$
          \mathbb E_f F_{U,j}\ge
              \frac{1}{288\cdot2\cdot3\cdot16\,N}\ge c/N .       \tag{3}
$$
In particular the loss from the probability $D/N$ is offset by the label sum and the conditional coefficient size. We have used no independence between different cells of (2).

## 4. One choice works at all eligible cuts

For this step an independent variable is the entire choice for **one** selector assignment. For a fixed eligible pair let $\mathcal G$ be the event $F_{U,j}\ge c/(2N)$. Equation (3) and $F_{U,j}\le1$ imply $\Pr(\mathcal G)\ge c/(2N)$. If two sets of choices differ in $h$ of their $L$ assignments, their functions differ by at most $2\sqrt{h/L}$ in uniform $L^2$. The same upper bound holds for the absolute difference of the square roots of (2). Indeed partial Walsh transformation is an isometry in the stated sum and expectation, $(a,b)\mapsto\min\{|b|,|a|/\sqrt B\}$ is 1-Lipschitz for $B\ge1$, and the norm is 1-Lipschitz.

Let $D_0$ be the Hamming distance to $\mathcal G$ on the $L$ independent choices. Changing one choice changes this distance by at most one. For completeness, reveal the choices one at a time. Each difference of the martingale of conditional means of $D_0$ has mean zero and absolute value at most one by coupling the remaining choices identically. Its conditional exponential moment at $u$ is at most $\cosh u\le e^{u^2/2}$ by convexity on $[-1,1]$ and the power series. Iteration and optimizing $u$ give each one-sided deviation bound $e^{-s^2/(2L)}$ at distance $s$. Since $\Pr(D_0=0)\ge c/(2N)$, we obtain $\mathbb E D_0\le\sqrt{2L\ln(2N/c)}$.

If $F_{U,j}<c/(8N)$, the square-root comparison forces $D_0\ge cL/(32N)$. For large $r$ its mean is at most half this amount. Therefore
$$
               \Pr(F_{U,j}<c/(8N))
                     \le \exp[-c^2 L/(8192 N^2)] .
$$
There are at most $(m+6r)2^{m+6r}$ pairs. With $L=N^6$ the union bound tends to zero. Fix one choice satisfying the lower bound for every eligible pair. This argument does not require checking a numerical instance of the full family.

## 5. From (2) to a tail of the local price

Every fixed order visits at least $N/8$ eligible core steps for large $r$. Their sum of $F_{U,j}$ is at least $c/64$. On $|a_A/b_A|<N^{1/16}$ the minimum in (2) is at most $16N^{-1/8}b_A^2$. Summed over all the steps these small ratios contribute at most $16N^{-1/8} I=o(1)$. The remaining terms are bounded above by $b_A^2$ and have $Z\ge(\ln N)/8$. Thus $\nu$ of the indicated tail is at least $c/128=2^{-22}$ eventually. This proves (1), including the order of the quantifiers.

In a policy depending on earlier reports, a cut might be used only for a selected part of its label set. Summing over **all** labels at a cut in §3 is essential. Thus no extension to all such policies is inferred.
