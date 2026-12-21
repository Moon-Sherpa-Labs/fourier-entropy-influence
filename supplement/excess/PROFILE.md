# The exact supremum in the sparse one-band problem

We characterize the quantity $W(v)$ in [INVERSE](../symmetry/INVERSE.md) in terms of a bounded-support-ratio optimization over **finite ternary tables**. This sharpens that note's comparison for the symmetric spectral problem. The resulting constant can still be infinite. No uniform bound on it is proved here.

## 1. Statement

Let $N=2^d+1$, $L=\ln N$, $a=3/\ln2$ and $G$ be the sharply triple-transitive projective group of [SELECTOR](../symmetry/SELECTOR.md). Use the class in [FLOW §5](../symmetry/FLOW.md) with the following specifications. The real functions $b_N$ are odd under global input negation, $G$-invariant, have norm one in $L^2$, and tend in distribution to the difference of two independent Poisson variables of mean $1/2$. For a fixed finite size constant, every nonzero Fourier label is contained in a group image of a single ordered template of size at most that constant times $L$. For distinct group elements the two images intersect in at most 13 places. On the entire Fourier support require
$$
       |S|/L\longrightarrow v,\qquad
       -\ln|\widehat b_N(S)|/L\longrightarrow w
$$
uniformly. The supremum of the real numbers $w$ so obtained is $W(v)$, allowing any finite size constant depending on the sequence. There is no extra assumption on the residual of a flow.

For $v>a/2$ put $u=2v-a$ and $s=a/u$. Use $\mathcal K(s)$ and $\mathcal K$ of [TERNARY](TERNARY.md) in **bits**, with $b$ also in bits. Then
$$
 \boxed{\displaystyle
 W(v)=3+\frac{\ln2}{2}\,u\,\mathcal K(a/u).}                        \tag{1}
$$
In particular for $a/2<v\le4a/7$ one has
$$
              W(v)=3+(\ln2)(v-a/2)\mathcal K .                     \tag{2}
$$
Thus if FEI has a finite constant this profile is exactly affine on an interval immediately to the right of its endpoint $W(a/2)=3$. If FEI fails then $W(v)=+\infty$ for every $v>a/2$, even though $W(a/2)=3$. Equation (1) is an identity of suprema with separate sequences for different finite seeds. It does not assert attainment.

## 2. From a sequence to one table

[INVERSE §§1–2](../symmetry/INVERSE.md) decomposes $b_N$ into translates of a single odd local term $U$, of squared norm $1/|G|$, and rounds it to a ternary $Z$ with $|G|\|U-Z\|_2^2=o(1)$. Those steps use the convergence in distribution and bounded overlaps. In particular $\mu=\|Z\|_2^2=(1+o(1))/|G|$ and $b=(a+o(1))L$ because $\ln|G|=3L+o(1)$. No new independence of the translates is assumed.

The spectral laws of $U$ and $Z$, each normalized to mass one, have total variation distance $\delta=o(1)$ by Parseval and Cauchy–Schwarz after normalizing the two vectors. Their entropies differ by $o(L)$ in bits. Indeed on $r=O(L)$ bits couple the two laws by pairing their common mass first. The mismatch event costs at most one bit of entropy and the conditional cost on mismatch is at most $r$, so either conditional entropy is at most $1+\delta r$. Their mean degrees differ by at most $\delta r$. Uniformly on the spectrum of $U$, normalized probabilities have negative natural log $(2w-3+o(1))L$. Hence
$$
 \frac{m(Z)}L\to 2v,\qquad
 \frac{D(Z)}L\to u,\qquad
 \frac{B(Z)}L\to\frac{2w-6}{\ln2}.
$$
This also proves $v\ge a/2$ and $w\ge3$. At $v=a/2$, (1) of TERNARY gives $B=o(L)$ by $D=o(L)$ and $r=O(L)$, recovering the endpoint. For $u>0$ the table eventually has $D>0$ and $b/D\to s$. If $\mathcal K$ is finite, continuity of $\mathcal K(s)$ at $s>0$ proves the required upper bound. Otherwise the upper bound is vacuous by TERNARY.

For a fixed template cap $r\le c_0 L$ the same proof gives
$$
     w-3\le \frac{\ln2}{2}\,u
              \left(3+\tfrac12\log_2(c_0/u)\right).
$$
Here $u\le2c_0$ follows from $m\le2r$. This estimate still depends on $c_0$.

## 3. Realizing every strictly feasible seed

Fix a nonzero ternary table $Z$ on $n$ bits with parameters $\mu,b,m,h,D,B$ as in TERNARY and $D>0$, $b/D<s$. Let
$$
 M=2|G|,\quad j=\lfloor uL/D\rfloor,\quad
 k=\lfloor\log_2 M-jb\rfloor,\quad \ell=\lceil\sqrt L\rceil,\quad
 p_*=\frac{2^{k+jb}}{M}\in(1/2,1] .
$$
Then $k/L\to a-ub/D>0$, so $k\ge1$ eventually. On $\ell$ fresh bits take an event $E$ of probability $p=2^{-\ell}\lfloor 2^\ell p_*\rfloor$. Its precise shape is immaterial. This extra event corrects the noninteger total codimension. On one ordered template take the function
$$
 U_+(x)=\mathbf1_{\{\text{first }k\text{ bits all }+1\}}\,
              \mathbf1_E\, y\prod_{t=1}^j Z(x_t)
$$
on disjoint coordinates, with one extra fair sign $y$ and $j$ blocks of $n$ bits. It is ternary, has equally likely opposite signs conditional on being nonzero, and has squared norm $\rho=2^{-k}p\mu^j$ with $M\rho=p/p_*\to1$. The template length $r=k+\ell+1+jn$ is $O(L)$ with constant depending on the seed. Use [SELECTOR §2](../symmetry/SELECTOR.md) for the overlap condition, valid because $r^8/N\to0$.

Place $U_+$ and $U_-(x)=-U_+(-x)$ at each group image of the template and sum the $M$ resulting terms to obtain $F$. The two orientations of a single image are mutually exclusive by the first word. Reindexing gives oddness and invariance. We verify the marked count limit as the extra support requirements differ from those in FLOW. For any fixed list of $p_0$ signs, the joint factorial moment of their counts sums over distinct oriented indices. The fraction of all tuples with a collision or intersecting templates is $O_{p_0}(1/|G|+r^2/N)$ by transitivity and a union bound. Terms with opposite orientations of the same image vanish. For distinct images, the probability of all specified marks is at most
$$
                 2^{13\binom{p_0}{2}}(\rho/2)^{p_0}.
$$
Indeed expose their templates successively. Prescribing $h$ fair bits can increase the event probability by at most $2^h$, and the total number of reused bits is at most $13\binom{p_0}{2}$. For disjoint templates the probability is exactly $(\rho/2)^{p_0}$. Thus every fixed factorial moment tends to $2^{-p_0}$. The argument in [FLOW §1](../symmetry/FLOW.md) identifies the limiting independent Poisson counts and gives $\|F\|_2^2\to1$ using the first two moment orders.

## 4. Keeping a narrow spectral range

Take the product spectral law from $U_+$ normalized by $\rho$. The word label is uniform and has either parity with probability $1/2$. The event label has size at most $\ell$ and every nonzero event coefficient has magnitude at least $2^{-\ell}$. The sign $y$ has one deterministic label. In the $j$ blocks the normalized spectral labels are independent with means $m/2$ for degree and $h$ for surprise in bits, with finite variances. Retain labels for which the word degree and each of the two block totals differ from their means by at most $L^{2/3}$, and whose total degree is odd. By Chebyshev and the independent word parity the retained probability is $1/2+o(1)$. The cut on word degree costs $o(1)$ even though it need not be independent of word parity.

Every retained label has
$$
 |S|=k/2+jm/2+o(L)=vL+o(L),
 \quad -\ln|\widehat U_+(S)|
       =(\ln2)[k+j(b+h)/2]+o(L)
       =\left[3+\frac{\ln2}2 u B/D\right]L+o(L)
$$
uniformly. For large $N$ all these degrees exceed 13, so no other image contributes to the same label. The two orientations at that image double every odd coefficient and cancel every even one. The sum of the retained pieces is therefore an orthogonal projection $P$ of $F$, with squared norm $4|G|\rho(1/2+o(1))\to1$. It is odd and invariant. Since $\|F-P\|_2=o(1)$, $b_N=P/\|P\|_2$ has the required limiting distribution and uniform exponents. Doubling and normalization change the log magnitude by only $O(1)$.

Finally any seed at equality $b/D=s>0$ can be approximated in ratio by taking many independent copies and multiplying by a single extra independent parity bit. This adds 2 to $D$ and zero to $b,B$, giving strict feasibility. Each approximating seed is fixed before sending $N$ to infinity. Thus the supremum over strictly feasible seeds is $\mathcal K(s)$, proving (1). Since $a/u\ge7$ exactly on the interval in (2), that formula follows from TERNARY. This exact reduction still requires a dimension-free estimate for the ternary ratio. No such estimate is used or obtained.
