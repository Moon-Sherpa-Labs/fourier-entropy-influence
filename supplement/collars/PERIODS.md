# A dimension-free result for periodic edge weights with separated Walsh labels

We solve [the full matrix test (3)](MATRIX.md) under an additional hypothesis on the edge prices. Work over the binary vector space. Suppose all $y_e$ are invariant under translating the edges by each $h$ in a subspace $U$. Write $W=U^\perp$ for its annihilator in Walsh labels. For $a\ge 8$ assume
$$
                \sum_{w\in W\setminus\{0\}} e^{-a|w|/2}\le e^{-16}.       \tag{1}
$$
Then for $k=16+a$ there exists a strictly positive probability $\pi$ with
$$
                   \boxed{\quad
           \sum_s \ln(1/\pi_s)P_s\preceq B_k(y).\quad}             \tag{2}
$$
The input diagonal may be arbitrarily uneven, and the individual weights have no upper cap. When $W$ has dimension $r>0$ and minimum nonzero weight $\Delta$, it suffices to take $a=\max(8,2(r\ln2+16)/\Delta)$. In particular this gives a constant when $r/\Delta$ is bounded even if $r$ tends to infinity. For $W=0$ take $a=8$. The condition uses only the weight enumerator, so minimum distance need not be used.

## 1. The price construction

Commutation with the translations implies block diagonality of $B_k$ on Walsh cosets $C=s+W$. Indeed distinct cosets have different eigencharacters on $U$. Use $\lambda,t$ from [GROUND](GROUND.md). On the zero coset give label $s$ the price
$$
       b_s=\lambda/16+(t-10)_+\mathbf1_{s\ne0}+a|s| .
$$
This obeys the required order there by GROUND (1) since $B_k=B_{16}+a\mathcal N$. Its total exponential weight is at most
$$
 \begin{split}
 \sum_{s\in W} e^{-b_s}
 &\le e^{-\lambda/16}\big(1+ e^{10}\lambda e^{-16}\big)
     \le 1-\lambda/32+ e^{-6}\lambda
     \le 1-\lambda/40 .
 \end{split}
$$
Here $e^{-(t-10)_+}\le e^{10}\lambda$, $e^{-x}\le1-x/2$ for $0\le x\le1$, and $e^{-6}<1/160$.

For each other coset let $m_C$ be the smallest eigenvalue of $B_{10}$ restricted to it and take
$$
                        b_s=m_C+a|s|,\qquad s\in C .
$$
These satisfy the order since the remaining difference is positive. The trace bound of MATRIX (4) gives
$$
               \sum_{C\ne W}e^{-m_C}\le\lambda .
$$
Indeed if the capped ground value is one this is immediate. Otherwise the ground value of $B_{10}$ must occur in $W$, since on every other coset $B_{10}\succeq9\mathcal N\succeq9\,{\rm Id}$. This leaves trace at most $1-e^{-\lambda}\le\lambda$ on all other cosets together. Use a minimum-weight label $s_C$ in each such coset. Then
$$
 \sum_{s\in C} e^{-a|s|}\le e^{-a}+\sum_{w\in W\setminus\{0\}}e^{-a|w|/2}
                        <1/40 ,
$$
since $s\ne s_C$ gives $|s+s_C|\le2|s|$. Hence all prices together have $\sum e^{-b_s}\le1$. Normalizing those weights can only decrease the log prices, which proves (2). The constant label has no $a|s|$ budget. Ignoring its normalization would leave an unjustified additive charge even on arbitrarily small energies.

## 2. A test on signs or real fields without prices

For an arbitrary unit field in [LOCAL](LOCAL.md), take $m_e$ and $q_e$ of MATRIX. Group the edges into orbits $O$ under the translations in $U$ and put
$$
 m_O=\sum_{e\in O}m_e,\quad q_O=\sum_{e\in O}q_e,\qquad
 L_U=\sum_{O:q_O>0} q_O\ln(m_O/q_O).
$$
Taking the infimum of the right side of (2) against the field's Gram matrix with one weight per orbit gives
$$
                   H_Z\le L_U+(16+a) I .                           \tag{3}
$$
An orbit with $q_O=0$ contributes zero, including when $m_O=0$. In particular $L_U\ge L$ by concavity in the two masses. For signs $q_O/m_O$ is the fraction of changing edges in that orbit. Equivalently, pick an oriented changing edge uniformly. Its expected log reciprocal fraction is $L_U/I$ for $I>0$. Each undirected edge has two orientations, which cancels in this expected ratio.

Thus the upper bound is dimension free when (1) holds with fixed $a$ and the expected log reciprocal fraction is bounded. One may choose $U$ for the particular field. Exact periodicity of the changing set is unnecessary. For example, a sufficient condition is that every orbit containing a change has a changing fraction at least $\delta>0$. Then $H(f)\le(16+a+\ln(1/\delta))I(f)$. With exact periodicity of the changes $L_U=0$, though in that special sign case the support also has a simpler description. For every $h\in U$, $f(x+h)f(x)$ is constant along all edges by periodicity, so $f$ itself has spectrum on just one coset.

A family with growing $r$ in (1) exists even with linear minimum distance. For any large $n$ choose $r=\lfloor n/16\rfloor$ random independent uniform binary rows (independent as draws). Each prescribed nonzero combination is uniform, so the chance that some such combination has weight below $n/4$ is at most $2^r e^{-n/8}<1$ by the fair-bit tail bound. Some draw therefore spans dimension $r$ and has $\Delta\ge n/4$. For such a code $W$, one can use any periodic weights indexed by the cosets of its annihilator $U$, including arbitrarily large ratios between the largest and smallest positive weights.

## 3. Failure of the criterion as a general selection rule

There is no fixed $a$ and fixed finite upper bound for $L_U/I$ working together for all signs. For a sign negative only at the origin, every direction has exactly one changing undirected edge. An orbit of $i$ edges has size $|U|$ or $|U|/2$ according as the unit direction is absent from or belongs to $U$. Thus $L_U/I\ge(\dim U-1)\ln2$. If $b=\dim U$ stays bounded, at least $n/2^b$ of the coordinate columns of any row basis of $U$ are equal. Every pair among these yields a distinct weight-two word in $W$. The left side of (1) is then at least $\binom{\lceil n/2^b\rceil}{2}e^{-a}$ for fixed $a$, which diverges. Neither a changing-edge orbit selection nor (3) by itself gives a universal constant.

This last family already has bounded actual entropy ratios. It is an obstruction to this choice of local predictor. An upper bound for all the matrices of MATRIX (3) is still missing.

## 4. A shorter and sharper bound just for signs

For signs the following more flexible inequality does not require a matrix certificate. For **any** $U$ and $b\ge0$, put
$$
 R_b=\max\left(1,\max_{D\ {\rm coset\ of}\ W}
                  \sum_{s\in D\setminus\{0\}}e^{-b|s|}\right),\qquad
 v=\Pr(S\ne0).
$$
Using the orbit masses above, define $A_U=\sum_{O:m_O>0}m_O h(q_O/m_O)$. Then
$$
  \boxed{\quad H_Z\le A_U+bI+h(v)+v\ln R_b .\quad}                \tag{4}
$$
In fact (4) itself holds for all fields. Average the Gram matrix over translations by $U$. This preserves $p$ and makes the matrix block diagonal on cosets. Its eigenvalue entropy is at least $H(S+W)$ by the entropy chain rule on its eigenvalues partitioned into blocks. By MATRIX (5) this entropy is at most $A_U$, since averaging is uniform on each orbit and the edge cost is homogeneous. To encode $S$ given its coset, first report whether it is nonzero, at expected cost at most $h(v)$. On the nonempty branch compare with the conditional probability proportional to $e^{-b|s|}$ in that coset, giving the last two contributions $bI+v\ln R_b$. Zero-probability branches require no comparison.

For signs $h(v)\le 2(\ln2)I$. Here is an elementary check. Let $p\le1/2$ be the smaller sign probability. Then $v=4p(1-p)$. At $p=0$ the assertion is immediate. The bound $h(v)\le4p\ln(1/p)$ follows for $0<p\le1/4$ from $h(v)\le v\ln(e/v)$ and $4(1-p)\ge3>e$. For $1/4\le p\le1/2$, concavity gives $4p\ln(1/p)\ge\ln2$. The edge inequality $I\ge2p\log_2(1/p)$ follows by applying the entropy tensorization in LOCAL (3) **before** its one-bit quadratic estimate to the indicator of the smaller sign class. On a changing pair its local entropy is $(\ln2)/2$, on every other pair it is zero. Thus $p\ln(1/p)\le I(\ln2)/2$.

In particular under (1) we have $R_a=1$ by the same coset estimate, and
$$
                  H(f)\le A_U+(a+2\ln2) I(f) .
$$
This improves (3) for signs since $A_U\le L_U+I$. In contrast, the one-bit example of LOCAL shows that $h(v)/I$ can diverge for real inputs. It was important in the matrix proof to pay for the zero label while retaining the coefficient one on $L_U$. The failure of the joint conditions from §3 also applies to this sign estimate with bounded $R_b$, since the many weight-two labels lie together in the zero coset.
