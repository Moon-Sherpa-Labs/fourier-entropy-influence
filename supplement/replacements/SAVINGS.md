# Exact evaluations of the covering cost and where it overcharges

Use $J$ and the admissible members $B$ of [COVER](COVER.md). All logarithms are natural.

## A bit, including both boundaries

For a bit of probability $u$ and binary entropy $h(u)$,
$$
 J_1(u)=
 \begin{cases}
 h(u)-u\ln4&0\le u\le1/5,\\
 \ln(5/4)&1/5\le u\le4/5,\\
 h(u)-(1-u)\ln4&4/5\le u\le1 .
 \end{cases}
$$
The three generators of (1) are $(1,0),(0,1),(4/5,4/5)$. At the low end use $r=(1-u,4u)$ and $v=(1,1/4)$, at the high end exchange the bit values. In the middle take $r=(4/5,4/5)$ and $v=(5/4)(1-u,u)$. These primal and dual choices agree. Products follow by (5). In particular for any product law with all probabilities at most $1/5$, $J=H-I_p\ln4$. Such laws need not be sign spectra. In fact for any law with $p_s4^{|s|}$ decreasing under inclusion, take $r_s=p_s4^{|s|}$. Its positive superlevel sets are downward closed and $\sum_s4^{-|s|}r_s=1$. Decomposing by those sets shows $r\in\mathcal R_n$, so the same equality holds.

## A sign exceptional at one input

Let $f_r$ be $1$ except at the all-positive input of an $r$-cube, where it is $-1$. Take $r\ge3$, $p=2^{-r}$ and $\nu=4p(1-p)$. Its Fourier law $P$ has mass $1-\nu$ at zero and equal masses $4p^2$ elsewhere. Then
$$
 H=h(\nu)+\nu\ln(2^r-1),\quad I=2rp,\qquad
 J(P)=h(\nu)+\nu\ln\big((5/4)^r-1\big).                         \tag{1}
$$
Put $b=(5/4)^r$. A primal point has entry $1-\nu$ at zero and $\nu/(b-1)$ elsewhere. This is a mixture of the full member and the empty-label singleton, since $1-\nu\ge1/b$ for $r\ge3$. A dual point has entry 1 at zero and $v=(b-1)/(2^r-1)$ elsewhere.

To check it, in any nonempty downward family on $l$ coordinates the proportion of each level retained is nonincreasing with its size. This follows by exposing an initial segment of a uniform permutation. Its average of $4^{-|s|}$ is therefore at least $(5/8)^l$, by the nonnegative covariance of two decreasing functions of the binomial size. The covariance follows by taking half the expectation of the product of their differences on two independent sizes. The same argument holds after excluding the empty set when the remaining family is nonempty, using the size conditioned positive. Thus for $A=\varnothing$ the nonempty part of a member has average at least $v$. For fixed nonempty $A$ the average on the residual sets is at least $(5/8)^{r-|A|}\ge(5/8)^r\ge v$. This proves dual feasibility and gives (1). In particular
$$
        H/I\to4\ln2,\quad J(P)/I\to 2\ln(5/2),\quad
       (J(P)-H+I\ln4)/I\to2\ln(5/4).
$$
The [pair construction](PAIRS.md) eliminates the entire last gap in the limit for the actual approximation cost.

## Exact integer tables can do better

On four separate bits take $F=((x+y)z+(x-y)w)/2$. Exactly one branch is active and all four occupied Fourier labels have size 2, of mass $1/4$ each. Every product is already an integer table of degree exactly its influence and norm one. Its limiting log norm per copy in COVER (7) is zero. Yet $J>0$ for every nonsingleton law. Indeed equality to zero would require $r_s=1$ simultaneously on the support. Only the singleton $\{s\}$ has that value at $s$ among generating vectors. More quantitatively $v_s=1/4$ on the support would give only zero here, whereas the constant $v_s=(5/8)^4$ is even smaller. Use instead $v_s=1/2$ on the four occupied labels and zero elsewhere. For $A=\varnothing$ and $b'>0$ of those labels present, the residual family has the empty set, at least two singletons, and the $b'$ pairs. For $b'\le3$ this costs at least $3/2$. For $b'=4$ all four singletons are required and the cost is at least 2. For nonempty $A$ at most two such labels occur, which cost at least one. Hence $J\ge\ln2$ on this example.

## Two failed shortcuts

The sum of separate cover weights can double-count cheap corrections. On two sites take the three labels $0,\{1\},\{1,2\}$. A descending correction can first use anchor $\{1\}$ for $\{1,2\}$ and then the empty anchor for $\{1\}$. Its squared mesh sizes sum to $1+1/4+1/4=3/2$. The vector with entries $1,1/4,0,3/10$ in bit-mask order obeys every member constraint (3) yet has sum $31/20$ on this path. Thus even a fractional cover by those members costs more than the indicated adaptive correction. Equation (6) concerns the cover as defined.

Also a product of suitable one-bit budgets chosen conditionally on all other bits need not dominate a feasible joint dual point. Suppose each edge has assigned factors at its endpoints in $[0,1]$ with sum at most $5/4$, and the product of incident factors dominates that same vector. The entry at zero forces both its factors to be one. The entry at $\{1\}$ then forces the factor on its edge to $\{1,2\}$ to be one. At $\{1,2\}$ the total product is at most $1/4<3/10$, a contradiction. Thus the proposed pointwise factorization fails even in dimension two. No entropy conclusion requiring that factorization is used.
