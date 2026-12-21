# How one outside deletion changes the cost of another

Supplement to [the deletion experiment](../shattering/SURVIVAL.md). All logs are natural. This derives a local sufficient condition for a uniform FEI estimate under a stated hypothesis. The condition fails on some signs. The exact formula has a cancellation term that can be essential.

## 1. The change on a square

Use the [outside deletion experiment](../shattering/SURVIVAL.md) starting from the label $s$ sampled from the Walsh law of $f$. Allow **any** rule choosing the next outside site from the current state and the known $s$, before drawing its input. The clock and density comparisons in that note were for a specific random rule. The terminal comparison
$$
           H\le 2(\ln2)\mathbb E(|S|-1)_+ +3\mathbb E C              \tag{1}
$$
still holds, with $C$ the sum of the actual chosen costs. Indeed condition on the past, $s$ and the chosen site in the last identity of SURVIVAL (1). The conditional expectation of the log increase of the squared coefficient is at most three times that site's cost, and the same terminal lattice bound applies. All schedules here finish after deleting every outside site.

For the current sign $g$ write $p_v=\widehat g(v)^2$, with $p_s>0$. For an outside site $i$ set
$\ell_i=\ln(1+p_{s+i}/p_s)$, $A=\sum_{i\notin s}\ell_i$. For distinct outside sites $i,j$ let
$$
 a=\widehat g(s),\quad b=\widehat g(s+i),\quad
 c=\widehat g(s+j),\quad d=\widehat g(s+i+j),\quad
 W=a^2+b^2+c^2+d^2 .
$$
Define laws on $y\in\{-1,1\}$,
$$
    P_j(y)=\frac{(a+yc)^2}{2(a^2+c^2)},\qquad
    Q_j(y)=\frac{(a+yc)^2+(b+yd)^2}{2W}.
$$
Here $Q_j$ also depends on $i$. The assigned value when deleting $j$ has law $P_j$. If a branch has $P_j=0$ omit it, even if $Q_j>0$. On every other branch the new $\ell_i$ is $\ln(W/(a^2+c^2))+\ln(Q_j/P_j)$. Hence
$$
 \begin{split}
 D_{ij}&=\mathbb E_j \ell_i^{\rm new}-\ell_i\\
       &=\ln\frac{a^2W}{(a^2+b^2)(a^2+c^2)}
                    -{\rm KL}(P_j\Vert Q_j),\\
 \mathbb E_j A^{\rm new}
       &= A-\ell_j+\sum_{i\notin s,\ i\ne j}D_{ij}.                \tag{2}
 \end{split}
$$
The logarithm before the divergence is positive exactly if $|ad|>|bc|$. Even then the full change can be negative. For instance $(a,b,c,d)=(1,1,1,-3)/4$ gives a single branch for $P_j$ and equal magnitudes after fixing, so the change is zero while the logarithm is $\ln3$. For $(2,2,2,-3)/16$ the logarithm is $\ln(21/16)$ while the actual change is $\ln(17/32)<0$. To realize either array on a sign take its inverse Walsh sum on the two sites. All four means lie in $[-1,1]$ and are multiples of $1/16$. For each two-site input choose signs with that mean on five more bits, using outside frequency zero. A trial array $(3,1,1,-1)/8$ fails to give a negative change. It gives $(\ln2)/5-\ln(10/9)>0$ by $2\cdot9^5>10^5$.

## 2. A sufficient hypothesis with adaptive order

Suppose for a fixed $\theta<1$ that at each positive label in each restriction with at least one outside site, **some** such site $j$ satisfies
$$
                     \sum_{i\notin s,\ i\ne j}D_{ij}\le\theta\ell_j.
                                                                    \tag{3}
$$
It suffices that this continue to hold along the chosen favorable branches having positive probability. Then
$$
                    H(f)\le\left(2\ln2+\frac3{1-\theta}\right)I(f). \tag{4}
$$
Choose one such site at each step. By (2) the expected decrease in $A$ is at least $(1-\theta)\ell_j$. Sum until $A=0$. At the start
$$
 \sum_s p_s A(f,s)\le
    \sum_{s:p_s>0}\sum_{i\notin s}p_{s+i}\le I(f),
$$
by $\ln(1+x)\le x$ and counting each upper endpoint at most once per occupied coordinate. This proves (4) by (1). Dimension zero and constants satisfy the same conclusion with zero costs. An easier sufficient condition at $\theta=0$ is one available $j$ with $|ad|\le |bc|$ on every such square. Requiring that in every direction would be stronger than needed.

More generally any rule gives the exact correction
$$
            \mathbb E C = \mathbb E A(f,S)
                        +\mathbb E\sum_{\rm steps}\sum_{i\ne j}D_{ij},
                                                                    \tag{5}
$$
where only still available outside sites occur. This is a signed finite sum.

## 3. Why absolute or positive changes fail

On $n$ sites let $f=(-1)^{\sum_{i<j}x_i x_j}$. Every restriction to $l$ sites is the same complete-graph quadratic sign up to a character and sign. Its adjacency map is $x\mapsto x+(\sum_i x_i)\mathbf 1$ over the binary field. At even $l$ this map is invertible, at odd $l$ its kernel is the line spanned by the all-ones vector. By [the affine-law proof](../shattering/CANCELLATION.md), the spectrum is uniform on the full frequency cube for even $l$, and on a parity class for odd $l$.

If $m=l-|s|$ sites remain outside, then
$$
       A=m(\ln2)\mathbf1_{\{l\ {\rm even}\}},\qquad
       \sum_{i\ne j}D_{ij}=
       \begin{cases}
        (m-1)\ln2 & l\ {\rm odd},\\
        -(m-1)\ln2 & l\ {\rm even}.
       \end{cases}
$$
These formulas hold on every reachable branch for every choice of $j$. Thus (3) fails at every odd $l$ with $m\ge2$ even allowing adaptive orders. For a fixed initial outside count $k=n-|s|$, the absolute changes of the second term of (5), summed over steps, total $\binom k2\ln2$. The positive terms sum to at least $(\binom k2-k)\ln2/2$, since the alternating difference of the two sums has magnitude at most $k\ln2$. Initially for $n\ge3$ the expected $k$ is $n/2$ (all single-site marginals are fair). Hence positive changes alone can cost order $n^2$ by Jensen although the entire $C$ is at most $n\ln2$ and $I=n/2$. The [earlier correction that removes fair pairs](../shattering/CUBIC.md) also has separate limitations. These examples give no disproof of FEI.

## 4. Exact rate for the same example

In the uniform-clock version of [SURVIVAL](../shattering/SURVIVAL.md) let $q=e^{-t}$. For $n\ge3$ put $\lambda=0$ at even $n$ and $\lambda=(-1)^{n(n+1)/2}$ at odd $n$. The rate and the total charge are
$$
   \frac{d}{dt}\mathbb E C_t
       =\frac{n q\ln2}{4}\left[1+(-1)^n
                            (q^{n-1}-\lambda(1-q)^{n-1})\right],
   \qquad
    \mathbb E C_\infty=\frac{\ln2}{4}
                          [n+(-1)^n(1-\lambda)] .
$$
For odd $n$ the all-ones translation of the input multiplies the sign by $(-1)^{\binom n2}$, so $(-1)^k=\lambda$ for the initial outside count. Thus in both cases $\mathbb E z^k=((1+z)/2)^n+\lambda((1-z)/2)^n$. Conditional on $k$, $m$ has binomial law with parameters $k,q$, and $l=n-k+m$. The rate is the expectation of $A$, hence it uses $\mathbb E[m(-1)^{k-m}\mid k]=kq(2q-1)^{k-1}$ with zero value for $k=0$. Differentiate the generating polynomial, giving the displayed rate. Integrate with $dt=-dq/q$ for the second formula. At odd $n$ the initial derivative is zero while the rate later is positive. In particular the rate need not decrease with time. The finite terminal cost on this example is consistent with FEI.

The [direct checker](check.py) with [saved output](checks.txt) follows the two directions by fixing the indicated inputs, checks (2) and favorable adaptive steps, and compares complete-graph branches. The favorable-site decisions at $\theta=0$ use exact powers. For fixed $j$ the denominator $2(a^2+c^2)$ is common to all input-branch probabilities. Use raw integer Walsh numerators for $a,b,c,d$. Exponentiating this denominator times the sum of changes gives the product over $i$ and $y$ of $[(t+h)a^2/(t(a^2+b^2))]^t$ with $t=(a+yc)^2$, $h=(b+yd)^2$, skipping $t=0$. Test whether that rational product is at most one. Recursion checks that a favorable choice is possible for each initial positive label and that every positive child of such a choice can continue. The program uses exact transition probabilities, with numerical logs for the entropy comparisons. The proof of the infinite family uses the adjacency argument.

Run the additional check from this directory with the checkpoint folders present.

~~~sh
python3 -B -W error check.py
~~~

## 5. Finite scope and replay

Of the 278 signs on zero through three bits, 174 pass the recursive test for $\theta=0$ starting from every positive label. This includes constants. The remaining 104 fail that specific sufficient condition. Their failure has no implication that the entropy bound itself fails. The checker also covers the complete graph signs through five sites and 100 exact comparisons of the rate formula after division by $\ln2$. Its adaptive branch test uses the available-site condition in §2, with positive-probability descendants only.
