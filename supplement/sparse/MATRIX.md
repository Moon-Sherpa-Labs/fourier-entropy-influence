# Large adjacent-label entropy despite exact single-coordinate commutations

This is a counterexample to a matrix relaxation only. It uses nats and $L=\ln 2$. In [the earlier construction](../smoothing/MATRIX.md) each block made a single flip. Here each block may skip its flip. This matters for the probabilities across adjacent labels. It also makes short tests involving the extra coordinates exact and permits a quantitative estimate of the remaining defects.

## 1. Setup and conclusions

For a binary group of dimension $n$, $N=2^n$, consider a real symmetric orthogonal matrix $U$ with $U_{xy}^2=p_{x+y}$ for a common probability vector $p$. Let $Z_h$ be diagonal with entries $(-1)^{h\cdot x}$ and put
$$
 E(h)=N^{-1}\|[U,Z_h U Z_h]\|_F^2,\qquad
       \nu(h)=\Pr_{S\sim p}(h\cdot S=1).
$$
Write $[A,B]=AB-BA$. A sign gives $U_{xy}=\widehat f(x+y)$ and all $E(h)=0$ by simultaneous Walsh diagonalization. For any such matrix, $E(h)=0$ implies the singular values of $(U-Z_hUZ_h)/2$ are zero or one, with rank $N\nu(h)$ by summing the squared entries. Use $H=H(S), I=\mathbb E|S|$ and
$D=H-\sum_i H(S_i\mid S_{-i})$.

**Theorem.** There is a sequence of dyadic matrices as above with $I>0$ satisfying the simultaneous estimates below.
$$
 \begin{split}
 &E(e_i)=0\quad\text{for all }i,\qquad
      \sum_{i<j}E(e_i+e_j)=o(I),\\
 &\max_{1\le |h|\le m,\,\nu(h)>0}\frac{E(h)}{\nu(h)}\to0
                        \quad\text{for some }m\to\infty,\\
 &I\to0,\quad D/I\to0,\qquad
       H/I\to\infty,\qquad
       \sum_i H(S_i\mid S_{-i})/I\to\infty .
 \end{split}                                                       \tag{1}
$$
By [the adjacent comparison](../neighbors/TAIL.md), converted to nats, this implies divergence even for the mean positive logarithm of the ratio of neighboring amplitudes, under marking with weights $p_s/I$ for each $i\in s$. The laws cannot be realized by Boolean signs for all sufficiently large parameters. We prove this separately from the failure of exact pair commutations. In particular (1) disproves none of the Boolean estimates being sought.

## 2. Mutually unbiased real bases and a control projection

Take $k=2s$ even, $r=2^k$, $m=\lfloor k^{1/3}\rfloor$ and $k$ sufficiently large. We need $m+2$ real orthonormal bases $V_0,\dots,V_{m+1}$ on an address space of dimension $r$ such that every cross inner product between different bases has magnitude $r^{-1/2}$. Here $V_j$ is the matrix of basis columns $v_{j,z}$. For an elementary construction, the roots of $X^{2^s}-X$ in its splitting field form a field of $2^s$ elements by closure under addition, multiplication and inverses, with distinct roots by its derivative. Use binary coordinates and choose $m+2\le 2^s$ distinct field multipliers. For the linear map $M$ of multiplication by one of them take the columns
$$
     r^{-1/2}(-1)^{u\cdot M v+z\cdot(u,v)},\qquad u,v\in\mathbb F_2^s,
                  \quad z\in\mathbb F_2^{2s}.
$$
They are signed Walsh columns and are orthonormal. For different multipliers the sum of the maps is invertible, so summing in $u$ first in a cross product leaves just one value of $v$, giving the required magnitude. All entries are dyadic.

Add $m$ abstract coin bits to the address. Use
$$
        \ell=\lceil 3m\log_2 k\rceil,\qquad b=k+m+\ell,\qquad
        \delta=2^{-\ell}
$$
and $b$ physical auxiliary bits. Choose an $\ell$-dimensional subspace $V$ of the physical bits whose orthogonal complement has no nonzero word of weight at most $m$. Indeed choose $\ell$ independent random uniform rows (before imposing linear independence). A fixed nonzero word is orthogonal to all with probability $2^{-\ell}$. The union bound $m b^m 2^{-\ell}$ tends to zero since $b\le2k$ eventually. Extend the resulting span to dimension $\ell$ if needed. In particular every physical bit is fair on each coset of $V$.

Embed the $k+m$ abstract bits by an isometry $J$ sending their basis vectors to the normalized indicators of distinct cosets of $V$, using every coset. Tensor by the identity on all remaining registers. Put $P=JJ^\top$. For any short twist with a nonzero physical auxiliary part the image of $J$ is orthogonal to its twist because each corresponding sign sum on a coset vanishes.

## 3. A skip or a single flip

Add $m$ disjoint blocks of $r$ binary data sites. On the abstract address, coin and data space, let $C_j$ act as follows. If coin $j$ is zero, use the identity. Otherwise, in address basis $V_j$, flip just the data bit $(j,z)$ indexed by the basis coordinate $z$. This is a sum of orthogonal projections tensored with permutations, so is orthogonal. The coins themselves remain unchanged. With $B$ the normalized Walsh matrix of the $m$ coins define
$$
           W=(B\otimes V_{m+1}^{\top})\,C_m\cdots C_1\,
                                      (B\otimes V_0),
$$
using the identity on data for the outer factors. We take the order coin then address here. Add one more physical control bit and use
$$
              L_0=\begin{pmatrix}0&W\\ W^\top&0\end{pmatrix},
       \qquad U=(\mathrm{Id}-P)+J L_0 J^\top .
$$
This is a real symmetric involution, and $n=b+1+mr$. The two appearances of $B$ contribute an overall factor $2^{-m}$ to each fixed coin history, so dyadic entries result even when $m$ is odd. The two appearances of $J$ give the factor $\delta$.

For given endpoints a nonzero entry of $W$ requires at most one flipped data bit in each block. The set of flipped blocks determines the entire intermediate coin string. If there are $d$ flips, the address term is a product of $d+1$ cross inner products between successive visited bases, including the two endpoint bases. Skipped stages contribute identities. Thus the magnitude is precisely $2^{-m}r^{-(d+1)/2}$, independent of the endpoint coins and addresses and valid also in reverse. This includes skipping every block.

It follows directly that the squared entries of $U$ depend only on displacement. The control bit distinguishes the two summands. The common law is as follows.

* With probability $1-\delta$ the control is zero and the data are zero. The auxiliary word is zero with conditional probability $1-\delta$ and uniform on $V\setminus\{0\}$ otherwise. Indeed the diagonal amplitude is $1-\delta$ and each other nonzero amplitude in the physical coset is $-\delta$.
* With probability $\delta$ the control is one. Conditional on this branch the $b$ auxiliary bits are independent fair bits independent of all data, and the $m$ data blocks are independent. Each is empty with probability $1/2$ and has any specified singleton with probability $1/(2r)$. Indeed the joint probability at the displacement with $d$ flips is $\delta^2 2^{-2m}r^{-(d+1)}=\delta\,2^{-b}2^{-m}r^{-d}$.

## 4. Entropy, conditional entropy and Boolean exclusion

Each auxiliary bit has marginal $\delta/2$ from each branch before conditioning, using fairness on $V$. The control contributes $\delta$ and each data block contributes $\delta/2$. Hence
$$
  I=\delta(b+1+m/2),\quad
  H=h(\delta)+(1-\delta)[h(\delta)+\delta\ln(2^\ell-1)]
                  +\delta [b L +m(L+\tfrac12\ln r)] .             \tag{2}
$$
Here $h$ is binary entropy in nats. The control is observed when conditioning any other bit on the rest. The conditional entropies therefore include $\delta bL$ on the auxiliary sites from the active branch. For each data block they include
$\delta(r+1)h(1/(r+1))/2\ge\delta(\ln r)/2$, since a given data bit is uncertain only when all the others in its block are zero. Consequently
$$
       0\le D\le 2h(\delta)+\delta(\ell+m)L.
$$
Nonnegativity follows from the entropy chain rule. As $\ell,m=o(k)$, $D/I\to0$, while $H/I\ge m k L/[2(b+1+m/2)]\to\infty$ and $I\to0$.

Every possible label has degree at most $b+1+m$. For a sign of degree $d_0$, each Walsh coefficient is a multiple of $2^{-d_0}$. Indeed its multilinear representation on zero-one bits has integer coefficients by inclusion-exclusion, no terms above $d_0$, and the affine substitution of a zero-one variable by $(1-x)/2$ proves the assertion. Here an active atom with all data blocks occupied has magnitude $2^{-\ell-m-k(m+1)/2}$, strictly between zero and $2^{-(b+1+m)}$ for sufficiently large $k$. This rules out **any** choice of coefficient signs. The entropy excess can also be detected by the block argument in [BLOCKS](BLOCKS.md).

## 5. Commutator estimates

For a twist with nonzero auxiliary part and total weight at most $m$, the orthogonality in §2 shows $E(h)=0$. Indeed $U-\mathrm{Id}$ and its conjugate are supported on orthogonal subspaces. With no auxiliary part restrict to the active subspace, contributing a factor $\delta$ to normalized squared norms. A twist of the control only changes the sign of the off-diagonal blocks there, leaving the squared commutator unchanged. It remains to consider data twists.

In the data Walsh basis $W$ has orthogonal blocks $W(x)$ indexed by the data frequency $x$. A data twist $h$ exchanges $x$ and $x+h$. In the two control sectors the commutator therefore has squared normalized norm, after removing $\delta$, equal to
$$
 \mathbb E_x\frac1{2^m r}
        \|W(x)^\top W(x+h)-W(x+h)^\top W(x)\|_F^2 .              \tag{3}
$$
The other sector has the same norm by multiplication by orthogonal matrices on the left and right. The endpoint matrices cancel or conjugate out of this expression. Average now over the fixed intermediate coin string $c$. Write $B_j(x_j)$ for the stage orthogonal matrix in that coin sector, the identity if the coin is zero and otherwise $V_j\operatorname{diag}((-1)^{x_{j,z}})V_j^\top$. Replacing $x_j$ by $x_j+h_j$ multiplies it by a commuting reflection $I-2Q_j$. Its projection $Q_j$ is zero on a skipped block and otherwise projects onto the $d_j=|h_j|$ indicated columns.

Let $R_j$ be $Q_j$ conjugated back by the product $B_{j-1}\cdots B_1$. In the coin sector (3) compares the product of $I-2R_j$ in descending order with the reverse product, by inserting adjacent factors $B_j B_j^\top=\mathrm{Id}$. If the probe hits only one data block the product is symmetric. This proves every single-coordinate condition exactly.

For $i<j$,
$$
 \mathbb E_{x,c}\operatorname{tr}(R_iR_j)=\frac{d_i d_j}{4r}.
$$
Both coins must be active. In the trace the stage $B_i$ cancels because it commutes with $Q_i$. For any column of $V_i$ and any column of $V_j$ the mean square of the cross inner product after intermediate stages is $1/r$. With no active intermediate stage this follows from the bases. Otherwise condition through the penultimate active stage and average the independent random signs in the last active stage. Cross terms vanish and each squared overlap of its columns with the target is $1/r$, with squared input coordinates summing to one. This gives the formula even for two nonconsecutive blocks.

For projections $R,T$ the squared Frobenius norm of the commutator of $I-2R,I-2T$ is $32(\operatorname{tr}(RT)-\operatorname{tr}(RTRT))\le32\operatorname{tr}(RT)$, by expansion and positivity of the trace of $(RTR)^2$. Reverse the product by adjacent exchanges, crossing each relevant pair once. If $d=\sum d_j$, at most $\binom d2$ exchanges are needed. Triangle and Cauchy-Schwarz applied to the telescoping sum, then (3), give
$$
 E(h)\le \frac{8\delta}{r^2}\binom d2\sum_{i<j}d_i d_j
                        \le\frac{8\delta}{r^2}\binom d2^2 .        \tag{4}
$$
Thus the pair sum is at most $8\delta\binom m2=o(I)$. For two specified sites in consecutive distinct blocks it is exactly $8\delta(1-1/r)/r^2$ per pair because the two rank-one projections at active coins have squared overlap $1/r$. In particular pair commutation is genuinely violated.

Finally, with no control twist and $1\le d\le m$, conditional on the active branch the probability of exactly one hit is at least $(d/(2r))(1-d/(2r))\ge d/(4r)$, by independence of blocks and a union bound on the other hits. Thus $\nu(h)\ge\delta d/(4r)$. With a control twist, even parity is needed in the data and the same lower bound holds by the union bound. The case $d=0$ has zero defect. Equation (4) now gives $E(h)/\nu(h)\le 8d^3/r$ in the positive cases without auxiliary bits. This proves (1).

These are normalized **squared** errors. No stability statement in operator norm, or summed norm without squares, follows. Exact joint commutations at all orders would return the Boolean problem, as in [the earlier characterization](../smoothing/MATRIX.md).
