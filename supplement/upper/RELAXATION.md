# Extremal Fourier laws and a non-Boolean obstruction

**Status.** The reductions and the obstruction below have mathematical proofs in this note. They have not been independently reviewed. No universal bound or Boolean counterexample is claimed.

Logarithms are in base two except for $\ln$. Write $p_S=\widehat f(S)^2$, $S\sim p$, $H=H(S)$ and $I=\mathbb E|S|$ on the cube of Fourier indices. Use $I_i=\Pr(i\in S)$, $S_i=\mathbf1_{\{i\in S\}}$ and $S_{-i}=S\setminus\{i\}$. Unless the sign function $f$ is specified, these quantities are also defined for any probability law $p$. Put
$$
E_i=H(S_i\mid S_{-i}),\qquad D=H-\sum_i E_i,\qquad c_0=2/\ln 2.
$$
Here $D$ is the dual total correlation. It is nonnegative by the entropy chain rule and monotonicity under conditioning. The restriction approach is related to [González, MacManus and Pereyra](https://arxiv.org/abs/2606.00246) and the [erasure entropy approach](https://aixiv.online/abs/2611.01096). The argument below is self-contained.

## 1. What a maximizer has to satisfy

Fix a positive integer $n$ and maximize $H/I$ over all nonconstant signs on at most $n$ bits. This is a finite maximization. Write $C=H/I$ at a maximizer. For every coordinate,
$$
C I_i\le J_i\le E_i+c_0 I_i,\qquad 0\le D\le c_0 I.
$$
Here $J_i=H(f)-\mathbb E_{\pm} H(f|_{x_i=\pm1})$.

**Proof.** The restricted functions satisfy the inequality with constant $C$ by maximality, including the constant restrictions. Their expected influence is $I-I_i$ by averaging the flip probabilities of the other coordinates. This proves the lower bound on $J_i$.

For $A$ not containing $i$ write $a=\widehat f(A), b=\widehat f(A\cup\{i\})$, $w=a^2+b^2$ and $u=b^2/w$, omitting $w=0$. The restricted coefficients are $a+b$ and $a-b$. If $h$ is binary entropy, direct substitution gives
$$
J_i=E_i+\sum_A w\,\psi(u),\qquad
\psi(u)=1-h\left(\tfrac12+\sqrt{u(1-u)}\right).
$$
In particular the mean loss depends only on the squares. For $0\le u\le1$,
$$
c_0 u(1-u)\le\psi(u)\le c_0 u .
$$
The lower bound follows from $-h''(x)\ge4/\ln 2$. For the upper bound it suffices by symmetry to take $u\le1/2$. Set $z=2\sqrt{u(1-u)}$. In natural units $\psi(u)\ln 2=\int_0^z\operatorname{atanh}(v)\,dv$. Now $\operatorname{atanh}(v)\le v/\sqrt{1-v^2}$ by comparing derivatives from zero. Integration gives at most $1-\sqrt{1-z^2}=2u$, including the endpoint by continuity. Since $\sum_A wu=I_i$, the upper bound follows. Summing and using $C I=H$ gives the assertion about $D$.

**Consequences.** It suffices to prove a finite upper bound on $H/I$ just for Boolean Fourier laws with $D\le c_0 I$. It even suffices to establish $D\ge\epsilon H-B I$ on that class for some universal $\epsilon>0$ and finite $B\ge0$. The resulting constant would be $(B+c_0)/\epsilon$.

More precisely at a maximizer, for every coordinate set $A$,
$$
(C-c_0)I_A \le H(S_A\mid S_{A^c})\le H(S_A)
\le C I_A+c_0 I_{A^c},
\qquad I_A=\sum_{i\in A} I_i .
$$
The first inequality is the chain rule with each summand bounded below by $E_i$ and the last uses the first for the complement. Also $H(S_A)+H(S_{A^c})-H(S)\le D$. Thus every bipartition has mutual information at most $c_0 I$.

## 2. Additional arithmetic tests on the law

Let $N=2^n$. A Boolean Fourier law passes all of the following tests.

1. It is a probability distribution with dyadic square roots. For a nonconstant sign all denominator exponents are at most $n-1$.
2. For every affine cell $C$ of codimension $t\ge1$,
$$
p(C)\in \frac{4}{N2^t}\mathbb Z,\qquad
\sqrt{p_S}\le 2^{t-1} p(C)\quad(S\in C).
$$
3. The count pairings and partial sum bounds of [the precision note](PAIRING.md) hold inside every affine cell.

For test 2 project $f$ onto the Fourier indices in $C$ to obtain $g$. This is an average of $2^t$ signed translates of $f$, so its values are multiples of $2^{1-t}$. Its square is constant on cosets of the $t$-dimensional translation subgroup, so the mean square $p(C)$ has the indicated granularity. Further, $|\widehat g(S)|\le\mathbb E|g|\le2^{t-1}\mathbb E g^2$.

## 3. An obstruction for probability-only arguments

There is an explicit sequence of probability laws with $H/I\to\infty$ satisfying tests 1-3, $D/I\to0$, and every numerical inequality $J_i\ge (H/I)I_i$ from Section 1. Here $J_i$ is defined by the formula in terms of $p$, without assuming an underlying Boolean function. None of these laws, for sufficiently large dimensions, can be the squared spectrum of a Boolean sign.

In particular these necessary tests taken together cannot settle the conjecture. This does not rule out using additional properties of the probability law or compatibility conditions on the Fourier signs.

### Step 1. A product law with an extra uniform component

Take $n=4^k$ for a large integer $k$, $m=\sqrt n$, $\alpha=1/m$ and $\delta=n^{-2}$. Let $Q$ be the independent Bernoulli law of parameter $\alpha$ on the index cube. Start with $P=(1-\delta)Q+\delta U$ for $U$ uniform. The small uniform component supplies mass to every affine cell.

We will obtain $p$ at total variation distance smaller than every inverse polynomial in $n$ from $P$. In particular it is within $\eta=\delta+o(n^{-A})$ of $Q$ for every fixed $A>0$. This implies
$$
I=n\alpha+O(n^{-1}),\quad H=n h(\alpha)+O(n^{-1}),\quad
H/I=h(\alpha)/\alpha+o(1)\longrightarrow\infty.
$$
Indeed the change in entropy on at most $2^n$ outcomes is at most $h(\eta)+n\eta$ when $\eta$ bounds the total variation and is small. Couple the two draws to differ with probability at most $\eta$ and condition on whether they differ. Each marginal $I_i$ differs from $\alpha$ by at most $\eta$.

For each $i$, $E_i=h(\alpha)+O(n^{-1})$ uniformly by applying the entropy bound to the joint and marginal laws. Thus $D=O(1)=o(I)$. The sum $\sum_A w u(1-u)$ equals $\sum_A p_A p_{A\cup i}/(p_A+p_{A\cup i})$, writing $A\cup i$ for $A\cup\{i\}$. The scalar map $xy/(x+y)$, extended by zero at the origin, is 1-Lipschitz for the sum norm because both partial derivatives lie between zero and one. Therefore this sum is at least $\alpha(1-\alpha)-2\eta$. The lower estimate for $\psi$ gives
$$
J_i\ge h(\alpha)+c_0\alpha(1-\alpha)-O(n^{-1}).
$$
Meanwhile $(H/I)I_i=h(\alpha)+o(\alpha)$ uniformly. These establish every asserted entropy constraint for large $n$.

### Step 2. Exact normalization with a common denominator

Set $M=n2^{n/2}$ and $L(j)=j+n^2j^2/2$ for nonnegative integers $j$. We choose
$$
p_S=\frac{(1+n^2 j_S)^2}{M^2}
=\frac{1}{n^2N}+\frac{2}{N}L(j_S).
$$
All numerators of the square roots are odd. The required sum of the $L(j_S)$ is the integer $T=N(1-\delta)/2$.

Initially set $j_S=\lfloor (M\sqrt{P_S}-1)/n^2\rfloor$ and then decrease $j_\emptyset$ by one. This is feasible for large $n$ since $P_\emptyset\ge (1-\delta)(1-\alpha)^n=\exp(-O(\sqrt n))$. Let $F=T-\sum_S L(j_S)$ be the deficit after this step. The decrease at the empty set alone gives $F$ larger than every fixed polynomial for sufficiently large $n$.

On the other hand $F/N$ decays faster than any inverse polynomial. Here are explicit bounds on the rounding errors. When $s=|S|\ge n/4$, $Q_S\le n^{-n/8}\le 2^{-n}$ for $n\ge256$. Thus $j_S=0$ there, and the rounding loss on those indices is at most $2^n n^{-n/8}$. At smaller sizes there are at most $B=2^{n h(1/4)}$ indices by the binomial theorem. On each the amplitude was reduced by at most $2n^2/M$. By Cauchy-Schwarz the total loss in mass on these indices is at most $4n^2\sqrt B/M$. These losses sum to $2F/N$, proving the estimate.

The positive integers $L(1)=1+n^2/2$ and $L(2)=4L(1)-2$ are coprime since $L(1)$ is odd. Choose $0\le b<L(1)$ with $bL(2)\equiv F\bmod L(1)$ and set $a=(F-bL(2))/L(1)$. Then $a\ge1$ for large $n$ and $a+b<N/4$. Set $a$ of the zero entries $j_S$ in the range $|S|\ge n/2$ to 1 and $b$ others to 2. This restores exactly the lost probability $2F/N$. Thus $p$ is normalized and $\|p-P\|_{\rm TV}\le2F/N$ as required.

### Step 3. Checking the tests and ruling out Boolean realizability

The amplitudes have common denominator exponent $d=n/2+\log_2 n\le n-1$. The support is the entire cube. Inside an affine cell of dimension $n-t$, translation by the vector toggling a full set of $n-t$ free pivot coordinates pairs indices with degree sums at least $n-t\ge d+1-t$. This proves the count pairings there. The uniform mean degree in the cell is at least $(n-t)/2$, so every decreasing prefix has mean at least that much, proving the partial sum inequalities as well.

For each cell $p(C)$ is the sum of $\delta/2^t$ and an integer multiple of $2/N$, which has the required granularity since $N/(4n^2)$ is integral. The largest square root is at most $\max\{\sqrt{P_\emptyset},(1+2n^2)/M\}\le\delta/2$ eventually. This proves the affine projection inequalities because $2^{t-1}p(C)\ge\delta/2$.

Finally choose the locations of the repair entries to force $(N/2)I_1$ odd. Before repair this quantity equals $N/(4n^2)+\sum_{S\ni1} L(j_S)$. There are exactly $N/4$ available high-weight indices excluding 1 by complementing the other $n-1$ coordinates. Place all repairs there if the quantity is already odd. Otherwise place just one of the $a$ entries at a high-weight index containing 1 and place the rest at indices excluding 1. Since $L(1)$ is odd the claim follows.

For a genuine sign, $(N/2)I_i$ counts the unoriented changing edges in direction $i$. Its parity is the parity of the number of negative vertices, by counting negatives on the disjoint edges. But $\widehat f(\emptyset)=\pm\sqrt{p_\emptyset}$ would force the number of negatives to be even since $N/(2M)$ is even. This contradiction proves nonrealizability for either sign of the mean.

## 4. Checks and limits

The standard-library program [relaxation.py](relaxation.py) checks the rounding and repair in aggregated exact integers at $n=1024,4096,16384$. It checks normalization, a uniform sufficient condition covering the affine tests, a total variation bound, and the edge parity violation. It does not enumerate the $2^n$ entries or numerically evaluate their entropies. The asymptotic entropy and extremal inequalities are proved in Step 1. The construction is a counterexample to the sufficiency of the listed tests only.
