# A quantitative subcube estimate from the input entropy deficit

**Post-review result.** Let $A$ be a nonempty subset of the $d$-bit cube. Let $X$ be uniform on $A$, $\mu=\Pr(A)$ under uniform cube measure, $b=\log_2(1/\mu)$ and
$$
 D=H(X)-\sum_i H(X_i\mid X_{-i})=2w-b
$$
as in [INDICATORS](INDICATORS.md). Define the largest normalized squared overlap with a coordinate subcube, including the whole cube, by
$$
 \Gamma(A)=\max_C\frac{\Pr(A\cap C)^2}{\Pr(A)\Pr(C)} .
$$
Then
$$
                      \boxed{\Gamma(A)\ge2^{-340D}.} \tag{1}
$$
Thus some set of coordinates $J$ with $||J|-b|\le340D$ satisfies
$$
              \sum_{S\subseteq J}\sigma_A(S)\ge 2^{-340D}.
 \tag{2}
$$
This controls mass on one list of frequencies of size at most $2^{b+340D}$. It does not control the entropy of the remaining mass. The dimension-free exponent is deliberately loose.

## 1. Predicting fixed bits from the other half

Write $s_i=H(X_i\mid X_{-i})$. Let $R_z$ include each coordinate independently with probability $z$, independently of $X$, and let $\phi(z)=\mathbb E H(X_{R_z})$, where the entropy is taken at a fixed set before averaging. Differentiating the finite multilinear expression yields
$$
 \phi'(z)=\sum_i\mathbb E H(X_i\mid X_{R_z\setminus\{i\}}).
$$
This is decreasing by coupling the random sets and using monotonicity under conditioning. Its value at one is $\sum_i s_i$. Hence
$$
 \phi'(1/2)-\sum_i s_i\le 2\int_0^1(\phi'(z)-\phi'(1))\,dz=2D .
$$
Split the coordinates into $U,V$ by independent fair choices. Write $x=X_U$, $y=X_V$ for outcomes, and $P$ for their joint law. Given a particular $y$ of positive probability, define
$$
 d_U(y)=\sum_{i\in U}\big[H(X_i\mid X_V=y)-H(X_i\mid X_{U\setminus\{i\}},X_V=y)\big].
$$
Define $d_V(x)$ symmetrically. These are nonnegative. Averaging the sum over the split and the input gives $\phi'(1/2)-\sum_i s_i$, since a bit sees an independent fair subset of the other bits across the split. Fix a split with $\mathbb E_P[d_U(y)+d_V(x)]\le2D$. No randomness of the split will be needed below.

For a fixed $y$, put $J_U(y)=\{i\in U:p_i\le1/4\}$ where $p_i$ is the smaller conditional bit probability given $y$, and $b_U(y)=|U|-H(X_U\mid X_V=y)$. Then
$$
 \begin{split}
 |J_U(y)|&\ge b_U(y)-2d_U(y),\\
 H(X_{J_U(y)}\mid X_V=y)&\le3d_U(y).
 \end{split} \tag{3}
$$
Indeed in the uniform fiber the fully conditioned entropy $s_i(y)$ is the probability that the opposite bit is also legal, at most $2p_i$. When $p_i\le1/4$, concavity gives $h_2(p_i)\ge3p_i$, so $h_2(p_i)\le3(h_2(p_i)-s_i(y))$. Subadditivity proves the second line. On $[1/4,1/2]$ concavity gives $h_2(p)\ge1/2+p$, hence $1-s_i(y)\le2(h_2(p_i)-s_i(y))$. The chain rule gives $b_U(y)\le\sum_{i\in U}(1-s_i(y))$. Charging at most one per coordinate in $J_U(y)$ proves the first line. Both statements hold symmetrically on $V$.

## 2. Finding compatible predictions

Let $Q=P_U\otimes P_V$ be the product of the actual marginals. For $(x,y)$ in the support of $P$ put $i(x,y)=\log_2(P(x,y)/Q(x,y))$. Uniformity on $A$ gives the useful identity
$$
                     b_U(y)+b_V(x)=b+i(x,y).
 \tag{4}
$$
In fact the conditional law of either half is uniform on its fiber and $P(x,y)=1/|A|$. The mean of $i$ is the mutual information of the halves, at most $D$ because $\sum_{j\in U}s_j\le H(X_U\mid X_V)$ and similarly on $V$. Its negative part has mean at most $1/(e\ln2)$ by $t\log_2(1/t)\le1/(e\ln2)$ integrated against $Q$. Thus $\mathbb E_P|i|\le D+2$.

For the actual pair $(x,y)$ define
$$
 L_U(x,y)=-\log_2 P[X_{J_U(y)}=x_{J_U(y)}\mid X_V=y]
$$
and $L_V(x,y)$ symmetrically. The expected sum of these two nonnegative numbers is at most $6D$ by (3). Set $K=20(D+1)$ and let $E$ be the set of support pairs where
$$
 d_U(y)+d_V(x)+|i(x,y)|+L_U(x,y)+L_V(x,y)\le K .
$$
The expectation of the left side is at most $9D+2$, so $P(E)\ge1/2$ by Markov. On $E$, $2^{-K}\le P/Q\le2^K$. In particular $Q(E)=\rho\ge2^{-K-1}$.

Draw $x,x'$ independently from $P_U$ and $y,y'$ independently from $P_V$, all four independent. The probability that all four pairs belong to $E$ is at least $\rho^4$. Indeed with $a=\mathbf1_E$ the probability equals
$$
 \mathbb E_{x,x'} (\mathbb E_y a(x,y)a(x',y))^2
 \ge \big(\mathbb E_y(\mathbb E_x a(x,y))^2\big)^2\ge\rho^4 .
$$
Thus there exists an anchor $(x,y)\in E$ for which the $Q$-mass of pairs $(x',y')$ satisfying the other three tests is at least $\rho^4$. These pairs are in $E$ themselves, so their $P$-mass is at least $2^{-K}\rho^4$.

Fix this anchor. By (3) and (4), $J=J_U(y)\cup J_V(x)$ has size at least $b-3K$. For the pairs just found, the cross test $(x',y)\in E$ allows at most $2^K$ patterns on $J_U(y)$ because each has conditional probability at least $2^{-K}$ given that same $y$. The other cross test allows at most $2^K$ patterns on $J_V(x)$. Hence one fixed pattern on $J$ has $P$-mass at least $2^{-3K}\rho^4\ge2^{-7K-4}$. Let $C$ fix this pattern. Under uniform cube measure,
$$
 \frac{\Pr(A\cap C)^2}{\Pr(A)\Pr(C)}
 =2^{|J|-b} P(C)^2\ge 2^{-17K-8}.
$$
The four-cycle argument is what makes the two predictions compatible. Picking large conditional masses on the two sides independently would not ensure a simultaneous event.

## 3. Removing the additive constant

Apply the preceding estimate to $A^m$. The deficit adds, and $\Gamma(A^m)=\Gamma(A)^m$ because every coordinate subcube splits into a product of subcubes. Hence $-\log_2\Gamma(A)\le340 D+348/m$. Sending $m\to\infty$ gives (1). For an optimizing cube of codimension $|J|$, the trivial intersection bound gives $\Gamma(A)\le 2^{-||J|-b|}$. Its normalized indicator has Fourier support on subsets of $J$, so Parseval and Cauchy-Schwarz give (2). The whole cube and zero deficit cause no division by zero.

## 4. Size of the loss and the open step

The dependence on $D$ cannot be replaced by $o(D)$ in the exponent of (1) even when $D/b\to0$. A pair of bits constrained to agree has $D=1$ and $\Gamma=1/2$ by checking whether zero, one or two bits are fixed. Take $m$ such independent pairs and append $m^2$ coordinates fixed to zero. Then $D=m$, $b=m^2+m$ and $\Gamma=2^{-m}$. This example has an easily described sparse Fourier law.

In the near-minimal boundary regime $D=o(b)$, (2) gives at least $2^{-o(b)}$ mass on $2^{b+o(b)}$ labels. The exponent can still diverge. This is consistent with the [failure of bounded-degree overlap](LOW-DEGREE.md), which requires a fixed positive mass. For a hypothetical high-entropy sequence the concentration used in [INDICATORS](INDICATORS.md) only forces the mass of such small lists to tend to zero. A vanishing lower bound does not contradict a vanishing upper bound. No universal FEI constant follows.


The coefficient one in a proposed bound $\Gamma\ge2^{-D}$ also fails. Three vertices of a square give $\Gamma=3/4$ and $D=\log_2 3-4/3$. The strict failure follows from $2^{4/3}>9/4$. Among all nonempty sets in dimensions up to four the largest measured $-\log_2(\Gamma)/D$ at positive deficit was approximately $1.66015$. These finite data do not establish a sharp coefficient.

## 5. What an improved list estimate would need to do

For the sequences in §3 of [INDICATORS](INDICATORS.md), a uniform bound on the number of bits needed to describe a list of **indices within the list** suffices in the following precise sense. Suppose some fixed $K$ and $\delta>0$ always allow, for infinitely many terms, at most $2^{Kb}$ frequencies carrying mass $\delta$ or more. If $h/b\to\infty$, by surprise concentration that mass is at most $\Pr[-\log_2\sigma_A(S)<h/2]+2^{Kb-h/2}\to0$, a contradiction. The list itself need not be a subspace or support a Boolean approximator. The preservation of a fixed positive mass is the open step.

An approach using (2) would have to obtain many substantially different lists without counting the same heavy frequencies multiple times. For example, a sufficient estimate is that there exist $M$ lists of size at most $2^{Kb}$, each capturing mass at least $\gamma$, with $M\gamma\ge c>0$ and total pairwise intersection mass at most $M\gamma/2$. Require also $\log_2 M=O(b)$ with absolute constants. Inclusion-exclusion then gives the desired assertion for their union. The single-list lower bound does not ensure any such control of overlaps.
