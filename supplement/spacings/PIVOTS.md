# What can a few input vertices tell us about a Walsh label?

For a sign $f$ on the uniform cube write $D_f(x)=\{i:f(x)\ne f(x^{\oplus i})\}$ and $s_f(x)=|D_f(x)|$. Use $S\sim p_f$ and nats. The expected sizes of $S$ and $D_f(X)$ for uniform $X$ both equal $I$. In fact they agree on every one-site and two-site inclusion probability. For distinct $i,j$ restrict to their two-dimensional face, leaving the other inputs uniform. By Parseval the mean squared top coefficient on the face is $\Pr(i,j\in S)$. A face is constant, a signed coordinate, a signed parity or has one exceptional value. Its squared top coefficient is respectively $0,0,1,1/4$, in each case the fraction of its vertices sensitive to both sites. This also proves $\mathbb E |S|^2=\mathbb E s_f(X)^2$.

The agreement stops there. For the three-bit one-point sign the full Walsh label has mass $1/16$, whereas the three sites are sensitive together with probability $1/8$. For three-bit majority the masses are $1/4$ and zero. Small-dimensional checks alone would not settle how much of $S$ could be covered. We show that even the best choice of a fixed number of vertices can cover a vanishing fraction, including when weighted by the **entropy price at the time of each report**.

## 1. What a successful coupling would buy

Take any rule testing all memberships of $S$ once, with the next site determined by the previous answers and independent random coins. At the test of $i$, let $u_i$ be its conditional probability of membership given the history including the coins. Write $Y_i=\ln(1/u_i)$ on membership. There is no cost for a zero-probability membership. By the entropy chain rule and $-(1-u)\ln(1-u)\le u$,
$$
            H-I\le\mathbb E\sum_{i\in S}Y_i\le H .
$$
For any proposed auxiliary record $Z$ and list $B(Z)$ of candidate sites, using independent test coins $R$ (or conditioning throughout on the independent choice of policy), define
$$
       G(B)=\mathbb E\sum_{i\in S\cap B}Y_i .
$$
Then
$$
       G(B)\le\mathsf I(S;Z\mid R)+(\ln2)\mathbb E |B| .          \tag{1}
$$
Indeed at one test condition also on $Z$ and call the membership probability $v$. When listed, the mean price $v\ln(1/u)$ is bounded by the full cross entropy $h(v)+{\rm KL}({\rm Bern}(v)\Vert{\rm Bern}(u))$. Use $h(v)\le\ln2$ only at listed sites, keep KL at all sites and sum by the information chain rule. The ordered answers and coins determine $S$.

For instance [LOCAL](LOCAL.md) supplies a coupling with a single uniform input $X$, information at most $2I$ and $\mathbb E|D_f(X)|=I$. If a coupling with both costs $O(I)$ captured a fixed positive fraction of $H-I$ uniformly, (1) would give FEI. The next result rules out this capture guarantee for any bounded number of sensitivity sets, even without charging information, without uniformity of the chosen vertices and with the entire label available to the choice.

One useful estimate dispenses with any specific construction of $B$. Put $m=\mathbb E |S\cap B|$. Then
$$
       G(B)\le \sum_i \eta(\Pr(i\in S\cap B))\le m\ln(n/m),
               \qquad \eta(t)=t\ln(1/t),                         \tag{2}
$$
with zero interpreted by continuity. At the random history when site $i$ is about to be tested, its conditional probability $r_i$ of being both present and listed satisfies $0\le r_i\le u_i$. Therefore its expected contribution is bounded by $\mathbb E\eta(r_i)\le\eta(\mathbb E r_i)$. Each site is visited exactly once. Another application of concavity gives (2). In particular this remains valid for a list chosen after seeing the entire path, and for a rule that uses earlier answers in choosing its next test. Revealing information about future answers to the test rule for free would change the experiment.

## 2. Obstruction from the majority tree

Fix a **balanced** nonconstant sign $b$ on $k$ bits with influence $I_b$. At height zero take $F_0=b$. Set $F_{h+1}=\operatorname{Maj}_3(F_h,F_h,F_h)$ with independent disjoint copies. Each sign is balanced. The ordering here puts the tree **above** the copies, different from the use of the tree in [the subcube obstruction](../capped/OBSTRUCTION.md). Write $\lambda=3/2$.

Because $\operatorname{Maj}_3(x,y,z)=(x+y+z-xyz)/2$, each occupied node chooses a single child with probability $1/4$ for each of the three choices, or all three with probability $1/4$. Occupied children have independent squared Walsh laws. There is no interference between these four choices since every occupied child has **nonempty** label by balance. Conversely the final label determines which children were occupied at every visited node. Thus
$$
 n_h=k3^h,\quad I_h=\lambda^h I_b,\qquad
 H_h=\lambda^h H_b+2\ln4\,(\lambda^h-1).                          \tag{3}
$$
For a sampled label define $M_h(S)=\max_x|S\cap D_{F_h}(x)|$. At any vertex at most two root children are pivotal. A sensitive leaf bit must be sensitive inside its child and the child must be pivotal. Hence on the singleton branch $M_{h+1}\le M_h$ in the active copy, and on the triple branch it is at most the sum of the two largest of three independent $M_h$ values. For $p=3/2$, $(x+y)^p\le2^{p-1}(x^p+y^p)$ on nonnegative arguments. Consequently
$$
 \mathbb E M_{h+1}^p \le a\,\mathbb E M_h^p,\qquad
 a=\tfrac34(1+\sqrt2)<\lambda^{3/2}.
$$
The strict inequality follows on squaring from $2\sqrt2<3$. Set $\theta=a^{2/3}/\lambda<1$. For any union $B$ of at most $r$ sensitivity sets, even if every vertex depends on the label, order and all other choices,
$$
          \frac{\mathbb E |S\cap B|}{I_h}
                      \le r\,\frac{k}{I_b}\theta^h,\qquad
          \sup_{\text{rules and vertices}}\frac{G(B)}{I_h}
                       \longrightarrow0 .                         \tag{4}
$$
Indeed $M_0\le k$ and $|S\cap B|\le rM_h$ pointwise. For fixed $r\ge1$ and $b$, use (2) and the monotonicity of $z\ln(n_h/z)$ up to $n_h/e$. The right bound on the mean count is eventually in that range, and $n_h/I_h=(k/I_b)2^h$. The resulting price divided by $I_h$ is $O_{b,r}((1+h)\theta^h)$. The argument permits $r=r_h$ even up to $\exp(ch)$ for any fixed $0<c<\ln(1/\theta)$. No independence between the chosen vertices and the label is used. For the dictator seed the information ratio tends to $2\ln4$, so the loss of capture is compatible with bounded FEI ratios.

## 3. The obstruction persists at the supremum

For every fixed integer $r\ge1$ and every $\epsilon>0$, restricting to signs for which **both** fractions in (4) are at most $\epsilon$ for every test rule and choice of vertices leaves the supremum of $H/I$ equal to the unrestricted $C$, including if infinite.

Indeed for an arbitrary nonconstant sign $f$ first form the balanced seed $b=z\prod_{j=1}^m f(x_j)$ on independent copies and one fresh bit $z$. Then $H_b=mH(f)$ and $I_b=mI(f)+1$. With $m$ fixed take $h\to\infty$. By (4) every sufficiently tall tree satisfies the restriction and by (3) its ratio tends to $(mH(f)+2\ln4)/(mI(f)+1)$. Now let $m\to\infty$ and finally take the supremum over $f$. The opposite bound is inclusion of classes. There is no uniform onset claim in the seed or in $m$.

This refutes the fixed-list coupling proposal as a universal proof even for ratios arbitrarily close to the supremum. It does not test a procedure that changes vertices throughout a path without a bound on the number of different vertices. It also does not rule out using a structural property specific to exact maximizers in each dimension.
