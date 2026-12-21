# A list of coordinate sets with a bound on missed frequencies

This note uses **bits**. Let $A$ be a nonempty subset of a $d$-bit fair cube, $\mu=\Pr(A)$, $b=\log_2(1/\mu)$, $X$ uniform on $A$, and $S$ drawn with probabilities $\sigma_A(S)=\widehat{\mathbf1_A}(S)^2/\mu$. Write
$$
  D=2\mathbb E|S|-b=H(X)-\sum_i H(X_i\mid X_{-i}),\qquad
  B=H(S)-b .
$$
These are the quantities from [the single-set reduction](../vector/INDICATORS.md). Internal edges contribute zero. From the inside of $A$, the chance of a missing neighbor in direction $i$ is $2\Pr(i\in S)$, by Parseval on the half-difference. The corresponding conditional entropy under $X$ is the chance of a present neighbor. This proves the formula for $D$ and the chain rule gives $D\ge0$.

There exists a random coordinate set $J$ coupled to $S$ such that
$$
 \boxed{\quad I(S;J)\le2D,\qquad
       \mathbb E|J|\le b+7D,\qquad
       \mathbb E|S\setminus J|\le11D .\quad}                       \tag{1}
$$
Here $I(S;J)$ denotes mutual information in bits, unrelated to flip influence. The distribution of $J$ itself may have large entropy. In particular
$$
            B\le9D+H(S\setminus J\mid J).                           \tag{2}
$$
There is a deterministic consequence. For any $0<\epsilon<1$ there is a list of at most
$$
 M=\left\lceil 2^{4(2D+1)/\epsilon+1}\ln(4/\epsilon)\right\rceil
$$
coordinate sets, each of size at most $4(b+7D)/\epsilon$, such that with probability at least $1-\epsilon$ **some** set on the list misses at most $44D/\epsilon$ members of $S$. Thus the union of the power sets on the list is a fixed list of labels of size at most $M\,2^{4(b+7D)/\epsilon}$. A typical label is within Hamming distance $44D/\epsilon$ of this list, as witnessed by its intersection with the chosen set.

[The degree comparison](DEGREE.md) reduces the mask-size threshold to $b+o(b)$ at fixed error if $b$ diverges and $D=o(b)$. [A transport comparison](TRANSPORT.md) also constructs an input partition and controls the distance to a mixture of uniform laws.

This addresses a different part of the gap than [the subcube overlap bound](../vector/SUBCUBE.md). That bound gives exact membership for at least $2^{-340D}$ mass. Here the mass can approach one at the expense of **missed positions**. The two guarantees cannot be combined by assuming that these positions have small entropy.

## 1. A split and predictions on one side

Use a split $U,V$ as in [SUBCUBE §1](../vector/SUBCUBE.md). Here are the required facts. Write $X=(Z,Y)$ with $Z=X_U$, $Y=X_V$ and $M_0=I(Z;Y)\le D$, by lower bounding $H(Z\mid Y)+H(Y\mid Z)$ by the sum of fully conditioned bit entropies. For a positive-probability value $y$ put
$$
 b_U(y)=|U|-H(Z\mid Y=y),\quad
 d_U(y)=\sum_{i\in U}
   [H(X_i\mid Y=y)-H(X_i\mid Z_{-i},Y=y)] .
$$
Define $b_V,d_V$ with the roles exchanged. Then
$$
 \mathbb E(b_U+b_V)=b+M_0,\qquad
 \mathbb E(d_U+d_V)\le2D
$$
for a suitable split. The equality holds for every split by the chain rule. For the inequality choose the sides independently with fair coins for each coordinate, and denote by $F(t)$ the expected entropy of the projection of $X$ onto a random subset with retention $t$, averaging the entropy for each fixed subset. Differentiating the multilinear average shows $F'(t)$ is the sum of the individual bit entropies given a random $t$-subset of the others. This decreases with $t$ by conditioning. Thus the mean over splits is $F'(1/2)-F'(1)\le 2(F(1)-F'(1))=2D$. Fix one such split, allowing an empty side.

Let $J_U(y)$ consist of coordinates having smaller bit probability $p_i\le1/4$ in the uniform fiber at $y$. Write $s_i=H(X_i\mid Z_{-i},Y=y)$. Each free pair uses both bit values, so $s_i\le2p_i$. The following estimates hold in each fiber:
$$
 \begin{split}
 H(X_{J_U(y)}\mid Y=y)&\le3d_U(y),\\
 b_U(y)-2d_U(y)\le |J_U(y)|&\le b_U(y)+3d_U(y),\\
 \mathbb E_{\sigma_{A_y}} |S_U\setminus J_U(y)|&\le d_U(y).
 \end{split}                                                       \tag{3}
$$
Here $A_y$ is the section in $U$. Indeed $h_2(p)\ge3p$ on $[0,1/4]$, so $h_2(p_i)\le3(h_2(p_i)-s_i)$ there. This proves the first line and the upper size bound by subadditivity. For $1/4\le p\le1/2$, $h_2(p)\ge1/2+p$, hence $1-s_i\le2(h_2(p_i)-s_i)$. Use $b_U(y)\le\sum_i(1-s_i)$ for the lower size bound, and the fiber inclusion probabilities $(1-s_i)/2$ for the last line.

## 2. Predicting from a second draw

Draw $(Z,Y)$ under the uniform law of $A$, and draw $Y'$ independently of $Y$ given $Z$, according to the same conditional law. Given $Y$, also draw $S_U$ from $\sigma_{A_Y}$ independently of $(Z,Y')$. This gives the correct **marginal** law of $S\cap U$ by Parseval on $V$, including the size weighting of the nonempty fibers. The chain $S_U,Y,Z,Y'$ is Markov. Put $J'_U=J_U(Y')$. Then
$$
                I(S_U;J'_U)\le M_0 .
$$
Using $J_U(Y)$ directly could reveal much more information. We bound what the second draw misses.

First $I(Z;Y'\mid Y)\le I(Z;Y')=M_0$ by the conditional independence. Consequently
$$
 H(Z\mid Y,Y')\ge |U|-\mathbb E b_U(Y)-M_0 .
$$
On the other hand, given both values, describe the coordinates in $J_U(Y)\cup J_U(Y')$ by their two projections, using one bit for every other coordinate. Conditioning can only help in each projection, so
$$
 H(Z\mid Y,Y')\le |U|-\mathbb E|J_U(Y)\cup J_U(Y')|
                                      +6\mathbb E d_U(Y).
$$
The second projection uses (3) for $(Z,Y')$, which has the same law as $(Z,Y)$. Subtract the lower size bound on $\mathbb E|J'_U|$ to get
$$
             \mathbb E|J_U(Y)\setminus J'_U|
                      \le M_0+8\mathbb E d_U(Y).
$$
Given $Y,Y'$ the frequencies on the first side still have law $\sigma_{A_Y}$. Every membership probability in such an indicator law is at most $1/2$. Hence by (3),
$$
        \mathbb E|S_U\setminus J'_U|\le5\mathbb E d_U(Y)+M_0/2 .    \tag{4}
$$
## 3. Joining the predictions without assuming independence of the spectrum

Perform the same marginal construction with $U,V$ exchanged. Draw **one** actual full label $S$ and then sample the two predictors independently given $S$, using the respective conditional laws of $J'_U$ given $S_U$ and $J'_V$ given $S_V$ just constructed. This preserves both marginal couplings. For $J=J'_U\cup J'_V$,
$$
 I(S;J)\le I(S_U;J'_U)+I(S_V;J'_V)\le2M_0 .
$$
Indeed $H(J)$ is at most the sum of the marginal entropies, while the conditional entropy given $S$ is their conditional sum. This construction imposes no joint distribution of a spatial point and a full Fourier sample with prescribed simultaneous partial transforms. Adding (3) and (4) for the two sides proves (1). Given $J$, the labels inside $J$ cost at most $|J|$ bits and the rest can be coded as $S\setminus J$. This proves (2).

## 4. Obtaining a deterministic list

Use the information density $i(s,j)=\log_2(\Pr(J=j\mid S=s)/\Pr(J=j))$ on positive joint masses. Its negative part has mean at most $1/(e\ln2)<1$, by averaging $x\log_2(1/x)$ for $x<1$ under the product law. Thus $\mathbb E i_+\le 2D+1$. Put $T=4(2D+1)/\epsilon$. Call a pair good if its information density does not exceed $T$, the size is at most $4(b+7D)/\epsilon$ and the number missed is at most $44D/\epsilon$. Markov and the union bound give a failure probability at most $3\epsilon/4$, with any zero-mean nonnegative cost identically zero. For a fixed label $s$ let $u_s$ be the conditional probability of goodness. A fresh marginal draw of $J$ is good for $s$ with probability at least $2^{-T}u_s$.

For $M$ independent fresh draws the failure probability is at most $\exp(-M2^{-T}u_s)$. By convexity on $0\le u_s\le1$ this is at most $1-u_s+\exp(-M2^{-T})$. Averaging gives at most $\epsilon$. Hence a deterministic list exists, and sets violating the size limit can be dropped. The constant case allows the single empty set.

## 5. What is still missing

If $b\to\infty$ and $D=o(b)$, a fixed probability such as $0.9$ lies at distance $o(b)$ from $2^{O(b)}$ fixed labels. There is no uniform bound on the number of possible corrections at that distance. In particular $\ln(d/b)$ can be arbitrarily large. A proof that bounded the entropy of a suitable correction by $O(b)$ for every such sequence would imply the desired FEI bound by [the reduction](../vector/INDICATORS.md). We have not shown this. In fact an independent small random subset of arbitrarily many coordinates can have bounded mean size and arbitrarily large entropy. This elementary observation concerns arbitrary laws. It gives no Boolean counterexample.
