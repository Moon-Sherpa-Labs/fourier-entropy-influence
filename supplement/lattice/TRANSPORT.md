# A low-entropy description in the input cube and transport in the Fourier cube

Use [MASKS](MASKS.md) with $X$ uniform on $A$, $b=\log_2(1/\mu)$, $D=2\mathbb E|S|-b$, $S\sim\sigma_A$, and entropies in bits. For **every** nonempty $A$ there is a deterministic partition into nonempty pieces $B_j$, with index $K=K(X)$ of law $p_j$. Piece $B_j$ fixes a particular pattern on a set $J_j$ of $m_j$ coordinates. We obtain
$$
        H(K)+\mathbb E|m_K-b|\le L,\qquad L=500(D+1).               \tag{1}
$$
The pieces need only be contained in their specified subcubes. The subcubes can overlap. Let $\rho$ be the law obtained by drawing $K$ followed by a uniform subset $T$ of $J_K$. Then
$$
 \boxed{\displaystyle
   \min_{\text{couplings of }\sigma_A,\rho}\mathbb E|S\triangle T|
     \ \le\ (D+L)/2+2\sqrt{(b+L)L}+2\sqrt{2\pi(b+L)} .}             \tag{2}
$$
[A second proof](COUPLING.md) yields a coupling with a sharper distance bound and an entropy estimate. All three results below hold with no coordinate regularity or concentration assumptions. In the regime $b\to\infty$, $D=o(b)$, we have

* $\mathbb E\big|2|S|-b\big|=o(b)$.
* The reference law has entropy $b+o(b)$, and $S$ is within expected Hamming distance $o(b)$ of it.
* Some fixed list of at most $2^{b+o(b)}$ labels comes within distance $o(b)$ of $S$ with probability $1-o(1)$. In fact the same list size allows distance $O(D/\epsilon)$ at any fixed error probability $\epsilon>0$ by [the refinement](DEGREE.md).

The exact membership problem in [the single-set reduction](../vector/INDICATORS.md) remains. Hamming distance can be small in this sense even when the entropy of the locations of the corrections is large.

## 1. Describing a subcube containing the actual input

Use a split $X=(Z,Y)$ and the predictions of MASKS §§1–2. Given $X$ independently draw $Y'$ from the law of $Y$ given $Z$, and $Z'$ from the law of $Z$ given $Y$. Retain the message
$$
       C=(J_U(Y'),Z_{J_U(Y')},J_V(Z'),Y_{J_V(Z')}).
$$
Every message fixes a true pattern of the actual input. Denote its total number of coordinates by $m(C)$. The mutual information in the first two entries about $X$ is at most
$$
 I(X;Y')+H(Z_{J_U(Y')}\mid Y')\le M_0+3\mathbb E d_U(Y)
$$
by conditional independence, equality in law of $(Z,Y')$ and $(Z,Y)$, and (3) of MASKS. The two parts of the message are independent given $X$. Consequently $I(X;C)\le2M_0+6D\le8D$.

For the size, compare first with $|J_U(Y)|+|J_V(Z)|$. The mean absolute change of the first summand under the new draw is at most $2M_0+16\mathbb E d_U(Y)$ by the difference estimate in MASKS §2 and equality of the marginal sizes in law. The same holds on the other side. Total change is at most $36D$. Replacing the original sizes by $b_U(Y)+b_V(Z)$ costs at most $6D$ in mean absolute change. Finally
$$
    b_U(Y)+b_V(Z)=b+\log_2\frac{P(Z,Y)}{P_Z(Z)P_Y(Y)}
$$
by uniformity on $A$. The mean absolute value of the information density is at most $M_0+2$ as its negative part has mean at most $1/(e\ln2)$. Thus
$$
                \mathbb E|m(C)-b|\le43D+2 .                        \tag{3}
$$
We convert the message to a **deterministic** code, keeping the pattern as well as the coordinates. Let $i(X,C)$ denote its information density. For each $x$ in the support put
$$
     a(x)=\mathbb E[i(X,C)_++|m(C)-b|\mid X=x].
$$
We have $\mathbb E a\le51D+3$. Call a message admissible for $x$ if it has positive conditional probability there and the expression inside this expectation is at most $2a(x)$. Its conditional chance is at least $1/2$, also if $a(x)=0$. Under the **marginal** law the chance is at least $2^{-1-2a(x)}$.

Take an infinite sequence of independent marginal draws, and encode $x$ by the first admissible index $K$. Almost surely every one of the finitely many inputs receives an index. Conditional on a fixed $x$ before fixing the sequence, this index is geometric of mean at most $2^{1+2a(x)}$, so $\mathbb E\log_2 K\le1+2\mathbb E a$. Fix a sequence with average log index no larger than this. For this deterministic encoding the distribution on positive integers proportional to $j^{-2}$ gives $H(K)\le1+2\mathbb E\log_2 K$ since $\sum_{j\ge1}j^{-2}\le2$. Also $\mathbb E|m_K-b|\le2\mathbb E a$. The sum is at most $3+6(51D+3)\le L$. The nonempty preimages of the indices give (1).

## 2. A projection estimate that allows cancellation between pieces

Write $f=\mathbf1_A/\sqrt\mu=\sum_j\sqrt{p_j}f_j$ with $f_j=\mathbf1_{B_j}/\sqrt{\Pr(B_j)}$. The probability here uses a uniform cube point. The summands $f_j$ are orthonormal by disjointness. Under $\widehat f_j^{\,2}$ the part of the frequency in $J_j$ is uniform on $2^{J_j}$ and independent of the rest. Indeed the indicator factors as the specified pattern times a function on the complementary coordinates. We do **not** assert that $\widehat f^{\,2}$ is the mixture of these laws.

Let $F$ be a nonnegative increasing function of subsets with a change of at most two per coordinate and $F(\emptyset)=0$. Write $a_j$ for its mean on uniform subsets of $J_j$. For $t<a_j$,
$$
 \Pr_{\widehat f_j^{\,2}}(F<t)\le
        \exp\!\left(-\frac{(a_j-t)^2}{2m_j}\right).                 \tag{4}
$$
Dropping the outside positions can only decrease $F$. On the remaining fair bits the martingale of conditional expectations has increments taking two opposite values of magnitude at most one, so its exponential moment is bounded by $e^{m_j s^2/2}$ by $\cosh s\le e^{s^2/2}$. Optimize in $s$ to obtain (4). For $t\ge0$ an empty $J_j$ requires no such estimate.

Let $P_t$ be the orthogonal Fourier projection onto $\{F<t\}$ and set
$$
        G_t=\{j:a_j>t,\quad (a_j-t)^2\ge4 m_j\ln(1/p_j)\}.
$$
Use orthogonality **before** projecting the sum outside $G_t$, and the triangle inequality **after** projecting the terms inside $G_t$. This gives, for $t\ge0$,
$$
 \begin{aligned}
 \|P_t f\|_2
  &\le \sqrt{1-\sum_{G_t}p_j}
        +\sum_{G_t}\sqrt{p_j}\exp(-(a_j-t)^2/(4m_j))\\
  &\le \sqrt{1-\sum_{G_t}p_j}
        +\sum_{G_t}p_j\exp(-(a_j-t)^2/(8m_j)).
 \end{aligned}
$$
Since the left norm and the first term are at most one, the square of the norm is bounded by $1-\sum_{G_t}p_j$ plus twice the last sum. Integrate the resulting lower bound on $\Pr_{\sigma_A}(F\ge t)$ over $t\ge0$. Index $j$ belongs to $G_t$ for a length at least $a_j-2\sqrt{m_j\ln(1/p_j)}$, and the integral of the exponential over $t<a_j$ is $\sqrt{2\pi m_j}$. Therefore
$$
    \mathbb E_{\sigma_A}F
       \ge \mathbb E_\rho F-E_0,\quad
    E_0=2\sqrt{(b+L)L}+2\sqrt{2\pi(b+L)} .                         \tag{5}
$$
We used Cauchy–Schwarz, $\mathbb E m_K\le b+L$ and $\sum p_j\ln(1/p_j)\le H(K)$. There is no bound here by the number of pieces, which could be very large.

## 3. Turning the estimate into a coupling

For any function $\varphi$ that is 1-Lipschitz in Hamming distance and zero at the empty set, apply (5) to $F(S)=|S|\pm\varphi(S)$. Both choices satisfy its hypotheses. Since the mean size difference between the two laws is at most $(D+L)/2$ in absolute value,
$$
       \left|\mathbb E_{\sigma_A}\varphi-\mathbb E_\rho\varphi\right|
                         \le E_0+(D+L)/2 .
$$
This proves (2) by finite transport duality. Explicitly the minimum of $\sum_{s,t}\pi_{s,t}|s\triangle t|$ with the two prescribed marginals and nonnegative entries has dual maximum $\sum_s\sigma_A(s)u_s+\sum_t\rho(t)v_t$ with $u_s+v_t\le|s\triangle t|$. Replace $u_s$ by $\varphi(s)=\min_t(|s\triangle t|-v_t)$, which is 1-Lipschitz and satisfies $\varphi(t)\le -v_t$, then replace $v$ by $-\varphi$. Neither replacement decreases the dual value. An additive constant may be taken out of $\varphi$.

Conditional on $K$, $2|T|$ has mean $m_K$ and variance $m_K$. Thus its mean absolute deviation from $b$ is at most $L+\sqrt{b+L}$. The size difference is bounded by the Hamming distance, giving the first conclusion. The entropy of the reference law lies between $\mathbb E m_K$ and $\mathbb E m_K+H(K)$, giving the second. For the third choose a threshold $a=o(b)$ with $L=o(a)$, keep the indices with $\log_2(1/p_j)+|m_j-b|\le a$, and take all subsets of their masks. This loses at most $L/a$ probability and gives at most $2^{b+2a}$ labels. Apply Markov to the coupling distance with any $o(b)$ tolerance dominating its mean. A joint realization of $K,T,S$ can be obtained by drawing $K$ given $T$ using the reference law, after sampling the two coupled labels.

## 4. An entropy consequence and a remaining obstruction

If the right side of (2) is $r$, put $q=\min(1/2,r/d)$ for $d>0$. Then
$$
            H(S)\le b+L+d\,h_2(q).                                 \tag{6}
$$
Indeed $H(S)\le H(T)+H(S\triangle T)$ and subadditivity bounds the latter entropy by $d h_2(q)$. The empty cube is immediate. Even $r=o(b)$ does not bound the last term by a fixed multiple of $b$ uniformly in $d$. In particular (6) is not a general improvement of [the reveal inequality](../excess/CHAIN.md). Its additional information is the existence of the coupling to a simple law. The count of the remaining positions and their entropy are distinct issues.
