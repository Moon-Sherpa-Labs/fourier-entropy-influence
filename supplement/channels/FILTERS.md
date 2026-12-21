# All real translation filters with a sign-independent gap

The limitation in [FLAT](FLAT.md) extends past parity tests. Take a nonzero real table $m_y$ on the binary input cube with no integrality, support or symmetry assumption. Write
$$
 \lambda_t=\sum_y m_y(-1)^{t\cdot y},\qquad
 h=\min_{\epsilon_y=\pm1,\ \sum m_y\epsilon_y\ne0}
                                      \left|\sum_y m_y\epsilon_y\right| .
$$
This minimum exists and is positive. For any target $s$ with $\lambda_s\ne0$ take $g(x)=\sum_y m_y f(x+y)$. Then
$$
         \sqrt{p_s}\le
       A_m(s):=\frac{\sum_t p_t\lambda_t^2}{h|\lambda_s|}.         \tag{1}
$$
In fact $|\widehat g(s)|\le\mathbb E|g|\le\mathbb E g^2/h$ and $\widehat g(t)=\lambda_t\widehat f(t)$. Taking a character on a subspace and zero elsewhere gives exactly [WITNESS (1)](WITNESS.md), with $h=2$ for a subspace of positive dimension and $h=1$ for a singleton. Allow arbitrary real tables chosen after seeing both $f$ and $s$. The bound uses the gap against **all** sign assignments.

**Lemma.** For any finite nonzero real table,
$$
                    h\sum_y |m_y|\le 2\sum_y m_y^2 .              \tag{2}
$$
If there is no zero signed sum, the factor two can be replaced by one.

If zero is attained, change the sign at just one nonzero entry in such an assignment. Then $2|m_y|\ge h$ for every such entry, proving (2). Two equal nonzero weights attain equality. Otherwise discard zeros and arrange the magnitudes in decreasing order $a_1\ge a_2\ge\cdots>0$. Form a signed sum greedily, starting from $a_1$ and replacing its current magnitude $r$ by $|r-a_j|$ at each step. It never exceeds $a_1$. Its final magnitude must be at least $h$, so $a_1\ge h$. After the entries of size at least $h$ have been used, the magnitude cannot fall below $h$ at any stage. Otherwise all subsequent entries are strictly smaller than $h$, keeping the final result below $h$ as well. Thus all remaining entries are simply subtracted, and their sum $B$ is at most $a_1-h$. Then $h(a_1+B)\le h(2a_1-h)\le a_1^2$. Every other large entry satisfies $ha_j\le a_j^2$, proving the stronger version.

Now if $p_t\ge\delta/2^n$ for all $t$, Parseval and (2) give
$$
        A_m(s)\ge\frac{\delta\sum_y m_y^2}{h\sum_y |m_y|}
                         \ge\delta/2 .
$$
Consequently even $\sup_m\ln(1/A_m(s))$ is at most $\ln(2/\delta)$ for **every** target. On the signs of FLAT this is $o(I)$ at ratios approaching any prescribed achieved ratio. The one-entry filter always gives zero log cost. This argument also covers selecting the best bound across a family or mixing the bounds with nonnegative weights summing to one. It concerns the precise quadratic estimate in (1).

A different test would have to use more information. For example the gap over just those assignment patterns occurring among the translates of $f$ can be larger. Unrestricted use of that gap admits a circular choice. For $m_y=(-1)^{s\cdot y}$ and $p_s>0$ the actual magnitude of $g$ is the constant $2^n\sqrt{p_s}$, and inserting that exact gap returns $\sqrt{p_s}$ on the right. A useful intermediate argument would have to estimate the gap or the cancellation independently.
