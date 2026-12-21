# Keeping the piece probabilities under Fourier interference

This finite-dimensional lemma gives a second, stronger route to the transport conclusion of [TRANSPORT](TRANSPORT.md). Logs in the statements are base two. The proof first uses natural logs on matrices.

## 1. An orthogonal sum

Let $v_j$ be orthonormal vectors with coordinates indexed by $s$, let $p_j>0$ sum to one, and let $v=\sum_j\sqrt{p_j}v_j$. Signs or complex phases may be included in the vectors. Put $q_j(s)=|v_j(s)|^2$ and $\sigma(s)=|v(s)|^2$. There exist probability distributions $r_j$, supported where $q_j>0$, with
$$
       \boxed{\qquad\sum_j p_j r_j=\sigma,\qquad
                   \sum_j p_j\,\mathrm{KL}_2(r_j\Vert q_j)\le H(p).\qquad}       \tag{1}
$$
Thus both marginals are kept. For two vectors $(1,1)/\sqrt2,(1,-1)/\sqrt2$ with equal weights the output is a single atom. Both conditional laws must put all mass there, so the cost equals one bit. Merely using $r_j=q_j$ would give a uniform output.

For real numbers $u_s$ write $A=\mathrm{diag}(e^{u_s})$, and let $V$ be the isometry with columns $v_j$. Put $a_j=\langle v_j,A v_j\rangle>0$. We have
$$
             V^*(\ln A)V\ \le\ \ln(V^* A V)\
                        \le\ \mathrm{diag}\big(\ln(a_j/p_j)\big).
$$
Indeed $(V^* A V+t\mathrm{Id})^{-1}\le V^*(A+t\mathrm{Id})^{-1}V$ for $t\ge0$ by restricting the variational formula for the inverse to the column space. Integrate as in [the matrix logarithm calculation](../lifting/TRANSFER.md). For the second inequality,
$$
     \left\|\sum_j x_j A^{1/2}v_j\right\|^2
              \le(\sum_j |x_j|\sqrt{a_j})^2\le\sum_j |x_j|^2a_j/p_j .
$$
Apply monotonicity of the matrix logarithm, given by the same inverse formula and integral. The quadratic form on $(\sqrt{p_j})$ yields
$$
 \sum_s\sigma(s)u_s-\sum_j p_j\ln\sum_s q_j(s)e^{u_s}
                              \le -\sum_j p_j\ln p_j .              \tag{2}
$$
For clarity, let $F(z)$ be the least summed relative entropy in natural units with output marginal $z$, infinite outside the feasible set. The allowed row simplices are compact, the cost is continuous on their product after omitting forbidden entries, and the constraints are linear. Thus $F$ is closed and convex, and finite minima are attained. Its convex conjugate is $\sum_j p_j\ln\sum_s q_j(s)e^{u_s}$ by optimizing each row, with maximizing weights proportional to $q_j(s)e^{u_s}$. The closed convex function is the supremum of its affine minorants by finite-dimensional separation. Equivalently $F(\sigma)$ is the supremum of the left side of (2), including on the boundary. This proves feasibility and (1). No positivity assumption on cross terms, exponential optimizer at a finite parameter or nonzero-mass assumption on all outputs is needed.

## 2. Masks and entropy of the residual

Use the actual pieces $B_j$ of [TRANSPORT §1](TRANSPORT.md) with probability $p_j$ under uniform $X\in A$. Define $v_j$ as the Walsh amplitude vector of their normalized indicators. Let $J_j$ be the specified coordinates, $m_j=|J_j|$ and $K$ the piece index. In the coupling of (1), draw $K\sim p$ then $S\sim r_K$. The marginal $S$ is precisely $\sigma_A$. Write $R=S\setminus J_K$ and $U=S\cap J_K$.

In row $j$ the reference law $q_j$ factors as uniform on the $m_j$ specified positions and a law $Q_j$ on the remaining positions. Consequently (1) gives
$$
 \mathbb E m_K-H(U\mid K,R)
      +\sum_j p_j\mathrm{KL}_2(\mathcal L(R\mid K=j)\Vert Q_j)
                                                           \le H(K).
                                                                    \tag{3}
$$
Both displayed losses are nonnegative. In particular,
$$
      \big|\, H(S)-\mathbb E m_K-H(R\mid K)\,\big|\le H(K).
                                                                    \tag{4}
$$
Indeed $H(S)=H(U\mid K,R)+H(R\mid K)+I(S;K)$. With (1) of TRANSPORT, $|B-H(R\mid K)|\le500(D+1)$ for $B=H(S)-b$. An upper bound on the residual entropy in this coupling would apply to the full spectrum. Equation (4) also shows the danger of treating such an estimate as free.

## 3. A stronger estimate for the Hamming distance

For each row and each $R$ with positive mass, reveal the bits of $U$ in a fixed order. At each step use a fresh uniform random number to set the next bit with its true conditional probability $a$. Use the same number to set the corresponding bit of $T$ with probability $1/2$. Then conditional on $K,R$, $T$ is uniform on subsets of $J_K$. The expected number of discrepancies in that step is $|a-1/2|$, whose square is at most $(\ln2)(1-h_2(a))/2$ by the binary entropy second derivative. By Cauchy–Schwarz and the chain rule,
$$
     \mathbb E|T\triangle U|
         \le \sqrt{\tfrac{\ln2}{2}\mathbb E m_K
                      [\mathbb E m_K-H(U\mid K,R)]}
         \le \sqrt{\tfrac{\ln2}{2}\mathbb E m_K\,H(K)} .
$$
With $\mathbb E|S|=(b+D)/2$ and $\mathbb E|T|=\mathbb E m_K/2$, we have
$$
 \mathbb E|S\triangle T|
  =\mathbb E(|S|-|T|)+2\mathbb E|T\setminus S|
  \le \frac{b+D-\mathbb E m_K}{2}
                   +\sqrt{2\ln2\,\mathbb E m_K\,H(K)}.              \tag{5}
$$
This strengthens (2) of TRANSPORT. In particular no extra concentration lemma for a random label is needed to get the transport statement. The [smaller bound on missed positions](MASKS.md) uses a different coupling and cannot simply be imposed on (3).

## 4. Why a direct recursion is unfinished

A conditional row $r_j$ may differ substantially from the actual spectrum of its piece. Large relative entropy cost is unnecessary to put appreciable weight on a very diffuse part of a law. For example on a set consisting of one distinguished point and $N$ others, take $Q$ to have mass $1-\delta$ at the point and the rest equally distributed, and $P$ with the analogous parameter $2\delta$, for fixed $0<\delta<1/2$. The divergence $\mathrm{KL}_2(P\Vert Q)$ is independent of $N$, while $H(P)-H(Q)=\delta\log_2 N+h_2(2\delta)-h_2(\delta)$. This is a probability example only. Also the total boundary of the cut pieces may exceed that of $A$. Thus (3) alone cannot justify applying a Boolean entropy estimate recursively with the original energy budget.
