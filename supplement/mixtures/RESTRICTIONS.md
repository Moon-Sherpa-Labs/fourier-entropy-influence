# Averaging independent restrictions and retaining the label information

Use nats. A sign on a fair binary cube has probability law $p(S)=\widehat f(S)^2$, entropy $H$, and total influence $I=\sum_S |S|p(S)$. Directional influences $\mu_i$ are flip probabilities. Let $m$ be a positive integer. Choose a set $A$ of free positions, keeping each position independently with probability $t$. Given $A$, take $m$ independent uniform assignments of its complement. The signs $g_j$ on $A$ so obtained have spectra $p_j$. Put
$$
      P=\frac1m\sum_j p_j,\qquad F_m(t)=\mathbb E H(P),\qquad
      D(P)=H(P)-\sum_{i\in A} H_P(S_i\mid S_{A\setminus i})\ge0.
$$
The expectation includes the sampled assignments. The entropy is computed on the average of their squared laws. This extends the [single-restriction identity](../splitting/FLOW.md). The identity below contains a boundary term which is zero only in special cases.

## 1. The one-direction loss

At $i\in A$, group labels in pairs $T,T+i$ for $T\subseteq A\setminus i$. Use
$$
  a_j=\widehat g_j(T),\quad b_j=\widehat g_j(T+i),\quad
  w_j=a_j^2+b_j^2,\quad c_j=2a_j b_j/w_j,\quad
  w=\frac1m\sum_j w_j,\quad r_j=\frac{w_j}{mw}.
$$
Skip a pair if $w=0$ and put $c_j=0$ for zero $w_j$. Thus $r_j$ is the posterior probability of row $j$ given the label with the bit $i$ erased, for a uniform initial row followed by its Fourier sample. Define
$$
 \psi(z)=\ln2-h((1+z)/2),\qquad
 U_m=\sum_{i\in A,T} w\,\mathbb E_\epsilon
                     \psi\left(\sum_j r_j\epsilon_j c_j\right)
$$
with independent fair signs $\epsilon_j$ and binary entropy $h$. On fixing bit $i$ in each row, the new probability at $T$ is
$w(1+\sum_j r_j\epsilon_j c_j)$. Its mean is $w$. The full entropy loss averaged over the fixes is therefore
$$
            H_P(S_i\mid S_{A\setminus i})+
              \sum_T w\,\mathbb E_\epsilon\psi(\sum_j r_j\epsilon_j c_j).
$$
Indeed the signed sum is symmetric, so the mean of $(1+z)\ln(1+z)$ equals the mean of $\psi(z)$. Zero amplitudes after cancellation are allowed.

## 2. A posterior probability multiplying each loss

For all probability vectors $r$ and $|c_j|\le1$,
$$
       \frac12\sum_j r_j^2 c_j^2\le
       \mathbb E_\epsilon\psi(\sum_j r_j\epsilon_j c_j)
                     \le\sum_j r_j^2\psi(c_j).                     \tag{1}
$$
To prove this, for each real $p\ge2$,
$$
              \mathbb E_\epsilon|\sum_j r_j\epsilon_j c_j|^p
                       \le\sum_j r_j^2 |c_j|^p .                   \tag{2}
$$
The linear map on the left before taking the power has norm one from $L^2(r_j^2)$ to probability $L^2$ by orthogonality. Its $L^\infty$ norm is at most one since $\sum r_j=1$. For completeness take $2<p<\infty$, normalize the input by $\sum r_j^2|c_j|^p=1$ and a real dual test $d$ by $\mathbb E|d|^{p'}=1$, $p'=p/(p-1)$. Omit zero terms. Test the linear map on entries $\operatorname{sgn}(c_j)|c_j|^{pz/2}$ against $\operatorname{sgn}(d)|d|^{p'(1-z/2)}$ with the bilinear pairing. The scalar analytic function has modulus at most one on $\Re z=0$ by the infinity bound and on $\Re z=1$ by the square bound. The strip inequality as in [FRAME §1](../capped/FRAME.md) yields the desired test at $z=2/p$. This proves (2). Pairwise orthogonality in the probability space suffices for (2).

Now $\psi(z)=\sum_{l\ge1} z^{2l}/[2l(2l-1)]$ for $|z|\le1$ by integration of $\operatorname{atanh}$ and convergence at the endpoints. Keep the first term for the lower bound and apply (2) to every term for the upper bound. This proves (1). In particular
$$
 \boxed{\quad
 U_m\le \frac1m\sum_{i,T,j} r_j w_j\psi(c_j)
                 \le\frac2m\sum_{i,T,j}r_j\min(a_j^2,b_j^2).\quad} \tag{3}
$$
The second step uses $\psi(z)\le1-\sqrt{1-z^2}$, obtained by integrating $\operatorname{atanh}z\le z/\sqrt{1-z^2}$ for $0\le z<1$. The factor $r_j$ in (3) is important. When all the pair masses are equal it is $1/m$. When their supports are disjoint across rows it is one on every contributing row, and the first inequality is an equality.

Another version uses the overlap of **two** posterior vectors. If $A_0=\sum a_j^2$ and $A_1=\sum b_j^2$ are both positive let $u=A_1/(A_0+A_1)$ and $\Lambda=\sum_j(a_j^2/A_0)(b_j^2/A_1)$. The signed sum in (1) has absolute value at most $2\sqrt{u(1-u)}$ by Cauchy–Schwarz and second moment $4u(1-u)\Lambda$. Since $\psi(z)/z^2$ is increasing in $|z|$ by its series, its mean cost is at most $\Lambda\psi(2\sqrt{u(1-u)})$. With a zero sum the cost is zero. One may take the better upper bound in each pair.

## 3. Integration with the correct one-bit term

Differentiating the independent free-set weights as a multilinear polynomial gives
$$
        t F_m'(t)-F_m(t)=\mathbb E[U_m-D(P)].
$$
Indeed the outside assignments of each of the $m$ rows remain independent uniform after the new independent fixes. Multiplying the derivative by $t$ sums over the included positions. This justifies the signs of the two terms. At $t=0$ the function is zero. For a one-position free set $\{i\}$ each restricted sign is a constant or a character up to sign, so $P$ has mass $K_i/m$ at the singleton for $K_i\sim\operatorname{Bin}(m,\mu_i)$. Thus
$$
 \boxed{\quad
 H(f)=\sum_i\mathbb E h(K_i/m)
             +\int_0^1\frac{\mathbb E[U_m-D(P)]}{t^2}\,dt .\quad} \tag{4}
$$
At $t=1$ every row is the original table. The integral is finite since both integrand numerators vanish on free sets of cardinality below two. The first term is bounded by $(1+\ln m)I$, using $h(x)\le x\ln(e/x)$ and $x\ge1/m$ on the positive grid. At $m=1$ that term is exactly zero.

Define, for a label $S$ sampled from a uniform row $j$, $r_j(S-i)$ as above. The following is a sufficient estimate for FEI, without dividing by a random influence. Write
$$
 A_m(t)=\mathbb E\!\left[
    \mathbf1_{\{|A|\ge2\}}\sum_{i\in S}r_j(S-i)\right].
$$
Then (3)–(4) give $H(f)\le (1+\ln m)I+2\int_0^1 A_m(t)t^{-2}\,dt$. A linear bound on the integral for one fixed $m$ would suffice. [The product obstruction](PRODUCTS.md) shows why that positive-only approach fails even on signs with bounded ratio. The term $D(P)$ must be retained for such examples or the averaging scheme changed.

## 4. A check on the choice of the row count

For any $0<t\le1$ and the same function $f$, concavity of entropy and a row index with entropy $\ln m$ give
$$
       0\le F_m(t)-F_1(t)\le\ln m .
$$
Thus one can work with $m$ only above the cutoff $t$ at an extra upper-bound cost of $\ln(m)/t$ relative to $F_1(t)/t$. This observation makes no promise of a net improvement. As the row count tends to infinity in fixed dimension the integral cannot simply be set to zero. The positive term vanishes by averaging, but the negative term gives the difference between full entropy and the sum of the marginal entropies. The proof follows from the law of large numbers on each of the finitely many free sets, the zero property of both terms below size two, and boundedness in fixed dimension.
