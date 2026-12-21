# A limit on prescribed price families, even for adaptive choice of coefficients

The following is an obstruction to a proof method. The high-entropy comparison laws are arbitrary probabilities, with no claim of Boolean realizability. All logs are natural. See [PRICES](PRICES.md) for the link to the matrix certificates.

## 1. Statement

For each $n$ fix a list of $J_n\ge1$ linear spaces of real functions of the $n$-bit spectral label, each of dimension at most $D_n$. Suppose
$$
                  \ln(2+D_n+\ln J_n)=o(n).                       \tag{1}
$$
They may be chosen with complete knowledge of the dimension. They must be specified **before** the sign is chosen. They may include arbitrary real features with no bound on their values. Then for every sufficiently large $n$ there is a balanced Boolean sign $f$ with spectrum $P$ and influence $I$ such that
$$
 \max_i I_i\longrightarrow0,\qquad H(P)/I\longrightarrow0,
$$
and for **each** listed space $\mathcal B$ there is a law $Q_{\mathcal B}$ with
$$
 \mathbb E_{Q_{\mathcal B}} b=\mathbb E_P b\quad(b\in\mathcal B),
 \qquad H(Q_{\mathcal B})/I=\ln(en/I)+o(1)\longrightarrow\infty.   \tag{2}
$$
The error is uniform over the list. One can include every individual influence and the full degree law in each space. The comparison law can change when the space changes. Any **single price** from the union can be chosen after seeing $f$, with the entire log normalization computed exactly. Still
$\mathbb E_P b+\ln\sum e^{-b_s}\ge H(Q_{\mathcal B})$ for that price by the entropy comparison. With one space, even nonlinear use of the specified expectations to upper-bound entropy for **all** matching laws has the same limitation. No conclusion is drawn for estimators that also enforce Boolean constraints.

We use the address construction of [the translation obstruction](../walkprices/EXAMPLE.md) with a different sample size, a different comparison and **exact** moment matching for a prescribed space. We do not impose the simultaneous one-sided tests on every translation from that example.

## 2. A sampling lemma

On $M$ points with uniform law $U$ consider $J$ spaces of dimension at most $d$, and $m$ independent uniform draws with empirical law $A$. Except on an event of probability at most
$$
              J(M+1)^{d+1}\exp(-2m\epsilon^2),                     \tag{3}
$$
every function $g$ in any space and every real $a$ satisfy
$$
                 A(g>a)\le U(g>a)+\epsilon .
$$
Indeed the possible strict superlevel sets in one space number at most $(M+1)^{d+1}$. Write the coefficient vector and threshold as at most $d+1$ real parameters. Raising the threshold slightly preserves a given strict set and removes ties. The $M$ boundary hyperplanes cut the parameter space into at most $\sum_{j=0}^{d+1}\binom Mj$ regions. Inserting a hyperplane adds at most the number cut out on it in one dimension less, giving the sum by induction, with coincident or redundant planes omitted. This sum is at most the displayed power by counting subsets as sorted tuples padded with zeros. For a fixed set the centered membership bit has log moment generating function at most $t^2/8$ by value and slope zero at zero and second derivative a tilted Bernoulli variance at most $1/4$. Apply the exponential Markov inequality at $t=4\epsilon$ to the sum, then take the union bound. The probability of any repeated draw is at most $m^2/(2M)$, separately.

For $0<\epsilon<1$ on the good event, **for each space** there is a probability law $Q$ matching the empirical expectations of all its functions, with
$$
                     H(Q)\ge (1-\epsilon)\ln((1-\epsilon)M).      \tag{4}
$$
To prove this, let $\mathcal Q$ consist of all $U-W+\epsilon R$, where $0\le W\le U$ has mass $\epsilon$ and $R$ is any probability. This is compact and convex. For each direction $g$ remove the bottom $\epsilon$ of $U$ in $g$-order, splitting ties as needed, and put it at a maximum. The resulting upper tails are $\min(1,U(g>a)+\epsilon)$ below the maximum and zero above or at it. Thus $\mathbb E_A g\le\max_{Q\in\mathcal Q}\mathbb E_Q g$, by integrating from the minimum to the maximum. Separation of the linear image of $\mathcal Q$ in basis expectation coordinates gives one $Q$ matching **all** directions in the space. A point outside this compact convex image would have a strictly separating linear functional. Finally $(U-W)/(1-\epsilon)$ has atoms at most $1/((1-\epsilon)M)$, proving (4) by entropy concavity. A separate choice of the removed mass for each direction alone would not establish simultaneous matching without this separation step.

## 3. Realizing the sample on the cube

Add the constant, $n$ individual bits and every degree indicator to each space and let $d=D_n+2n+2$. Use
$$
 \begin{split}
 r&=\lceil\log_2(n^8(2+d+\ln J_n))\rceil,\qquad m=2^r,\qquad
 t=\ln(n/r),\\
 \ell&=2\lfloor t\rfloor+1,\qquad k=\lceil r t^3\rceil,\qquad
 n_x=n-r\ell,\qquad M=\binom{n_x}k .
 \end{split}
$$
For sufficiently large $n$ we have $r=o(n)$ by (1), $t\to\infty$, $r\ell=o(n)$, $k=o(n)$ and $k/r\to\infty$. In particular $1\le k<n_x/2$, and $\ln M\ge k\ln(n_x/k)\gg r$, so the repeated-draw bound tends to zero. Here $\gg r$ means the ratio to $r$ tends to infinity. Also $\ln(M+1)\le(n+1)\ln2$, so (3) tends to zero at $\epsilon=n^{-2}$.

Use $r$ independent blocks of $\ell$ address bits with majority outputs $Y_j$ and write $a$ for the address input. For a choice of distinct $k$-subsets $T_y$ of the $n_x$ data sites indexed by $y\in\{0,1\}^r$, set
$$
                     f(x,a)=(-1)^{T_{Y(a)}\cdot x}.
$$
It is balanced since $k>0$. Writing $g_j=(-1)^{Y_j}$ and $p_{g_j}$ for its squared Walsh law, define
$$
 B=\bigotimes_{j=1}^r\left(\tfrac12\delta_0+\tfrac12 p_{g_j}\right).
$$
The spectrum of $f$ is **exactly** $A\otimes B$ where $A$ is the uniform empirical law of $T_y$. Transforming in the data first gives at each selected label the indicator of $Y=y$, since the labels are distinct. Each such indicator is a product of factors $(1\pm g_j)/2$ of squared norm $1/2$, with disjoint constant and nonconstant spectra in each factor. Thus its squared spectrum is $B/m$. In particular $B$ is fixed independently of the sample.

Apply §2 on the $M$ data labels to the spaces of functions
$g(T)=\mathbb E_{R\sim B} b(T,R)$ induced by the enlarged price spaces. Choose a good sample with all labels distinct. Each matched law from §2 tensored with $B$ gives the required $Q_{\mathcal B}$. In particular it has identical degree distribution and zero empty mass. Individual data influences are at most $k/n_x+\epsilon$ by the tail test on membership. Each address influence is half the pivotal probability of majority and tends to zero by $\binom{2j}j/4^j\le1/\sqrt{j+1}$ for $j=\lfloor t\rfloor$ (multiply $1-1/(2i)$ over $i=1,\ldots,j$ and use the harmonic sum).

We have $k\le I\le k+r\ell$ and $H(P)=r\ln2+H(B)\le(r+r\ell)\ln2=o(k)$. For the comparison laws use (4) and
$$
    k\ln(en_x/k)-k^2/n_x-1-\ln k \le \ln M \le k\ln(en_x/k).
$$
The lower bound follows from $\ln(1-j/n_x)\ge-2j/n_x$ for $0\le j<k$ and $\ln(k!)\le\int_1^k\ln u\,du+\ln k$. The upper bound uses the reverse integral comparison. Because $I/k=1+O(t^{-2})$ and $\ln(en/k)=O(t)$, the lower bound in (4) divided by $I$ is $\ln(en/I)+o(1)$. The ordinary counting upper bound $H(Q_{\mathcal B})\le n h(I/n)\le I\ln(en/I)$ gives (2).

## 4. What this excludes

* Take **one** space containing all degree indicators multiplied by all monomials in up to $j=j(n)=o(n)$ membership bits. Its dimension is at most $(n+1)\sum_{i\le j}\binom ni$, satisfying (1) by the binomial bound. The comparison matches the complete joint distribution on every $j$ sites together with total degree, including all probabilities of individual labels of size $\le j$. Nevertheless its excess entropy per unit influence is
$$
                  (1-o(1))\ln(n/(j+1)).
$$
Indeed the construction has $r=O((j+1)\ln(en/(j+1)))$ for this choice of dimension bound, including $j=0$. Hence $t\ge\ln(n/(j+1))-O(1+\ln\ln(en/(j+1)))$, and $\ln(en/I)=t-3\ln t+1+o(1)$. Use (2) and [PRICES (2)](PRICES.md) for the two directions. This gives a leading-order sharp obstruction for the indicated loss, without using any conjectured bound on $A_n$.
* The list can include all invertible binary linear changes of coordinates of such a space, since there are at most $2^{n^2}$ choices. This permits choosing the basis after seeing the sign. Separate laws may be required. Likewise one may choose a sparse linear combination out of a large prescribed dictionary whenever the list of its possible spans satisfies (1).
* Put $a=\ln(en/I)/4$, take $c_e=a$ on changing edges of the sign, $c_e=n^3$ elsewhere. Its Boolean test energy is $2a I$, $R(c)=I/(2a)+O(n^{-2})$. For any listed space, every feasible pair in [DUAL (2)](DUAL.md) with price in that space satisfies
$$
          \ln\sum_s e^{-b_s}\ \ge\ H(Q_{\mathcal B})-2aI .
$$
Indeed the diagonal term vanishes in trace against the sign matrix, and the price expectation is unchanged. Thus the best restricted dual value divided by $R$ is at least $(1-o(1))\ln^2(en/I)/4$, even with an unrestricted centered diagonal. But the **unrestricted** $D(c)/R(c)$ on these very weights is bounded, by [the triangular comparison](CHAIN.md) taking data first, then all address bits. For this comparison lower every address conductance to $a$. Each data direction has weight $a$ or $n^3$ determined solely by the address, and the reciprocal sum for the lowered weights is at most $(k+r\ell)/(2a)+O(n^{-2})=(1+o(1))R(c)$. Lowering weights can only increase $D$.

This obstruction permits arbitrary prices outside those spaces, including dependence on the entire graph. It gives no obstruction to the original FEI inequality itself. The actual entropy of the displayed signs is small.
