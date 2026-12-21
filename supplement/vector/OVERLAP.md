# A counterexample to the proposed asymmetric coordinate test

**Proposed test.** Suppose that every nonconstant sign has at least one relevant coordinate with $\sum_T|a_T|^{1/2}|b_T|^{3/2}\le K I_i$ for an absolute $K$. Here $a_T=\widehat f(T)$, $b_T=\widehat f(T\cup\{i\})$ and $T$ ranges over sets avoiding $i$. Its implication for FEI is valid. The premise fails on **every coordinate simultaneously** along the following family, which itself has bounded $H/I$.

In fact for every nonnegative function $\Psi$ with $\Psi(u)/\log u\to\infty$ as $u\to\infty$, the family satisfies
$$
 \min_{i:I_i>0}\ \frac{1}{I_i}
 \sum_{T:b_T\ne0} b_T^2\Psi(|a_T/b_T|)\longrightarrow\infty .
 \tag{1}
$$
This includes $\Psi(u)=\sqrt u$. It does not rule out the logarithmic cost in the actual entropy calculation.

The earlier [power-bound example](../upper/APPROACHES.md) already disproves analogous aggregate power estimates by a single lookup table with some expensive coordinates. The construction here addresses the minimum over all coordinates directly.

## A cyclic family of lookup tables

Take an even integer $m\ge6$, $N=2^m$, $w=2m+1$. There are $N$ groups indexed modulo $N$, each containing $w$ independent uniform bits in the order
$$
          (t_j,s_j,u_j)\in\{0,1\}^{m}\times\{0,1\}\times\{0,1\}^{m}.
$$
Call group $j$ active if $t_j=0$. Let $E_j$ be the event that $j$ alone is active. It has probability $p=\kappa/N$ where $\kappa=(1-1/N)^{N-1}>1/4$ (use $(1+1/(N-1))^{N-1}\le e$).

Set $f=+1$ unless exactly one group is active. On $E_j$ output
$$
 f=\begin{cases}
 g(u_j)=(-1)^{u_{j,1}u_{j,2}+\cdots+u_{j,m-1}u_{j,m}} & s_j=0,\\
 Y_{j,u_j} & s_j=1 .
 \end{cases}
$$
Interpret $u_j$ as an integer from $0$ to $N-1$. Set $Y_{j,0}=1$. For $1\le r<N$, $Y_{j,r}$ is $(-1)$ raised to the bit at zero-based position $(r-1)\bmod w$ in group $j+r$. Distinct nonzero addresses use distinct external groups. Every bit $i$ is read at one address in each of at least $\lfloor(N-1)/w\rfloor\ge N/(2w)$ different modes $j$. Indeed the offset $r$ determines the unique starting group for a given target group. The last bound uses $N\ge2(w+1)$.

The Walsh coefficients of $g$ all have magnitude $1/\sqrt N$ by multiplication of the two-bit table $(1,1,1,-1)$. On $E_j$ other groups are independent, with $t_h$ uniform on nonzero strings. Hence $\nu_r=\mathbb E[Y_{j,r}\mid E_j]$ is either 0 or $-1/(N-1)$ for $r\ne0$, and $\nu_0=1$.

## Neighboring Fourier coefficients

Fix a bit $i$ read at offset $r\ne0$ in mode $j$. For $T$ a subset of the $m$ bits of $u_j$ of cardinality at least two, and $U$ any subset of the bits of $t_j$, take the adjacent pair of frequencies $T\cup U$ and $T\cup U\cup\{i\}$. Write their coefficients $a,b$. The expansion $f=1+\sum_h\mathbf1_{E_h}(f|_{E_h}-1)$ shows that only mode $j$ contributes. For $h\ne j$ the mode for each fixed address depends on at most one of the bits of $u_j$, and $i$ lies outside group $j$. Averaging against the character of $T$ kills these terms. The character of $U$ equals one on $E_j$. We obtain
$$
 a=\frac p2\left(\widehat g(T)+\frac1N\sum_{q=0}^{N-1}\chi_T(q)\nu_q\right),\qquad
 b=\nu_r a+\frac{p}{2N}\chi_T(r)(1-\nu_r^2).
 \tag{2}
$$
The second equality uses conditional independence of all distinct lookup values on $E_j$. It includes the case when the target itself is a trigger bit.

The error in the parentheses for $a$ is at most $2/N$. For $N\ge64$ this gives
$$
 \frac{p}{4\sqrt N}\le |a|\le \frac{p}{\sqrt N},\qquad
 \frac{p}{4N}\le |b|\le\frac{p}{N}.
 \tag{3}
$$
For example, in the second inequality the relative perturbation to $p/(2N)$ is at most $1/(N-1)^2+2\sqrt N/(N-1)<1/2$. The number of pairs shown per reading mode is $N(N-1-m)\ge N^2/2$. The pairs for different reading modes are disjoint since their smaller labels are nonempty subsets of different groups.

Changing a bit in group $h$ can affect $f$ if the activity of that group toggles, if $E_h$ holds, or if another sole active group reads the bit. The three probabilities are at most $2/N$, $p$, and $(N-1)p/(2N)$ respectively. For the last bound each mode has at most one such address. Thus every coordinate satisfies $0<I_i\le4/N$, with positivity from (3).

It follows that for **each** $i$,
$$
 \begin{split}
 \sum_{T:\, b_T\ne0,\ |a_T/b_T|\ge\sqrt N/4} b_T^2
 &\ge \frac{N}{2w}\cdot\frac{N^2}{2}\cdot\frac{p^2}{16N^2}
 \ \ge\ \frac{1}{1024 w N},\\
 \frac{1}{I_i}\sum_T|a_T|^{1/2}|b_T|^{3/2}
 &\ge\frac{N^{1/4}}{8192 w}.
 \end{split}
$$
The first line proves (1), since $\log(\sqrt N/4)$ grows proportionally to $w$. No step replaces a minimum over coordinates by an average.

## A direct bound on the Boolean ratio

Let $S$ be a random spectral label drawn with probabilities $\widehat f^2$ and $S_h$ its part in group $h$. Let $X^{(h)}$ resample that whole group independently. Parseval after averaging over the group gives
$$
 d_h=\Pr[S_h\ne\emptyset]=2\Pr[f(X)\ne f(X^{(h)})].
$$
The old or new group is active with probability at most $2/N$. If both are inactive, a change requires a unique external active group reading that group, of probability at most $(N-1)p/(2N)$, using the original input. Thus $d_h\le6/N$. Subadditivity of entropy and the size of the alphabet give
$$
 H(f)\le\sum_h [h_2(d_h)+w d_h]
 \le 6(\log_2(eN/6)+w) \le 18m
$$
where the last inequality uses $2e<6$. For each bit of $u_j$ the event $E_j,s_j=0$ has probability $p/2$ and the bit flip changes $g$ with conditional probability $1/2$. Consequently $I(f)\ge Nm p/4>m/16$ and
$$
                         H(f)<288 I(f).
$$
The construction defeats a proposed sufficient test while keeping the actual FEI ratios bounded.

## Consequence for the next step

For each $i$, the true missing-bit entropy is
$$
 H(S_i\mid S_{-i})=\sum_T\left[b_T^2\log_2(1+a_T^2/b_T^2)
                    +a_T^2\log_2(1+b_T^2/a_T^2)\right].
$$
A term with zero prefactor is taken as zero, including when both coefficients vanish. The second term sums to at most $I_i/\ln 2$. The first is logarithmic in the large ratio. Replacing it by any uniformly superlogarithmic cost loses the possibility of a universal one-coordinate bound by (1). The logarithmic version remains unresolved here. See [the next reduction](LOG.md) for a way to test it using whole functions.
