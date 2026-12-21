# Smaller moments required even after changing the sign

Use expectation-normalized Walsh coefficients of signs on the same binary cube and natural logs. Suppose a family $\Gamma$ of labels of $f$ satisfies
$$
   p_f(\Gamma)\ge1-\epsilon,\qquad
        k\le |s|\le D,\quad p_f(s)\le e^{-L}\qquad(s\in\Gamma)
$$
with integer $1\le k\le D$. Let $g$ be **any** sign with $\gamma=|\mathbb E fg|-\sqrt\epsilon>0$. Write $B$ for its random Walsh label and $M_k(g)=\mathbb E\binom{|B|}k$. For each integer $j\ge2$ put $\beta=2-1/j$, $a=(\beta-1)/\beta$. Then
$$
\boxed{\displaystyle
 \ln M_k(g)\ \ge\
 a\,\frac{k}{D}\left(L-2\ln(1/\gamma)-\ln(D-k+1)\right)
 -\frac{2\ln(1/\gamma)+(D-k)\ln(2j-1)
           +(1-1/j)(k-1)\ln4}{\beta}.}                           \tag{1}
$$
This estimate works at any order from one up to the minimum degree in the window. The right side may be negative. It uses both signs through correlation, and the spacing property of $g$ through its full derivatives.

## 1. Passing the high entropy through correlation

Set $c=\sum_{s\in\Gamma}|\widehat f(s)\widehat g(s)|$. Parseval and Cauchy–Schwarz on the omitted part give $c\ge\gamma$. Draw a label on $\Gamma$ with probabilities $\xi_s=|\widehat f(s)\widehat g(s)|/c$. Then
$$
            H(\xi)\ge L-2\ln(1/\gamma),\qquad
            D_{\rm KL}(\xi\Vert p_g)\le2\ln(1/\gamma).
$$
Indeed $\sum_s\xi_s^2\le e^{-L}/c^2$ and $\sum_{s:\xi_s>0}\xi_s^2/p_g(s)\le 1/c^2$. Apply Jensen to the logarithms.

Select a uniform $k$-subset $T$ of the drawn label, with resulting law $u$. By conditioning first on its degree and using [the ordered-subset inequality](MOMENT.md) at each degree,
$$
     H(u)\ge(k/D)\big[H(\xi)-\ln(D-k+1)\big].
$$
Use the same stochastic map on $p_g$, adding a separate erasure output for degrees outside $[k,D]$. Denote its probabilities on $k$-subsets by $w_T$. The distribution $\xi$ never erases. Thus
$$
 \mathbb E_u\ln(1/w_T)\le H(u)+2\ln(1/\gamma),\qquad
 w_T\le r_T^*:=\Pr(T\subseteq B,\ |B|\le D)
$$
by data processing and the definition of the map. This permits $p_g$ to have substantial mass on labels absent from $p_f$.

## 2. Using the lattice before projecting

For $r_T=\Pr(T\subseteq B)$ let $G=\mathbb E_{x_T}g\chi_T$ on the complementary cube. The norm squared of $G$ is $r_T$, and the projection of $G$ on degrees up to $D-k$ has squared norm $r_T^*$. The full derivative is supported on a fraction at most $4^{k-1}r_T$ by integer spacing.

A polynomial $P$ of degree at most $l$ obeys $\|P\|_{2j}\le(2j-1)^{l/2}\|P\|_2$. Split $P=A+x B'$ in one sign. The even-power expansion and Hölder give
$\|P\|_{2j}^2\le\|A\|_{2j}^2+(2j-1)\|B'\|_{2j}^2$ using
$\binom{2j}{2b}\le\binom jb(2j-1)^b$. Indeed the ratio of binomial coefficients increases from its value at $b-1$ by the factor $(2j-2b+1)/(2b-1)\le2j-1$. Induct on the number of variables, using degree at most $l-1$ for $B'$ and handling constants directly.

Apply Cauchy–Schwarz between $G$ and its normalized low-degree projection, then Hölder restricted to the support of $G$. This gives
$$
           r_T^*\le (2j-1)^{D-k}4^{(1-1/j)(k-1)} r_T^\beta .      \tag{2}
$$
It is immediate for a zero projection. The estimate is strongest here when $r_T$ is small.

Now $H(u)\le\ln M_k(g)+\mathbb E_u\ln(1/r_T)$ by comparing $u$ with the probability $r_T/M_k(g)$ on $k$-sets. Use $w_T\le r_T^*$ and (2) to bound the expectation by
$$
 \frac{H(u)+2\ln(1/\gamma)+(D-k)\ln(2j-1)
                 +(1-1/j)(k-1)\ln4}{\beta}.
$$
Rearranging proves (1).

## 3. A necessary small-order tail under failure of FEI

Suppose a sequence of signs has the stated windows with
$L\to\infty$, $D\to\infty$, minimum window size $(1-o(1))D$, and
$R=L/D\to\infty$ with $R=o(D)$. The window mass error tends to zero. In (1) allow all $g$ with $|\mathbb E fg|\ge\rho_0$ for any fixed $0<\rho_0\le1$. Choose
$$
                 k=\lceil12D/R\rceil,\qquad j=2 .
$$
Then $k\to\infty$, $k=o(D)$, and uniformly in those $g$,
$$
 \begin{aligned}
      \ln M_k(g)&\ge(4-\tfrac23\ln3-o(1))D,\\
      \ln\left(\frac{\||B|\|_k}{D}\right)
          &\ge \left(\frac13-\frac{\ln3}{18}-o(1)\right)R .
 \end{aligned}                                                   \tag{3}
$$
Here $\||B|\|_k=(\mathbb E|B|^k)^{1/k}$. Use $\binom{b}k\le(e b/k)^k$, $D/k\sim R/12$ and $\ln R=o(R)$. The loss from $\ln(1/\gamma)$ is bounded independently of $g$.

More generally, at any order $k\le\min_{s\in\Gamma}|s|$ with $kR/D\to\infty$ the coefficient on the right of the second inequality becomes $1/2-o(1)$. Choose $j\to\infty$ with $\ln j=o(kR/D)$ in (1). Then $\ln(k/D)\ge-\ln R$ eventually, and all errors divided by $kR$ vanish.

If the universal ratio is infinite, the preceding window conditions hold on an appropriate sequence from [the parity reduction](../spacings/PARITY.md). There $D=\lfloor I+w\rfloor$, $w=L^{4/5}$ and $I/L\to0$. The [unconditional lower estimate](../spacings/UPPER.md) on $I$ gives $w=o(I)$ and $R=O(\ln L)=o(D)$. Thus (3) would hold even for every sign obtained by changing the window sign on any fixed fraction below one half of its inputs. For the original sign, a single full-parity coefficient of squared magnitude $e^{-L}$ can already contribute $e^{-L}\binom nk$ to the factorial moment, an extremely large number here. The estimates require large moments on **all** correlated replacements, including those that remove an engineered parity branch. See [the previous bound](../spacings/EDITS.md) for comparison at the full window scale.

To rule out such a sequence it would suffice to find, on each of its cubes, a sign with correlation bounded below by a fixed positive number and $\ln(\||B|\|_k/D)=o(R)$ at the indicated order. Neither its existence nor a counterexample to FEI follows from (1).
