# Ordinary phases with an error independent of edge energy

In the ordinary case of [PHASES](PHASES.md) one can remove the factor $R$ from the error. On every finite cube,
$$
            \boxed{\quad |F_h-L_h|\le64 M,\quad
                 M=\tfrac12\mathbb E|h(X)-h(X')| .\quad}          \tag{1}
$$
Here $X,X'$ are independent. The proof uses no edge structure. The same assertion holds for the analogous sums over any orthonormal basis of a finite probability space containing the constant function one. Only the sum of nonempty terms, with that constant omitted, requires the transform argument.

Translate the height to have median zero. Both costs and $M$ are translation invariant. Then $\mathbb E|h|\le2M$ since a median minimizes the expected absolute deviation and one may compare to every fixed $h(X')$ and average. Omit the constant case. For nonempty labels use
$$
 a_S(y)=\widehat{\mathbf1_{\{h>y\}}}(S),\qquad
 b_S(t)=\widehat{e^{ith}}(S),\qquad
 B_S(t)=\mathcal F a_S(t)=b_S(t)/(it\sqrt{2\pi}).
$$
The densities $|B_S|^2 dt$ and $|b_S|^2\nu(dt)$ agree for $\nu(dt)=dt/(2\pi t^2)$.

## 1. Comparing the two scale indices while retaining labels

Use integer bins $Y_i=\{2^i\le |y|<2^{i+1}\}$ and $T_j=\{2^j\le1/|t|<2^{j+1}\}$. Let
$$
  p_{Si}=\int_{Y_i}|a_S|^2\,dy,\quad
  q_{Sj}=\int_{T_j}|B_S|^2\,dt,\quad
  c_{Sij}=\Re\int_{T_j}\mathcal F(\mathbf1_{Y_i}a_S)\overline{B_S}\,dt.
$$
The first two arrays each have total mass $M$. Both have finite first absolute moments in the indices. The level support is bounded and the amplitudes are bounded near zero. The transforms are bounded near zero and $O(1/|t|)$ at infinity. This gives geometric tails in the indices for each fixed table. The real array $c$ can have negative entries. Its row and column sums are respectively $p_{Si}$ and $q_{Sj}$ by Plancherel and linearity. Here are absolute convergence bounds.

For $j=i+d$, $d\ge0$, Cauchy–Schwarz in the integral kernel gives
$$
  \|\mathbf1_{T_j}\mathcal F(\mathbf1_{Y_i}a_S)\|_2^2
     \le |Y_i||T_j| p_{Si}/(2\pi) = 2^{-d}p_{Si}/\pi .
$$
The measures here are Lebesgue, with $|T_j|=2^{-j}$. For $j=i-d$, $d>0$, use Parseval in the original spatial basis. Subtract $\mathbf1_{\{0>y\}}$ from $\mathbf1_{\{h>y\}}$, which leaves every nonempty coefficient unchanged. For each vertex the resulting function on $Y_i$ is up to sign an interval indicator, empty unless $|h|\ge2^i$. Its real-line transform is bounded in magnitude by $2/(|t|\sqrt{2\pi})$. Thus
$$
 \sum_S\|\mathbf1_{T_j}\mathcal F(\mathbf1_{Y_i}a_S)\|_2^2
                   \le(4/\pi)2^j\Pr(|h|\ge2^i).
$$
Here and through §2, sums over $S$ omit the constant. Since
$\sum_i2^i\Pr(|h|\ge2^i)\le2\mathbb E|h|\le4M$, Cauchy–Schwarz against the second factor of $c$ along each diagonal yields
$$
 \sum_{S,i}|c_{S,i,i+d}|\le2^{-d/2} M\quad(d\ge0),\qquad
 \sum_{S,i}|c_{S,i,i-d}|\le(4/\sqrt\pi)2^{-d/2} M\quad(d>0).
$$
In particular $\sum_{Sij}|i-j|\,|c_{Sij}|\le30M$ by summing the geometric first moment $4+3\sqrt2$.

To obtain a genuine coupling, on each label of positive mass couple the two normalized index distributions by their increasing quantiles. For any integer boundary $k$ the crossing mass equals the absolute difference of the two cumulative masses through $k$, since both lower tails are initial intervals of the common quantile variable. In the signed array this difference is the signed net mass crossing $k$, hence bounded by the sum of absolute crossing entries. Summing over boundaries and labels and dividing by $M$ gives a joint probability law of $(S,i,j)$ with
$$
                 \mathbb E|i-j|\le30 .
$$
Consequently $|H(S,i)-H(S,j)|\le H(i-j)\le\ln3+30\ln2$, by the chain rule and comparison with $2^{-|k|}/3$. These entropies are finite by the moment bounds. In particular the argument never takes an entropy of the signed array.

## 2. The lost entropy inside a bin

Replace a squared amplitude inside each bin, separately at each label, by its mean with respect to $dy$ or $\nu(dt)$. The entropy cost increases by a nonnegative quantity, the sum of mass times relative entropy against the uniform probability in each bin with respect to that measure. Denote the two increases by $D_Y,D_T$. We show
$$
          D_Y\le(8+\ln2)M,\qquad D_T\le(40/\pi+\ln2)M.            \tag{2}
$$
First separate the two signs of each bin, costing at most $M\ln2$ on either side by the two-cell relative entropy. Next take successive equal-measure binary subdivisions. For equal halves with squared-amplitude means $u,v$, the increase in the integral of $x\ln x$ when replacing the parent average by these child averages, divided by parent measure, is at most
$$
     \frac{(u-v)^2}{2(u+v)}\le(\sqrt u-\sqrt v)^2 .
$$
Use $\ln x\le x-1$ and zero at $u=v=0$. By the reverse triangle inequality in $L^2$, this last expression is at most the mean squared amplitude difference between corresponding points of the two halves. Sum over labels using Parseval. Subdivisions converge to the original density on each bin except possibly at its finitely many jumps. Bounded convergence on that bin and nonnegativity of all increments justify summing over levels and bins.

For $Y_i$, after the sign split, at subdivision depth $r\ge0$ each parent has length $2^{i-r}$. Its two indicator values can differ only when $h$ lies in the parent. Summing the resulting bounds over disjoint parents gives at most $2^{i-r}\Pr(|h|\ge2^i)$ for that depth and index. Use half-open parent intervals so atoms at shared endpoints are charged at most once. Summing in $r,i$ costs at most $8M$.

For $T_j$ use $z=1/|t|$, under which the measure on either sign is $dz/(2\pi)$. At depth $r$, paired points in the same parent differ in $t$ by at most $2^{-j-r}$. Thus the total charge for that depth and bin is at most
$$
      (2^j/\pi)\mathbb E\min(4,2^{-2j-2r}|h|^2)
$$
by the difference of two unit complex exponentials. For $a>0$,
$\sum_j2^j\min(4,2^{-2j}a^2)\le10a$ by splitting at $2^j=a$ and summing two geometric series. Zero is immediate. Use $a=2^{-r}|h|$ and sum in $r$ to get the second part of (2).

## 3. Combining the terms

The bin reference measures are $2^{i+1}$ and $2^j/\pi$. Hence with the coupling of §1,
$$
 \begin{aligned}
 L_h^+&=M[H(S,i)-\ln M+\mathbb E(i+1)\ln2]-D_Y,\\
 F_h^+&=M[H(S,j)-\ln M+\mathbb E j\ln2-\ln\pi]-D_T .
 \end{aligned}
$$
The absolute difference divided by $M$ is at most
$\ln3+60\ln2+\ln(2\pi)+40/\pi+\ln2$. Restoring the empty terms adds at most two by [PHASES §4](PHASES.md). Using $\ln2<.7$, $\ln3<1.1$, $\ln(2\pi)<2$ and $\pi>3$ proves (1).

For $m$ independent copies [the additive limit](ADDITIVE.md) therefore has the explicit error
$$
       |L_{h^{[m]}}/m-F_h|\le64\sqrt{\operatorname{Var}(h)/(2m)} .
$$
The error is small when summed heights fluctuate little on the energy scale. An upper bound on the actual phase entropy per unit energy is still required for universal FEI.
