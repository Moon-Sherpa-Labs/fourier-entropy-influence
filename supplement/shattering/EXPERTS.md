# Charging only the errors beyond the description scale

Fix any probability distribution $\pi$ on binary labels called centers. A center $c$ of positive mass has length parameter $b_c=1+\ln(1/\pi_c)$. For each label $s$ with $d=|s|\ge1$ define
$$
 \begin{split}
    e_c(s)&=\min(d,|s\triangle c|),\\
    V(s)&=2\min_{c:\pi_c>0}\left[
        e_c(s)\ln d+(d-e_c(s))\ln\min(d,b_c)\right],
                \qquad V(\emptyset)=0.
 \end{split}
$$
All logarithms are natural. The distribution is fixed across labels and can depend on the sign. Each label can use its own minimizing center.

**Theorem.** For every Boolean sign,
$$
      \boxed{\quad\sum_{s:p_s>0} p_s[\ln(1/p_s)-V(s)]_+
                                                \le 287 I .\quad}   \tag{1}
$$
The numerical remainder has not been optimized. For $M$ centers of equal weight use $b_c=1+\ln M$. The charge for every well-predicted position is then at most $2\ln(1+\ln M)$, while the error positions still cost $2\ln d$. There is no minimum required probability of using any center. The proof handles the full set of labels simultaneously without assuming that a projection retains nearest-center assignments.

## 1. One prediction rule

We give the rule on each projection $R$, in the usual order of the sites. A comparator is the all-zero word, or any one center restricted to $R$. Give the default zero comparator weight $1/2$, and give each remaining comparator weight $\pi_c/2$, keeping duplicates as separate choices. For each comparator use copies $j=0,1,\ldots$ with respective fractions $2^{-j-1}$ of its weight and learning rates $\eta_j=2^{-j-1}$.

Start with these weights. Before the next bit predict the mixture of the comparator bits using weights proportional to current weight times learning rate. When the true bit arrives denote the resulting mistake probability by $a$, and the zero-one mistake on a given copy by $z$. Multiply its current weight by $1+\eta_j(a-z)$. All weights stay positive and their sum stays one, because the weighted sum of the changes is zero by the definition of $a$. All series are absolutely convergent since the rates are bounded and the total weight is one.

Let $M$ be the total cost on this particular word and $E$ the number of errors of the comparator. For a copy with starting weight $w$ and rate $\eta$, its ending weight is at most one. By $\ln(1+x)\ge x-x^2$ for $|x|\le1/2$ and $(a-z)^2\le a+z$,
$$
   (1-\eta)M\le (1+\eta)E+\frac{\ln(1/w)}{\eta},
       \qquad M\le E+4\eta E+2\ln(1/w)/\eta .                      \tag{2}
$$
Let $k=|s\cap R|\ge2$. Write $b=b_c$ and set $b=1$ for the default comparator. If $k\ge b$ and $E\le k$, choose $j=\lfloor\log_4(k/b)\rfloor$ in (2), only for analysis. Then
$$
 \tfrac12\sqrt{b/k}\le\eta_j\le\sqrt{b/k},\qquad
 \ln(1/w)\le b-1+2\ln2+\tfrac12\ln(k/b).
$$
Using $b\ge1$ and $\ln2<.7$ gives
$$
            M\le E+R_b(k),\qquad
            R_b(k)=\sqrt{kb}\,[10+2\ln(k/b)] .
$$
The default always gives $M\le k+R_1(k)$. The function $b\mapsto R_b(k)$ increases for $1\le b\le k$ by differentiation. Thus for $k\ge b$ we can use
$$
                 M\le\min(k,E)+R_b(k)                             \tag{3}
$$
even when $E>k$. The same predictor satisfies all these bounds at once. Finite versions through $j=\lfloor\log_4 n\rfloor$ with the remaining mass added to one of the initial weights suffice for all the comparisons at $n\ge2$.

## 2. Integrating the prediction costs

Use $P_R=2M$ for size at least two as in [PRICES](PRICES.md), and its representation (3). Fix $s$ of size $d\ge2$ and any candidate center $c$. Under the averaging at size $k$ in that representation, the comparator errors have mean
$$
     \frac{k}{d}|s\setminus c|+\frac{k-1}{d}|c\setminus s|.
$$
Thus $\mathbb E_k\min(k,E)\le k e_c(s)/d$. Put $h=\min(d,\lfloor b_c\rfloor)$. Use the default bound for $k\le h$ and (3) otherwise. With $e=e_c(s)$,
$$
  \frac{G(s)}{2d}\le
     (1-e/d)\mathcal H_{h-1}+(e/d)\mathcal H_{d-1}
       +\sum_{2\le k\le h}\frac{R_1(k)}{k(k-1)}
       +\sum_{h< k\le d}\frac{R_{b_c}(k)}{k(k-1)} .
$$
The first error sum is at most $2\int_1^\infty x^{-3/2}(10+2\ln x)\,dx=56$, using monotonicity. If the second sum is nonempty it starts above $b=b_c$. The same comparison with the first possible term bounded separately gives at most
$$
          2\sqrt b\left(10 b^{-3/2}
            +\int_b^\infty x^{-3/2}(10+2\ln(x/b))\,dx\right)
                 =20/b+56\le76 .
$$
Since $\mathcal H_{h-1}\le1+\ln h$ and likewise for $d$, this yields $G(s)\le V(s)+266d$ after minimizing. At zero and one the two costs vanish. Apply [PRICES (2)](PRICES.md) and sum $266d$ with the actual probabilities to prove (1).

## 3. Consequences and limitation

As a consequence, any joint reconstruction $(S,C)$ with $S$ the Walsh label gives
$$
 H\le 287 I+2\mathbb E\left[
       e_C(S)\ln d+(d-e_C(S))\ln\min(d,1+\ln(1/\Pr(C)))\right]
$$
using the realized center probability, and interpreting the charge at $d=0$ as zero. More generally each term can be restricted to a selected event with the same additive $287 I$ by (1). For example a bound on $\mathbb E[e_C(S)\ln d]$ by $A I$ and on $\mathbb E[d\,\ln(1+\ln(1/\Pr(C)))]$ by $B I$ would suffice with constant $287+2(A+B)$. The dependence on the errors is essential to this proof.

The method of choosing a single center for a whole label has a limitation even after optimizing the prior. Consider the product of $m$ signs on squares each exceptional at one input. Then $S$ is uniform on $n=2m$ bits and $I=n/2$. With probability tending to one $d\ge n/4$, by the variance bound. Any prior has at most $e^{\sqrt n}$ centers with $b_c\le\sqrt n$. The probability of being within $n/8$ of any one of them is at most $(3/4)^n2^{n/8}$ by the fair binomial exponential moment. Their union therefore has probability tending to zero, uniformly in the prior. Off these events, such centers have at least $n/8$ errors after capping. All other centers cost at least $\tfrac12\ln n$ at every position before the overall factor two for sufficiently large $n$. Hence $\mathbb E V(S)/I$ diverges uniformly over priors although $H/I=2\ln2$. This rules out using the mean of this single description price alone as a universal certificate. It does not rule out separate descriptions of different blocks or scale-dependent prediction on actual restrictions.
