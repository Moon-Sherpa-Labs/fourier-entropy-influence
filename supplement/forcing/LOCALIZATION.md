# Localization by comparing two translated eigenvalue equations

Use an arbitrary spanning subgraph $B$ of the $n$-cube with at most $d\ge2$ missing edges per vertex. Set $A=B^c$ within the cube, $\mathcal N_E=L_E/2$ and $\mathcal N=\mathcal N_{\square}$. Assume $L_Bv=\beta v$, $\|v\|_2=1$ and $0\le\beta\le1$. There is **no** assumption here that the eigenvalue is simple, that $v$ is bounded or close to a sign, or that $n$ is bounded in terms of $d$. Put
$$
       K=16d,\quad \alpha=(128d\,3^K)^{-2},\qquad R=d/\alpha .
$$
Let $J$ be the directions whose missing fraction exceeds $\alpha$, so $|J|\le R$. Write $T=[n]\setminus J$, $P_Jv=\mathbb E[v\mid x_J]$ and $S$ for the squared Walsh label of $v$. Then
$$
 \boxed{\begin{aligned}
 P&=\Pr(S\cap T\ne\varnothing)\le 2\beta,\\
 M&=\mathbb E[|S|^2\mathbf1_{S\cap T\ne\varnothing}]
                    =\|\mathcal N(v-P_J v)\|_2^2\le 40d^2\beta,\\
 I_T&=\mathbb E|S\cap T|\le 9d\beta .
 \end{aligned}}                                                    \tag{1}
$$
Thus at zero, every kernel table is exactly a function of the same set of at most $R$ coordinates. For small positive eigenvalues the approximation controls a full second degree moment. It does not itself control the entropy on arbitrarily many sites.

## 1. An estimate for any set of directions

First let $T$ be arbitrary and $J$ its complement. Let $z$ be a binary vector supported on $T$, $v'(x)=v(x+z)$ with binary addition, and $A',B'$ the translated graphs. Put $U=A\cup A'$, of maximum degree at most $2d$. Since $L_{B'}v'=\beta v'$,
$$
    \mathcal N(v-v')
       =(\mathcal N_U+\beta/2)(v-v')
             -\mathcal N_{A'\setminus A}v
             +\mathcal N_{A\setminus A'}v'.                       \tag{2}
$$
The two extra terms are on graphs of maximum degree at most $d$ contained respectively in $B$ and $B'$. For any such graph $E\subseteq B$, $0\le\mathcal N_E\le d\,\mathrm{Id}$ implies
$$
       \|\mathcal N_E v\|_2^2\le d\langle v,\mathcal N_E v\rangle
                    \le d\beta/2 .
$$
The translated estimate is identical. Thus
$$
   \|\mathcal N(v-v')\|_2^2
      \le 2(2d+\beta/2)^2\|v-v'\|_2^2+4d\beta .
$$
Take $z$ uniform on the entire subcube supported on $T$. A character with label meeting $T$ has mean zero on this subcube, and its mean squared difference multiplier is 2. Other labels are unchanged. Consequently
$$
              M\le 2(2d+\beta/2)^2P+2d\beta
                        \le 11 d^2 P+2d\beta.                    \tag{3}
$$
The bound on the two extra terms uses the **difference** of the two missing graphs. Directly bounding an arbitrary part of $L_B$ by its energy times the ambient degree would lose uniformity.

## 2. Little low-degree mass on the rare missing directions

Now take $J,T$ as in the statement. Write $b_i=(v_+-v_-)/2$ on the other bits, where the two sections use the two values of input bit $i$. Split it into $b_i^A+b_i^B$ by membership of that edge. For $i\in T$, $b_i^A$ is supported on a set of measure at most $\alpha$. Its projection onto degrees below $K$ has squared norm at most
$$
        3^{K-1}\sqrt\alpha\,\|b_i^A\|_2^2 .
$$
Indeed pair with any unit polynomial on those levels, use Cauchy–Schwarz on the support, then the fourth moment bound in [LOGARITHM §3](LOGARITHM.md). Summing the two parts with a factor two and noting $\sum_i\|b_i^B\|_2^2=\beta/2$ gives
$$
 \begin{aligned}
 \Pr(S\cap T\ne\varnothing,\ |S|\le K)
      &\le \sum_{i\in T}\Pr(i\in S,\ |S|\le K)\\
      &\le 2\,3^{K-1}\sqrt\alpha\, I_T+\beta
       \le (64d)^{-1}\sqrt{M P}+\beta .
 \end{aligned}
$$
The high-degree part costs at most $M/K^2$. By (3), $\sqrt{MP}\le4dP+\sqrt{2d\beta P}\le5dP+\beta$ using $d\ge2$. Hence
$$
    P\le(5/64+11/256)P+
         (1+1/(64d)+2/(256d))\beta\le P/4+5\beta/4.
$$
This proves (1) by (3) and $I_T\le\sqrt{MP}$. Constants are deliberately loose.

## 3. The entropy left outside J

The entropy of $S\cap T$ satisfies
$$
       H(S\cap T)\le
         \frac{\beta}{2}\ln\frac{2n}{\beta}
              +O\!\left(d\beta\ln\frac{e d}{\beta}\right)          \tag{4}
$$
with zero at $\beta=0$. First take the scalar functions on $T$ at fixed inputs $x_J$. Their squared Walsh coefficients $q_b(x_J)$ are unnormalized and average to the marginal probabilities, indexed by $b\subseteq T$. Put $m(x_J)=\sum_b q_b(x_J)$. For the entropy functional $\operatorname{Ent}(q)=\mathbb E q\ln(q/\mathbb E q)$ on nonnegative functions, the marginal entropy minus the mean homogeneous spectral entropy of the slices is exactly
$$
            \sum_b \operatorname{Ent}(q_b)-\operatorname{Ent}(m).
$$
Since $\operatorname{Ent}$ is subadditive by the log-sum inequality, a direct upper bound on its empty-label term by $\operatorname{Ent}(m)$ would need justification. Instead, separate whether $b$ is empty first. The entropy of this flag is $h_2(P)$. The nonempty part of the marginal entropy, weighted by $P$, differs from the corresponding mean homogeneous entropy on nonempty coefficients by
$$
          \sum_{b\ne\emptyset}\operatorname{Ent}(q_b)
                      -\operatorname{Ent}\left(\sum_{b\ne\emptyset}q_b\right)
          \le 2\mathbb E[|S\cap J|\mathbf1_{S\cap T\ne\emptyset}]
          \le 2\sqrt{MP}.
$$
This uses [the cube logarithmic Sobolev inequality (3)](../collars/LOCAL.md) on each coefficient as a function of $x_J$. The mean homogeneous entropy on nonempty coefficients is at most that on the full slices, by the entropy chain rule. The argument includes zero slices.

Apply [the local entropy estimate (2)](../collars/LOCAL.md) to each full slice after normalizing and scaling back. For the local costs, averaging these **scalar** inequalities allows the original edge split. The $B$ part is at most $(\beta/2)\ln(2n/\beta)$ by Jensen and $0\le\beta\le1\le n$, enlarging the $W$ total to $n$ and the $Q$ total to $\beta/2$ (for $n\ge2$, as in our applications). The $A$ part is at most $I_T\ln(1+d/I_T)$ by bounding the logarithm by $\ln(1+W/Q)$, using concavity of its perspective and monotonicity, since total $W$ on $A$ is at most $d$. The remaining terms are at most
$$
       (9+\ln2) I_T+2I_T\ln(1+M/I_T)
$$
by Jensen again. Use zero at $I_T=0$. With (1), monotonicity of $x\ln(1+y/x)$ in both variables and $h_2(P)=O(\beta\ln(e/\beta))$ this proves (4). For $n=1$ the only eigenvalue in $[0,1]$ for these unweighted graphs is zero.

In particular for fixed $d$ and $\beta\ln n\to0$, the missing marginal entropy vanishes uniformly. For any $d$ and all $n$ this proof separates the leading logarithm without assuming a sign approximation. A vector inequality applied **after** averaging the local masses over $J$ would permit an overcharge, as the cost is concave in the pair of masses.
