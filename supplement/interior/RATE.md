# Reducing the positive term to a single uniform-bias experiment

Let $Q=2/3$. Use natural logarithms, the price $\Omega$ in [BALL](BALL.md), and the sign functionals $Y_f(q)$ there. For $0<q\le Q$ let
$$
     M_n(q)=\max_{f:\,0<I(f),\ \dim f\le n}Y_f(q)/I(f),
           \qquad M(q)=\sup_n M_n(q).
$$
Here $I(f)$ is always the **fair** influence. Fixing a coordinate means substituting its endpoint sign before doing anything else. No supremum over product biases is part of this definition.

## 1. No small-retention limit needed for finiteness

For $0<q\le Q$, $0<t\le1$ and $g$ a random hard restriction of $f$ retaining each coordinate independently with probability $t$ and otherwise fixing a uniform sign,
$$
    \mathbb E_g Y_g(q)=t\,Y_f(tq),\qquad \mathbb E_g I(g)=t I(f).     \tag{1}
$$
Indeed a term with marked coordinate $i$ requires that it survive, of probability $t$. Every other site is now live with probability $3tq/2$ and a fair endpoint otherwise. A fixed site is absent from every contributing label. The exterior derivatives on the surviving inputs are exactly the original derivatives after endpoint substitution. The influence formula follows by averaging changing edges on the same surviving sites.

Consequently $M_n(tq)\le M_n(q)$. By [AVERAGING (6)](AVERAGING.md), with $q$ as terminal retention in place of $Q$, and [BALL](BALL.md),
$$
 \boxed{\displaystyle
       M_n(q)\le C_n\le M_n(q)+2+1/3+1/5+2\ln(1/q).}                \tag{2}
$$
Indeed $Z_f(q)/I(f)$ is the uniform mean of $Y_f(s)/I(f)$ over $0<s<q$, hence at most $M_n(q)$. The other direction of comparison uses $Y_f(q)/I(f)\le C_n$. This is a finite-dimension comparison before taking any supremum. In particular it suffices to treat just $q=Q$ where **all biases are independent uniforms on the full interval**, with no atom at an endpoint. It also follows that
$$
       \sup_{n,f}\sup_{0<q\le Q}Y_f(q)/I(f)=M(Q).
$$
This reduces the number of parameters. It leaves a gap equivalent to FEI.

## 2. Removing the most expensive marks of a label

Sample the biases $x$ at the chosen $q$, then a label $S$ with probabilities $p_S=u_S b_S^2$. For $i\in S$ write $r_i=(b_{S-i}-x_i b_S)/b_S$. By independence and $\mathbb E u_i=q$ the positive formula is exactly
$$
          Y_f(q)=q^{-1}\mathbb E\sum_{i\in S}\Omega(r_i).
$$
For any choice of at most $k$ sites $J(x,S)\subseteq S$, measurable even after seeing $x$ and the whole label, one has
$$
 \boxed{\displaystyle
     q^{-1}\mathbb E\sum_{i\in J(x,S)}\Omega(r_i)
            \le (5k\ln2+6+\ln2+2/3)\, I(f) .}                     \tag{3}
$$
Here is a proof extending the idea in [LARGEST](../neighbors/LARGEST.md). First take $q=Q$ and mark $i$. Use $T=S-i$, $a=b_T|_{x_i=0}$, $b=b_{T+i}$ and $\mu_i=I_i(f)$. On the exterior the table $\partial_i f$ is ternary. By the thinning identity in [ROUNDING §2](ROUNDING.md) and the two-point estimate in [SPLIT §2](../selection/SPLIT.md),
$$
  \mathbb E_{-i}\sum_T u_T b^2\,2^{-|T|}
    =\sum_U (2/3)^{|U|}\widehat{\partial_i f}(U)^2
    \le \|\partial_i f\|_{5/3}^2=\mu_i^{6/5}.
$$
Indeed the thinning factor is $1-Q+Q/2=2/3$. Also $\mathbb E_{-i}\sum_T u_T a^2=1-\mu_i$. Hölder with powers $5/6,1/6$ on the two integrands yields
$$
   \mathbb E_{-i}\sum_{T:b\ne0} u_T b^2
        |a/b|^{1/3}2^{-5|T|/6}\le \mu_i .
$$
The marked mass is $\mu_i$. Thus the positive part of
$\ln|r_i|-(5\ln2/2)(|S|-1)$ has integral at most $3\mu_i$ after including the mark factor $u_i/q$, by integrating the exponential tail. At zero ratio the positive part is zero. Since $\Omega(r)\le\ln2+2/3+2\ln_+|r|$, charge only the linear degree term to the $k$ selected sites. Its total after division by $q$ is at most $5k\ln2\,I(f)$ because $\mathbb E|S|=q I(f)$. Sum the other terms over all marks. This proves (3) at $Q$.

For smaller $q$, generate biases by hard restriction with $t=q/Q$ first. Condition on the restriction. The same rule is an allowed choice on the remaining label and the restricted uniform biases. No retained mark changes its ratio by substituting the fixed inputs first. Applying (3) at $Q$, averaging $I(g)=t I(f)$ in expectation, and rescaling by $1/t$ proves the same constant at every positive $q$. This last step avoids a factor diverging at zero.

## 3. Why removing even a sublinear number cannot lower the supremum

Fix any function $k(d)$ of a positive integer with nonnegative integer values and $k(d)/d\to0$. Delete the largest $\min(k(|S|),|S|)$ prices in each label, with no deletion needed for an empty label. Denote the remaining quantity by $Y_f^{\rm rem}(q)$ with the same normalization. Then for every $0<q\le Q$
$$
            \sup_f Y_f^{\rm rem}(q)/I(f)=M(q) .                   \tag{4}
$$
For a proof take the product of $m$ disjoint copies of any fixed finite sign $f$. Under product biases the sampled labels in different copies are independent. Each retained mark has its original price, since all coefficients from other copies cancel in the ratio on positive labels. In particular $Y$ and $I$ both multiply by $m$. With $n=\dim f$ the total price deleted below a fixed height $B$ is at most $B\max_{1\le d\le mn} k(d)=o_f(m)$ for fixed $B$. The remaining deleted price divided by $m$ is at most the expectation per copy of the sum of all prices exceeding $B$ when taking expectations. This tends to zero as $B\to\infty$ by integrability for this fixed sign and $q$. Divide by $q I(f)$ and use the chosen seed arbitrarily close to any finite target below the supremum. This gives (4), even for infinite $M(q)$.

The argument extends to $\mathcal Z$ by integrating in $q$ and applying dominated convergence for the **fixed seed**, using BALL (3) after dividing by $q$ in the marked expression. For the price cap of [LOOKUP](LOOKUP.md), taking these products after choosing each fixed lookup seed retains its cap loss as closely as desired even after such deletions. In particular deletion followed by a uniform cap estimate still fails for the full class. The two results here have distinct roles. A fixed number of marks per label has a universal cost bound, yet deleting any prescribed sublinear number cannot reduce the unrestricted supremum. A bound on the remaining prices still requires a new argument.
