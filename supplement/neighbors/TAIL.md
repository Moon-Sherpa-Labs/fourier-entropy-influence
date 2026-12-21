# Ratios across adjacent Fourier labels

Here all functions are Boolean signs on fair signs with expectation-normalized coefficients $a_S$, probabilities $p_S=a_S^2$, entropy $H$ in **bits**, and $I=\sum |S|p_S$ in the [flip convention](../extremal/NORMALIZATION.md). Write $\mu_i=\sum_{S\ni i}p_S$. For $I>0$ sample a pair $(S,i)$ with probability $p_S/I$ for each $i\in S$. Equivalently, choose $i$ with probabilities $\mu_i/I$ then choose $S$ containing it with probabilities $p_S/\mu_i$. Put
$$
                Z=\frac{|a_{S-i}|}{|a_S|}.
$$
A zero numerator gives zero, denominators vanish only off the sampling law, and $\log_+0=0$. The following are different questions.

1. Is $\mathbb E\log_{2,+} Z$ uniformly bounded? This is equivalent to FEI.
2. Is there a universal $K$ with $\Pr(Z>t)\le K/t$ for all $t\ge1$? **No.** [The address example](ADDRESS.md) rules out every positive exponent for arbitrary signs.
3. Is $\mathbb E Z$ uniformly bounded? **No**, even on balanced monotone signs formed by iterating a four-input gate. See [the exact family](GATE.md) and [an overlapping example](MAJORITY.md).

[The path estimate](PATH.md) proves the second assertion on a class with arbitrary depth and biased intermediate signs. The last example there rules out the analogous general bound conditional on a single specified direction. ADDRESS gives the stronger failure after averaging over all directions.

## 1. An exact entropy comparison

Let $E_i=H(S_i\mid S_{-i})$ for the original Fourier law. For $t\ge0$ set
$$
           \ell(t)=\log_2(1+t^2)+t^2\log_2(1+t^{-2}),
$$
where the second summand is taken as zero at zero. By summing over pairs of labels,
$$
     I\mathbb E\ell(Z)=\sum_i E_i,\qquad
      2\log_{2,+}t\le\ell(t)\le2\log_{2,+}t+2.                     \tag{1}
$$
Indeed for $t\le1$ the upper bound follows from monotonicity and $\ell(1)=2$. For $t\ge1$, $\ell(t)-2\log_2 t=(1+t^2)\log_2(1+t^{-2})$, decreasing to $1/\ln2$. The entropy chain rule gives $\sum E_i\le H$.

For each finite dimension cutoff $n\ge1$ let $C_n$ be the largest sign ratio through that dimension and $M_n$ the largest $\mathbb E\log_{2,+}Z$. Then
$$
             2M_n\le C_n\le 2M_n+2+2/\ln2 .                       \tag{2}
$$
To see the upper bound take a sign maximizing $H/I$ through dimension $n$. Its expected influence after fixing $i$ uniformly is $I-\mu_i$. Its entropy drop is at least $C_n\mu_i$. At the pair with squared amplitudes $a^2,b^2$, put $w=a^2+b^2$, $u=b^2/w$, omitting $w=0$. The two child amplitudes are $a\pm b$. As in [RELAXATION](../upper/RELAXATION.md), the total entropy drop in direction $i$ is $E_i+\sum_T w F(2u)$ with $F$ from [CHAIN](../excess/CHAIN.md). The second part is at most $2\mu_i/\ln2$. Sum in $i$ and apply (1). Constants need no ratio. This comparison has no tensorization or large-dimension assumptions.

## 2. A directly usable tail hypothesis

If $\Pr(Z>t)\le K/t$ for $t\ge1$, $K\ge1$, integration of $\min(1,K/t)$ against $dt/(t\ln2)$ shows
$$
        \mathbb E\log_{2,+}Z\le \log_2 K+1/\ln2,\qquad
        \mathbb E Z^\theta\le K^\theta/(1-\theta)
                                      \quad(0<\theta<1).
$$
Imposing the tail hypothesis on a restriction-closed class gives
$$
                       H\le(2\log_2 K+2+4/\ln2) I               \tag{3}
$$
by (2), taking finite maxima inside the class. This also follows by fixing a bit, applying the class bound recursively and averaging. A bound on the tail for an isolated sign need not imply (3) for that sign without an additional control of $H-\sum E_i$. A weaker hypothesis $\Pr(Z>t)\le K t^{-\beta}$ for any fixed $\beta>0$ would likewise suffice. The first bound in (1) shows a law with $\mathbb E\log_{2,+}Z$ unbounded would itself disprove FEI.

One can write the strong moment directly as
$$
          I\mathbb E Z=\sum_i\sum_{T:\ i\notin T}|a_Ta_{T+i}|.
$$
This sum is symmetric under reversing the two ends of each Fourier edge. The weak tail test instead uses the probability at the end **containing** $i$. The graph here is the cube of labels. These weighted products are unrelated to a count of internal edges of an input sign class.
