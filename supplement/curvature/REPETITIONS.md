# How parity repetitions move curvature between rates

Let a sign $f$ have data coordinates $D$ and auxiliary coordinates $A$, disjoint. Put $G(t,s)$ equal to the expected spectral entropy after retaining the data bits independently with probability $t$ and the auxiliary bits independently with probability $s$, fixing all others uniformly. This is a polynomial on the closed unit square. We use nats. No assumption about the sizes of the two blocks is needed.

Replace each auxiliary variable by the parity of its own $L\ge1$ independent copies to obtain $f_L$. In frequency coordinates each occupied auxiliary variable becomes a completely occupied $L$-set, with no change of coefficient. Thus
$$
  H(f_L)=H(f),\qquad I(f_L)=I_D(f)+L I_A(f).
$$
Each parity block with a free bit is one free logical coordinate, up to an input flip. An entirely fixed block is a fair fixed logical bit. Hence for $s_L=1-(1-t)^L$,
$$
 \begin{split}
       F_L(t)&=G(t,s_L),\\
       F_L''(t)&=G_{tt}+2s_L'G_{ts}+(s_L')^2G_{ss}+s_L''G_s .
 \end{split}                                                      \tag{1}
$$
The partial derivatives on the right are at $(t,s_L)$. The four terms arise respectively from two data sites, a data site and an auxiliary site in both orders, two different auxiliary blocks, and two sites in the **same** block. One way to see the last term is to differentiate $1-\prod_{j=1}^L(1-t_j)$ in two distinct probabilities in one block. These terms have opposite signs in important examples.

## 1. Limit of the full integral

Write $H_0=G(0,1)$ and $D_0=G_t(0,1)$. The first term of (1) integrated with weight $1-t$ tends to
$$
              H(f)-H_0-D_0 .
$$
Indeed $G_{tt}$ is bounded for fixed $f$ and $s_L\to1$ at each $t>0$. Apply dominated convergence and integrate the remaining polynomial twice. The second term, with the same weight, tends to
$$
 2\int_0^1 G_{ts}(0,s)\,ds=2D_0
$$
by changing variables to $s=s_L$, using $t=1-(1-s)^{1/L}$ and $G_t(0,0)=0$. By [CURVATURE (1)](CURVATURE.md) the last two terms combined must therefore tend to $H_0-D_0$. All three terms containing derivatives of $s_L$ vanish uniformly on $[\tau,1]$ for each fixed $\tau>0$. Their combined integral is generally nonzero.

Specifically the two last integrals, denoted $B_L,C_L$, satisfy
$$
 \begin{aligned}
 B_L/L&=\int_0^1(1-s)\,G_{ss}(1-(1-s)^{1/L},s)\,ds\longrightarrow H_0,\\
 C_L/L&=-(1-1/L)\int_0^1 G_s(1-(1-s)^{1/L},s)\,ds\longrightarrow -H_0 .
 \end{aligned}                                                    \tag{2}
$$
The first limit uses $G(0,0)=G_s(0,0)=0$. These are exact changes of variable with no infinite-dimensional limits of signs inside the integrals. In particular if $H_0>0$ there are two linearly growing terms. They cannot be replaced by their individual pointwise limits. With only auxiliary inputs the formulas specialize to $B_L=L H(f)$ and $C_L=-(L-1)H(f)$ for every $L$.

## 2. The two retained data sites

For two data sites $G_{tt}(t,1)$ is constant. The proof of [EMBEDDING](EMBEDDING.md) makes its value $2\lambda^2 Q(C)$ in the example with one nonproduct outcome. Thus the integrated contribution of the data pair can have either sign, despite all the other conditional data tables factoring. The two-site formula gives
$$
           H(f)=H_0+D_0+\lambda^2 Q(C).
$$
For example, on two-bit AND with all inputs auxiliary, $H_0=2\ln2$. The last terms of (1) integrate to $2L\ln2$ and $-2(L-1)\ln2$. In contrast, for a product of two characters, $H_0=D_0=0$ and all terms vanish.

## 3. Exact allocation for any grouping

The same chain rule applies to independent retentions $q_i(t)$ with $q_i(0)=0$, $q_i(1)=1$, twice continuously differentiable. Let $G$ denote the full multilinear restriction polynomial. Subscripts here refer to its individual variables. Then
$$
       H(f)=\int_0^1 (1-t)\!
          \left[\sum_{i\ne j}q_i'q_j'G_{ij}(q)
                        +\sum_i q_i'' G_i(q)\right]dt.             \tag{3}
$$
The initial derivative vanishes because all one-bit signs have zero spectral entropy. The individual $G_i$ are nonnegative by the coefficient-pair formula in [FLOW](../splitting/FLOW.md). In particular using a concave increasing rescaling with a large initial slope can introduce a large negative term. Dropping it is an extra loss. The [pointwise obstruction](OBSTRUCTION.md) addresses a linear path with fixed local costs. It leaves room for estimates using the geometry of the whole sign or comparisons at more than one rate.
