# Applying the spacing bound to signed coefficients

This note compares the entropy of an arbitrary Boolean sign to a sum of local **inclusion** costs. The test allows extra sites inside an entire block. It retains all cancellations when input coordinates are averaged. It uses the random orders and notation of [GAPS](GAPS.md). Logs are natural.

## 1. Three measurements at a block

Use $p_S=\widehat f(S)^2$, $I=\sum_S |S|p_S$ on the uniform binary cube. First fix the order, which we may index by increasing site number. The tested prefix $P$ at a node has reported set $A$. Use a full or shortened block $J$ and its exact reports $T$, and let $y$ be the input on the sites beyond $P\cup J$. Write
$$
 g_A(x_J,y)=\mathbb E_P f\,\chi_A,\qquad
 c_B(y)=\mathbb E_J g_A\,\chi_B\quad(B\subseteq J).
$$
These are signed amplitudes. Put
$$
 U(y)=\sum_{B\subseteq J} c_B(y)^2,\qquad
 V(y)=\sum_{B\supseteq T}c_B(y)^2,\qquad Q(y)=c_T(y)^2 .
$$
In particular $U=\mathbb E_J g_A^2$ and $V=\mathbb E_{J\setminus T}(\mathbb E_T g_A\chi_T)^2$. Parseval gives $\mathbb E_y(U,V,Q)=(m,v,q)$ with the fixed prefix masses of GAPS. Thus $0\le Q\le V\le U$. On a stop ($T=\varnothing$) we take $J$ through the end and $V=U$. A null history needs no conditional distribution.

Let the sums below run over all block nodes **and** possible outcomes. Their weights $Q$ or $q$ already give unconditional probabilities. At fixed order define
$$
 L=\sum \mathbb E_y Q\ln(U/V),\quad
 G=\sum \mathbb E_y Q\ln(V/Q),\quad
 K=\sum q\,{\rm KL}(Q/q\,\Vert\,U/m).
$$
KL uses densities relative to the uniform suffix, and zero-weight terms vanish. The labels $G,K$ here denote averaged costs. Then
$$
             H=L+G+K,\qquad 0\le K\le2I,\qquad
             0\le G\le\sum q\ln(v/q).                            \tag{1}
$$
The first identity follows from $\sum q\ln(m/q)=H$. The bound on $G$ is the log-sum inequality for each outcome at its own terminal position, including stops where $v=m$. In particular the comparison does not replace signed sums by sums of absolute values.

## 2. Why the information term is small

For completeness construct the coupling of [the restriction identity](../shattering/HISTORIES.md) in this order. Draw $S$ from its Walsh law. Assign the input bits from last to first. At a step with current site $i$, later inputs fixed and earlier prefix label $B=S\cap[i-1]$, write $a,b$ for the coefficients at $B,B+i$ of the current restricted sign. Choose $X_i=x$ with probability
$$
                      (a+xb)^2/[2(a^2+b^2)] .
$$
This rule does not read the membership of $i$ or the later labels. Zero denominators are never reached. By induction, given later inputs the current remaining label has the squared Walsh law of the restriction. Summing the parent masses $a^2+b^2$ with the indicated probability gives half the squared child coefficient. Summing further over the prefix gives $1/2$ by Parseval on a sign. This proves the induction, uniformity of the input, and the mixed measurement rule
$$
 \Pr(S\cap[i]=B,\ X_{>i}=y)
       =2^{-(n-i)}\big(\mathbb E_{[i]} f\,\chi_B\big)^2(y)
              \quad (B\subseteq[i]).
$$
The mutual information $\mathsf I(S;X)$ is the sum of the expected conditional deficits from a fair sign at the individual assignments. For $u=b^2/(a^2+b^2)$ each deficit is $\ln2-h(1/2+\sqrt{u(1-u)})\le2u$, by the two-point bound in [TWISTS](../sampling/TWISTS.md). Its mean costs at most $2I_i$ by the mixed measurement rule. Thus $\mathsf I(S;X)\le2I$.

The sequence of blocks identifies $S$. At a node the conditional law of $X$ given each outcome and the law given just the node appear in the chain rule for $\mathsf I(S;X)$. Project **both** to the suffix beyond that outcome's ending position. The mixed measurement rule shows that their resulting densities are $Q/q$ and $U/m$ respectively. In the latter, sum over all intervening Walsh bits without imposing the block outcome. Each projection decreases KL by the log-sum inequality, even if the choice of projection depends on the outcome in the separate term. This proves the assertion about $K$ in (1).

## 3. Bounds and an equivalent target

Use growing blocks as in GAPS §2 or test up through one report at a time, in either case in a uniformly random permutation. Denote order expectation by a bar. Equations (1) and GAPS give
$$
 \boxed{\begin{aligned}
        0&\le H-\overline L_{\rm growing}\le(6+1/e)I,\\
        0&\le H-\overline L_{\rm single}\le(5+1/e)I .
 \end{aligned}}                                                   \tag{2}
$$
For a full block of one report at $i$, $V$ is the mean squared half-difference along $i$ of the field $g_A$ **before testing any of the gap sites**, at fixed input beyond $i$. Here $Q$ is the square of its mean half-difference. The logarithmic price in (2) concerns the first quantity. If this report is the first of all, $g_A=f$ and the half-difference is $0,\pm1$. Hence $U=1$ and $Q\le V^2$. Summing $Q\ln(1/V)\le V/e$ over the possible first sites costs at most $I/e$, by $\sum_i\mathbb E V_i=I$. We are still missing a uniform estimate for the noninitial blocks.

There is also an absolute-error statement at individual outcomes. With $Y=-\ln(q/m)$ and $Z=\ln(U/V)$ at positive mass,
$$
     \sum\mathbb E_y Q\,(Z-Y)_+\le
                       \sum_{\rm nonempty}q \le I .
$$
In fact $Z-Y\le\ln[(U/m)/(Q/q)]$ whose exponential integrates to at most one under $Q/q$, and on stops $Z=0$. Thus the order average of $\sum\mathbb E_y Q|Y-Z|$ is at most $(8+1/e)I$ for growing blocks and $(7+1/e)I$ for single reports. In particular the comparison can be multiplied by any indicator on the coupled experiment without dividing by its probability.

## 4. Comparison to the previous local logarithm

Fix an order and an actual history ending in the previous report, possibly empty. For the candidate next site $i$ define $a,b$ by averaging $g_A$ over all gap sites and measuring its mean and half-difference at $i$, as in [PREFIX](../arrivals/PREFIX.md). Then $Q=b^2$, $V$ is as above and $a^2+b^2\le U$. Define $Z_0=\ln((a^2+b^2)/b^2)$. On the positive weights
$$
                    Z_0-Z\le\ln(V/Q).
$$
The previous [one-site estimate](../arrivals/ADAPTIVE.md) gives $0\le H-\sum\mathbb E Q Z_0\le3I$. Hence
$$
        \overline{\sum\mathbb E Q|Z-Z_0|}
                    \le \big(3+2(2+1/e)\big)I ,
$$
using only nonempty outcomes for the bound on the positive part and (1) for the signed difference. All estimates are undivided and include constants with zero cost. This comparison is averaged over orders even though the preceding one-site estimate holds for each order.
