# Revealing one spatial coordinate at a time

This sharpens both estimates in [the earlier deficit theorem](../symmetry/DEFICIT.md). All logarithms and entropies are in bits except for $\ln$. Write $c=1/\ln2$. We use $1.44<c<1.443$, for example by bounding the positive series $\ln2=2\sum_{j\ge0}3^{-2j-1}/(2j+1)$ after five terms by a geometric tail.

On a nonempty set $A$ of the $d$-dimensional fair cube let $X$ be uniform on $A$ and let $S$ have probabilities $\widehat{\mathbf1_A}(S)^2/\mu$ for $\mu=\Pr(A)$. Put
$$
 b=\log_2(1/\mu),\quad h=H(S),\quad m=2\mathbb E|S|=|\partial A|/|A|,
 \quad D=m-b,\qquad B=h-b .
$$
The Walsh transform uses the fair expectation. The graph is the ordinary Hamming cube with undirected edges. Each internal edge contributes zero to the flip count. A crossing edge contributes at both endpoints to the sign influence and once from inside $A$ to its boundary per vertex. See [the normalization check](../extremal/NORMALIZATION.md). In particular $I(2\mathbf1_A-1)=2\mu m$. No pruning inequality enters.

For a coordinate $i$, write $e_i=\Pr(X^{(i)}\notin A)=2\Pr(i\in S)$, where the probability on the left uses $X$ uniform on $A$. Indeed the directional energy of the indicator is the number of crossing edges in that direction divided by $2^{d+1}$. We have $m=\sum_i e_i$. The conditional entropy of $X_i$ given the rest is $1-e_i$, by the two-point fibers. Thus
$$
 D=H(X)-\sum_i H(X_i\mid X_{-i})\ge0,\qquad B\ge0,
$$
the latter by $\widehat{\mathbf1_A}(S)^2/\mu\le\mu$. Subcubes have $B=D=0$, including singleton sets and the whole cube.

## 1. Exact one-coordinate differences

In any current nonempty fiber let $i$ be the next coordinate, $p\le1/2$ the smaller bit probability, $e=e_i$, $\Delta=1-h_2(p)$ and $g=e-\Delta$ with binary entropy $h_2$. Write $\delta M=M-\mathbb E M(\text{child})$ with child probabilities under $X$, skipping zero-probability children. Then
$$
 \delta b=\Delta,\qquad \delta m=e,\qquad \delta D=g,\qquad
 \delta B=\sum_T w_T\,\Phi(2u_T)-2\Delta .                            \tag{1}
$$
Here $T$ ranges over subsets omitting $i$, $a_T=\widehat{\mathbf1_A}(T)/\sqrt\mu$, $a_{T+i}=\widehat{\mathbf1_A}(T+i)/\sqrt\mu$,
$$
  w_T=a_T^2+a_{T+i}^2,\qquad u_T=a_{T+i}^2/w_T,\qquad
  \Phi(y)=h_2(y/2)+F(y),\quad F(y)=1-h_2\big((1+\sqrt{y(2-y)})/2\big)
$$
for $0\le y\le2$. Omit zero weights. The first two identities follow from the chain rule and averaging each remaining direction. To see the last, the joint law of $X_i$ and the remaining Fourier label has masses $(a_T\pm a_{T+i})^2/2$. Conditional on the bit these are the normalized squared coefficients of its child. Conditional on $T$ the bit entropy equals $1-F(2u_T)$, since the sign of the product affects only the order of the two probabilities. Computing this joint entropy in two orders and using $H(S_i\mid S_{-i})=\sum w_T h_2(u_T)$ proves (1). The calculation also gives
$$
       \sum_T w_T F(2u_T)=\Delta+I(X_i;S_{-i})\le1,                \tag{2}
$$
where the mutual information uses this partial transform.

Put $q=1-e$. A free pair contains one point of each bit value, so $q\le2p$ and
$$
    0\le\Delta\le d_0(e):=1-h_2((1-e)/2)\le e^2,\qquad g\ge e(1-e).
                                                                    \tag{3}
$$
Indeed $d_0(e)=c\sum_{j\ge1}e^{2j}/[2j(2j-1)]$ by integration of $\operatorname{atanh}$, and the coefficients sum to one by continuity. In particular $g=0$ means a fixed or independent fair bit. In the first case every label pair has equal magnitudes, and in the second only its lower member can occur. Both give $\delta B=0$.

## 2. A scalar bound on the price per step

We prove
$$
 \boxed{\displaystyle
       \delta B\le\Phi(e)-2\Delta
                  \le (g/2)\log_2(1/g)+3g.}                       \tag{4}
$$
At zero take the continuous value. The first inequality follows from concavity since $\sum w_T(2u_T)=e$. In fact, for $z=\sqrt{y(2-y)}$ off $y=0,1,2$,
$$
       F'(y)=c(1-y)\operatorname{atanh}(z)/z,\qquad
       F''(y)=c[z-\operatorname{atanh}(z)]/z^3\le-c/3.
$$
The derivative tends to zero at one and to $c$ at zero. Thus $F$ is concave and $F(e)\le ce-ce^2/6$. Also $h_2(e/2)\le(e/2)(\log_2(1/e)+1+c)-ce^2/8$, by the log series for the second outcome.

For $0<e\le3/4$ write $\alpha=\Delta/e$ and $x=\log_2(1/e)$. Subtract the proposed right side of (4) from its middle expression and divide by $e$. Using $\log_2(1/(1-\alpha))\ge c\alpha$, the difference is bounded above by
$$
    -0.335-0.42e+\alpha[x/2+0.28+0.72\alpha].                       \tag{5}
$$
For clarity, before rounding the first constant is $(1+3c)/2-3$, the coefficient of $-e$ is $7c/24$, and the last bracket can be written $x/2+1-c(1-\alpha)/2$.

* For $e\le0.7$ the series in (3) gives $\alpha\le0.80e$, since $d_0(e)/e^2$ increases and $d_0(0.7)<0.392$. The expression (5) is at most $-0.335+0.4ex+0.4608e^2-0.196e<0$. Indeed $ex\le c/\exp(1)<0.532$ by differentiation and the convex quadratic attains its maximum at an endpoint.
* For $0.7\le e\le0.75$ use $d_0(0.75)<0.46125$, so $\alpha\le0.82e$. Here $ex\le0.7\log_2(10/7)<0.37$. Formula (5) is at most $-0.335+0.41(0.37)+0.72(0.82)^2 e^2-0.1904e<0$ at both endpoints and hence on the interval.

The two bounds on $d_0$ can be checked by summing (3) through $j=12$ with $c<1.443$ and bounding the remaining terms by $1.443 e^{26}/[26\cdot25(1-e^2)]$. The logarithmic comparison for $10/7$ follows from $10^{70}<2^{37}7^{70}$.

For $e\ge3/4$ let $q=1-e\le1/4$. Since $\Phi\le2$, the middle expression in (4) is at most $2h_2(p)=2g+2q$. By concavity $h_2(q/2)\ge4q h_2(1/8)\ge(13/6)q$, so $g\ge(7/6)q$. The elementary comparison $h_2(1/8)\ge13/24$ follows from $7^{21}\le2^{59}$ (equivalently $3-(7/8)\log_2 7\ge13/24$). If $0<g\le0.3$, then $2q/g\le12/7<1+\frac12\log_2(1/g)$. If $g>0.3$, use $2q\le1/2$ and monotonicity of $g(1+\frac12\log_2(1/g))$ on $[0.3,1]$, which is already greater than $1/2$ at $0.3$. This proves (4) in every case. It also shows $\delta B\le(26/7)g$ when $e\ge3/4$.

## 3. Summing and retaining the lost information

Reveal the bits of $X$ in any order, even one chosen from earlier observed bits. Let $g_j$ denote the random $g$ at step $j$, computed in the current nonempty fiber. The terminal set is a point with both excesses zero. Equations (1) and (4) give
$$
         \sum_{j=1}^d\mathbb E g_j=D,\qquad
 \boxed{\displaystyle
 B\le 3D+\tfrac12\sum_{j=1}^d\mathbb E\,g_j\log_2(1/g_j)
     \le D[3+\tfrac12\log_2(d/D)] .}                              \tag{6}
$$
The last step is concavity. For $D=0$ take the whole right side to be zero, also when $d=0$. This removes the iterated logarithm and the large constant in the previous estimate. In particular it retains the leading coefficient $1/2$. It does not remove the remaining logarithm.

A more precise formula uses the probability law $\pi$ of a random step and its observed history obtained by weighting each history by $g_j/D$ times its probability. Let $\rho$ use an independent uniform step and that step's actual history distribution. Then the last inequality in (6) loses exactly $(D/2)D_{\rm KL}(\pi\Vert\rho)$ in bits. The first inequality additionally loses
$$
   \sum_j\mathbb E\left[
       \tfrac12 g_j\log_2(1/g_j)+3g_j-\Phi(e_j)+2\Delta_j
                 +\Phi(e_j)-\sum_T w_T\Phi(2u_T)\right].
$$
The first four terms form a nonnegative scalar remainder and the last two a nonnegative Jensen gap. This distinguishes uneven charges along the input tree from uneven conditional Fourier probabilities at a fixed node. Section 2 made no assumption about the magnitudes of the individual charges.
