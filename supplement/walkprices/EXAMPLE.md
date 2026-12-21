# Nearly the full counting loss despite all translation tests

There is a sequence of balanced Boolean signs with squared Walsh laws $P$, on $N$ bits with total influence $I$, satisfying simultaneously
$$
 \max_i I_i\longrightarrow0,\qquad H(P)/I\longrightarrow0,\qquad
     \boxed{\quad\mathcal V(P)/I=\ln(eN/I)+o(1)\longrightarrow\infty .\quad}
                                                                  \tag{1}
$$
Here $\mathcal V$ is the method optimum of [DUAL](DUAL.md) in nats. The auxiliary feasible law below has nonempty mass just $1/(nm)$ **less** than that of $P$. It is not asserted to be the law of any Boolean sign.

## 1. Choosing sparse labels

Let $s$ tend to infinity through integers. Put $n=2^s$, $k=s^4$, $r=5s$, $m=2^r=n^5$. Take $s$ sufficiently large that $k<n/2$. For data displacements $d\in\mathbb F_2^n$, let
$$
  u_d=\Pr_{T\sim U}(T\cdot d=1)
$$
where $U$ is uniform on all data labels of size $k$. There exist $m$ distinct $k$-subsets $T_y$ indexed by $y\in\{0,1\}^r$ such that, for their uniform empirical law $A$,
$$
  d_A(d)\ge(1-1/n)u_d \quad\text{for every }d,\qquad
  d_A(e_i)\le 2k/n \quad\text{for every data bit }i.               \tag{2}
$$
To see this, a nonzero $u_d$ is at least $1/n$. If the support of $d$ is nonempty and proper, fix one position inside and one outside. A uniform $k$-set contains just one of the two with probability $2k(n-k)/(n(n-1))$. Swapping the positions pairs opposite parities. The empty and full displacements are immediate.

Take $m$ independent samples. For a binomial count with mean $a$, the exponential moment at $t$ is at most $\exp(a(e^t-1))$ by $\ln(1+x)\le x$. Applying Markov's inequality with $t=\ln(1-\delta)$ bounds the lower-tail probability at $(1-\delta)a$ by $e^{-a\delta^2/2}$ for $0<\delta<1$, since $\delta+(1-\delta)\ln(1-\delta)\ge\delta^2/2$ by differentiation. At $t=\ln2$ the upper tail at $2a$ is at most $e^{-a/3}$. Hence the union of all failure events in (2) and all coincidences has probability at most
$$
         2^n e^{-n^2/2}+n e^{-mk/(3n)}
                               +m^2/(2\binom nk)=o(1).
$$
The last estimate uses $\binom nk\ge(n/k)^k\ge2^k$. This proves existence. Fix any such choice.

## 2. Turning the table into a sign

For the address use $r$ independent blocks of $\ell=2s^2+1$ fair bits, each giving one majority bit $Y_j$. Denote all address inputs by $a$. On the $N=n+r\ell$ inputs define
$$
                       f(x,a)=(-1)^{T_{Y(a)}\cdot x}.
$$
This is balanced since $k>0$. Taking the Fourier transform in the data first gives exactly the indicator $\mathbf1_{\{Y(a)=y\}}$ at data label $T_y$, and zero at other labels, by distinctness. These indicators are products of $(1\pm g_j)/2$ with $g_j=(-1)^{Y_j}$ balanced, hence all have the same **normalized squared** spectrum. It follows that
$$
   P=A\otimes B,\qquad
   B=\bigotimes_{j=1}^{r}\big[\tfrac12\delta_0+\tfrac12 p_{g_j}\big].
$$
Each indicator has squared norm $1/m$ and $B(0)=1/m$. This is an exact product in label space although the sign selects data by the address.

The individual data influences satisfy (2). Each address bit has influence half the majority pivotal probability $\binom{2s^2}{s^2}2^{-2s^2}=O(1/s)$ before taking this half, by the [central estimate](../mixtures/SQUARE.md). Thus $I=k+O(s^2)$ and the largest individual influence tends to zero. The actual entropy satisfies
$$
                H(P)=r\ln2+H(B)\le(r+r\ell)\ln2=O(s^3)=o(I).
$$
## 3. The feasible high-entropy comparison

Let $A'=(1-1/n)U+(1/n)\delta_0$ and $Q=A'\otimes B$. For every address displacement $b$ the Fourier expectation
$$
       \mathbb E_{R\sim B}(-1)^{R\cdot b}
             =\prod_{j=1}^r\frac{1+\mathbb E_{R_j\sim p_{g_j}}
                                   (-1)^{R_j\cdot b_j}}{2}
$$
is nonnegative. By (2), $d_{A'}(d)\le d_A(d)$. Multiplying the equivalent character inequalities by this nonnegative factor yields $d_Q(d,b)\le d_P(d,b)$ on the **entire** displacement cube. Also $Q(0)=1/(nm)$ whereas $P(0)=0$.

By feasibility and concavity,
$$
      \mathcal V(P)\ge H(Q)\ge(1-1/n)\ln\binom nk .
$$
For $k<n/2$,
$$
 \ln\binom nk\ge k\ln(en/k)-k^2/n-1-\ln k .
$$
Indeed $\ln(1-j/n)\ge-2j/n$ for the numerator factors with $j<k$, and $\ln(k!)\le\int_1^k\ln t\,dt+\ln k$. Since $I/k=1+O(1/s^2)$, $N/n=1+O(s^3/n)$ and $\ln(en/k)=O(s)$, this lower bound divided by $I$ differs from $\ln(eN/I)$ by $o(1)$. The upper estimate of [DUAL (2)](DUAL.md) finishes (1).

For a quantitative qualification consider a price $W$ as in DUAL and allow the **untruncated** charge $\ln Z$ at $v_P=1$. Write $\delta=1/(nm)$. Conditional comparison on $Q$ gives
$$
        \mathbb E_P W+\ln Z\ \ge\
                       H(Q)-h(\delta)+\delta\ln Z .
$$
Thus a linear upper price by this route on these signs would require a negative $\ln Z$ of magnitude at least of order $nm I\ln(n/k)$. The signed normalization and the term comparing the actual conditional spectrum to the pricing law can be important. This does not bound the optimal Boolean ratio itself.
