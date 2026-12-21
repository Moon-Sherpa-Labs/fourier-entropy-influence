# How several transitions enter the entropy bound

This is the transfer step for [the symmetric-sign calculation](SYMMETRIC.md). All entropies in this note are in nats. The letter $h$ denotes binary entropy. Use a fair cube of dimension $n\ge1$ and a real sign $f(x)=g(|x|)$. Put
$$
 p(S)=\widehat f(S)^2,\quad v=1-p(0),\quad
 \mathcal R=\{r\in\{0,\ldots,n-1\}:g(r+1)\ne g(r)\}.
$$
Write $f_r=1-2\mathbf1_{\{|x|\le r\}}$ and use $p_r,v_r$ for the **spectral law and variance** of $f_r$. The binomial tail called $p_r$ in SYMMETRIC §2 will not be needed with that notation here. A constant has $\mathcal R=\varnothing$, $v=H=I=0$, and needs no conditional law. Assume $v>0$ until the endpoint discussion.

## 1. What happens to the cross terms

With $\epsilon_r=(g(r+1)-g(r))/2\in\{-1,1\}$ at transitions,
$$
        f=g(0)+\sum_{r\in\mathcal R}\epsilon_r(1+f_r).
$$
For $S\ne0$, the actual probability is
$$
 p(S)=\sum_{r\in\mathcal R}p_r(S)
    +2\sum_{r<s:\ r,s\in\mathcal R}
              \epsilon_r\epsilon_s\widehat f_r(S)\widehat f_s(S).
$$
The product terms can have either sign, even for the same profile. For example $n=2$, values $(+,-,+)$ give parity. At the two singletons, contributions to the amplitude cancel and $p$ is zero in place of the sum $1/2$. At the pair, $p=1$ exceeds $1/2$. Thus no coefficientwise domination by that sum is being used.

For two vertices $x,y$ define $N(x,y)$ as the number of indices in $\mathcal R$ separating the two weights, with the lower weight included and the upper excluded. This concerns the endpoints only. Then
$$
 \mathbf1_{\{f(x)\ne f(y)\}}=N(x,y)-2\lfloor N(x,y)/2\rfloor .
$$
On an edge $N\le1$, which proves $I(f)=\sum_r I_r$ in the usual flip convention. For two independent uniform vertices,
$$
          v=\sum_r v_r-C_V,\qquad C_V=4\mathbb E\lfloor N/2\rfloor .
$$
Indeed the disagreement probability for independent vertices is $v/2$. For the even-step simple walk of [WALK §1](WALK.md), let $N_j=N(X_0,X_{2j})$ with the initial vertex uniform, $c_j=1/[2j(2j-1)]$, and $M(f)=\mathbb E_p\, n h(|S|/n)$. Then
$$
       M(f)=\sum_r M(f_r)-C_M,\qquad
       C_M=4n\sum_{j\ge1}c_j\,\mathbb E\lfloor N_j/2\rfloor .
$$
To verify this from the spectrum, on a label of degree $d$ the one-step eigenvalue is $1-2d/n$. Integrating the series for $\operatorname{atanh}$ gives $h((1-z)/2)=\sum_{j\ge1}c_j(1-z^{2j})$ for $|z|\le1$, by absolute convergence and continuity. Thus $M(f)=2n\sum c_j\Pr(f(X_0)\ne f(X_{2j}))$. Insert the parity identity. All sums converge since $N_j\le n$ and $\sum c_j=\ln2$. The nonnegativity of $C_M$ applies to the indicated weighted sum over labels, with no assumption on individual pairs of Fourier amplitudes.

## 2. Exact entropy identity and the inequality used

For $\lambda\ge0$ on the nonempty labels set
$$
 Z_\lambda=\sum_{S\ne0}\exp[-\lambda n h(|S|/n)],\qquad
 q_\lambda(S)=\exp[-\lambda n h(|S|/n)]/Z_\lambda .
$$
Thus $Z_\lambda\ge1$ from the full label. Let $p^+$ be $p$ conditioned off zero and put $\mathcal D_\lambda(f)=v\,{\rm KL}(p^+\Vert q_\lambda)$, zero at $v=0$. Nonnegativity follows from $\ln t\le t-1$ on the positive support. The chain rule and substitution give the **identity**
$$
 \begin{split}
 H(f)&=h(v)+v\ln Z_\lambda+\lambda M(f)-\mathcal D_\lambda(f)\\
     &=h(v)+\sum_r[v_r\ln Z_\lambda+\lambda M(f_r)]
        -C_V\ln Z_\lambda-\lambda C_M-\mathcal D_\lambda(f).
 \end{split}                                                       \tag{1}
$$
In particular subtracting $\sum_r H(f_r)$ gives
$$
 h(v)-\sum_r h(v_r)-C_V\ln Z_\lambda-\lambda C_M
                  +\sum_r\mathcal D_\lambda(f_r)-\mathcal D_\lambda(f).
$$
The sum of threshold relative entropies here has a **positive** sign. Dropping it in an upper estimate is unjustified. No subadditivity of threshold Fourier entropies is required.

For $R_\lambda(t)=t(1+\ln Z_\lambda-\ln t)$, $R_\lambda(0)=0$, (1) implies
$$
 \boxed{\displaystyle
 H(f)\le\sum_{r\in\mathcal R}
          [R_\lambda(v_r)+\lambda M(f_r)]-\lambda C_M
                      -\mathcal D_\lambda(f).}                    \tag{2}
$$
Indeed $h(v)\le v(1-\ln v)$ since $-(1-v)\ln(1-v)\le v$, including $v=1$. $R_\lambda$ is nondecreasing on $[0,1]$ and $R_\lambda(t)/t$ is decreasing. Put $s=\sum v_r\ge v$ and $t_r=vv_r/s$. Then $\sum R_\lambda(v_r)\ge\sum R_\lambda(t_r)\ge R_\lambda(v)$ by $t_r\le v$. This also handles $s>1$. For constants (1) and (2) hold by zero terms. At $n=1$ the only nonempty label is full and $Z_\lambda=1$. The empty cube is constant and is handled separately.

## 3. Quantifiers of the finite certificate

Apply (2) once with $\lambda=0$ and once with $\lambda=1$, dropping the two nonnegative losses. Use $\ln Z_0=\ln(2^n-1)\le n\ln2$. This gives exactly the two entire sums in [SYMMETRIC (3)](SYMMETRIC.md). The choice of bound is made **once for the whole function**. Lower margins on each threshold are measured against $4\ln(2) I_r$. Each reflected index can occur at most twice. If no index reaches the switch, the $\lambda=0$ margins are all nonnegative. Otherwise a single index at or above the switch has a $\lambda=1$ margin at least the sum of all possible negative $\lambda=1$ margins, including both reflections. Other such large indices add nonnegative margins. This proves the result for arbitrary configurations of transitions. The certificate never needs to infer an inequality for $f$ just from bounds on the separate $H(f_r)$.
