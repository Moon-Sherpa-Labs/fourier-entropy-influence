# Degree concentration and a common list with few missed positions

Use [MASKS](MASKS.md), with entropy in bits. There is a direct estimate for every nonempty $A$, including the full and empty-dimensional cubes. Set
$$
   W_0=\sqrt{2\ln2\,(b+7D)(6D+2)},\qquad
   M_1=3(W_0+11D+2).
$$
Then
$$
          \boxed{\ \mathbb E_{\sigma_A}\big|2|S|-b\big|\le M_1.\ } \tag{1}
$$
This also follows up to constants from [the transport estimate](COUPLING.md). The direct argument below gives a refinement for the particular predictors of MASKS.

## 1. One side in its partial Fourier basis

In a fixed fiber $A_y$ on side $U$ take $J=J_U(y)$ and $j=|J|$. Let $R$ be the intersection with $J$ of the spectral sample from this fiber. Then
$$
                  H(R)\ge j-H(X_J\mid Y=y)\ge j-3d_U(y).
$$
Indeed its law is the average of the normalized indicator spectra on $J$ after fixing the other spatial inputs, with the conditional distribution of those inputs under the uniform fiber. This follows by Parseval on the fixed coordinates, omitting empty subfibers. For a subfiber of size $s$, the largest probability is at most $s/2^j$ by the coefficient bound. Its entropy is at least $j-\log_2 s$. Average, use concavity of entropy and drop the extra conditioning on the other spatial inputs to prove the first inequality.

Under a uniform subset of $J$, the exponential moment of the absolute deviation of twice its degree from $j$ at $\lambda>0$ is at most $2 e^{j\lambda^2/2}$ by $\cosh\lambda\le e^{\lambda^2/2}$. The relative entropy to this law in natural units is at most $3(\ln2)d_U(y)$. Comparison with the exponentially tilted law and optimization in $\lambda$ give
$$
        \mathbb E\big|2|R|-j\big|
              \le\sqrt{2j\ln2\,(3d_U(y)+1)} .
$$
At $j=0$ the claim is immediate. Sum over both sides with their respective marginal mixtures. The sum of these mean deviations is at most $W_0$ by Cauchy–Schwarz and the bounds of MASKS. On side $U$ the remaining positions contribute at most $2d_U(y)$ in expectation to twice the degree and $|j-b_U(y)|\le3d_U(y)$. Thus the sum of the two mean absolute differences between twice the side degree and the corresponding fiber codimension is at most $W_0+10D$.

## 2. Three comparisons of projections

Take the unit vector $f=\mathbf1_A/\sqrt\mu$ in uniform $L^2$. Define four self-adjoint operators in this order,
$$
        T_0=2N_U,\qquad T_1=b_U(Y),\qquad
        T_2=b-b_V(Z),\qquad T_3=b-2N_V ,
$$
where $N_U,N_V$ multiply by the respective degrees in the Walsh basis, and $b_U,b_V$ act by multiplication in the input basis. Set undefined fiber codimensions to zero on empty fibers. Adjacent operators commute and so do the endpoints. All four need not commute.

Let $P_i(t)=\mathbf1_{\{T_i>t\}}$. By Cauchy–Schwarz for three vector differences,
$$
    \|(P_0(t)-P_3(t))f\|_2^2
       \le 3\sum_{i=0}^2\|(P_i(t)-P_{i+1}(t))f\|_2^2 .
$$
Integrate over real $t$. Each compared pair is diagonal in a common basis, and the integrated squared difference of two scalar threshold indicators is the distance between their values. For the endpoints the integral is the left side of (1). For the outer two comparisons the bases are respectively Fourier in $U$ and spatial in $V$, and spatial in $U$ and Fourier in $V$. Their combined integral is at most $W_0+10D$ by §1. For the middle pair the basis is spatial, and $b_U(Y)+b_V(Z)-b$ is the information density between the input halves, of mean absolute value at most $D+2$. This proves (1). Pairwise commutation at these four comparisons suffices. Assuming a single classical joint law with all four of these marginals would require additional justification.

## 3. Refining the list size

Under the actual predictor coupling of MASKS, for the first side,
$$
 \mathbb E(|J'_U|-2|S_U|)_+
       \le \mathbb E|J'_U\setminus J_U(Y)|
                +\mathbb E\big||J_U(Y)|-2|S_U\cap J_U(Y)|\big|.
$$
The first term is bounded by $M_0+8\mathbb E d_U(Y)$ by the second-draw argument, with $M_0\le D$. The second is covered by §1. Here the right side uses the original marginal experiment, sufficient because the left side is preserved when the two predictors are joined. Thus
$$
          \mathbb E(|J|-b)_+\le M_1+18D+W_0 =: M_2 .
$$
Use this in place of the mask-size Markov estimate in [MASKS §4](MASKS.md). For $0<\epsilon<1$ the same number of masks now suffices with size at most $b+4M_2/\epsilon$ each. Consequently at least $1-\epsilon$ of the spectral law lies at distance at most $44D/\epsilon$ from a fixed list of size at most
$$
       2^{b+4M_2/\epsilon}
             \left\lceil 2^{4(2D+1)/\epsilon+1}\ln(4/\epsilon)\right\rceil .
$$
When $D=o(b)$ and $b\to\infty$ the base-two logarithm is at most $b+o(b)$ for every fixed $\epsilon$, and also for $\epsilon=((D+1)/b)^{1/4}$ eventually. In the latter case both the missed fraction and the relative distance go to zero. The statements concern neighborhoods of the list. Exact membership for a fixed positive mass with only $2^{O(b)}$ labels remains unresolved in this work.
