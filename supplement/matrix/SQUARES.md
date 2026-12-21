# Entropy of a sign matrix from its mixed square faces

This is a mathematical derivation for review. It gives a dimension-independent constant for a cost involving pairs of directions. That cost can be arbitrarily large relative to the desired first-order influence, even after permuting rows and columns. The distinction is important for the universal problem.

## 1. Definitions and the link to Fourier entropy

Take $f(x,y)\in\{-1,1\}$ on independent uniform binary cubes of dimensions $a,b$, both allowed to be zero. Let
$$
 F_{xy}=2^{-(a+b)/2} f(x,y),\qquad
 E(f)=-\operatorname{tr}(F^*F\log_2 F^*F).
$$
Use $0\log 0=0$. The squared singular values sum to one. The same entropy results from $FF^*$. Permuting rows or columns or multiplying any of them by a sign preserves $E$. Write $I_X,I_Y$ for the ordinary sums of coordinate flip probabilities on each side. As always, an internal edge contributes zero, and an undirected changing edge contributes two oriented endpoints to the numerator of the influence in [the cube convention](../extremal/NORMALIZATION.md).

For a sign $g$ on $n$ bits set $f(x,y)=g(x+y)$ with binary addition. The orthogonal matrix with entries $2^{-n/2}\chi_S(x)$ diagonalizes $F$ with diagonal entries $\widehat g(S)$, by changing variables to $x+y$. Hence
$$
                     E(f)=H(g),\quad I_X=I_Y=I(g).                 \tag{1}
$$
For any sign matrix, measuring the rows of $F$ in the Walsh basis gives the diagonal of a conjugate of $FF^*$. This is the marginal $p_X$ of the full Fourier law by Parseval on the columns. The diagonal is a doubly stochastic mixture of the eigenvalues, with weights the squared absolute entries of a unitary change of basis. Concavity of entropy gives
$$
                    E(f)\le\min\{H(p_X),H(p_Y)\}\le H(f).
$$
In particular, for $C_*=\sup H(g)/I(g)$ and $C_{\rm mat}=\sup E(f)/(I_X+I_Y)$ over all nonconstant signs in the respective questions,
$$
              C_*/2\le C_{\rm mat}\le C_* ,
              \qquad 2 C_{\rm mat}\le C_*+2/\ln2.                 \tag{2}
$$
The last estimate follows from $H(p_X)\le C_* I_X+(2/\ln2)I_Y$ by the [block inequality](../extremal/BLOCKS.md) and the same estimate with $X,Y$ swapped. The statements allow infinity, with the estimates using $C_*$ needed only when it is finite. For a fixed ambient dimension the forward estimate can use the largest ratio up to that dimension. The lift in (1) doubles the dimension. Finiteness is equivalent, and this alone gives no finite value.

## 2. Conditional row disagreements

Let $e_i,e_j$ denote unit directions on their respective sides. Put
$$
 \begin{aligned}
  p_i(x)&=\Pr_y[f(x,y)\ne f(x+e_i,y)],\\
  q_j(y)&=\Pr_x[f(x,y)\ne f(x,y+e_j)],\\
  Z_{ij}(x,y)&=\mathbf1_{\{ f(x,y)f(x+e_i,y)f(x,y+e_j)f(x+e_i,y+e_j)=-1\}},\\
  b_{ij}&=\mathbb E Z_{ij},\qquad B=\sum_{i=1}^a\sum_{j=1}^b b_{ij}.
 \end{aligned}
$$
Here $p_i(x)$ ignores $x_i$ and $q_j(y)$ ignores $y_j$. A fixed pair $(i,j)$ defines parallel square faces of the input cube. $b_{ij}$ is their fraction with odd sign product. Each mixed direction pair occurs once in $B$. Neither $B$ nor the entropy of the singular values is defined by counting the internal edges of a sign class.

We prove the sharp estimate
$$
 \boxed{\quad
 E(f)\le\min\left\{\sum_i\mathbb E_x h_2(p_i(x)),
                    \sum_j\mathbb E_y h_2(q_j(y))\right\}
 \le B .\quad}                                                       \tag{3}
$$
In fact each of the two sums is at most $B$. Only the first comparison requires a matrix calculation.

Let $v_x=(2^{-b/2}f(x,y))_y$, $\rho_x=v_xv_x^*$, so $\mathbb E_x\rho_x=F^*F$. Write $S$ for the base-two entropy of the eigenvalues of a positive matrix of trace one. For two such matrices let
$$
   J(A,B')=S((A+B')/2)-\tfrac12 S(A)-\tfrac12 S(B').
$$
This function is jointly convex, as proved below. Average $\rho_x$ over all coordinates after the first $k$ row bits, and take the entropy of the resulting matrix averaged over the $k$ fixed values. As $k$ runs from zero to $a$, the total drop is $E(f)$ since individual $\rho_x$ are rank one. The drop at each bit is the mean $J$ of two matrices averaged over the common suffix. By joint convexity it is at most the mean $J$ when the suffix is fixed to the same value in both branches. For two unit vectors $u,v$ the average of their rank-one projections has its nonzero eigenvalues among $(1\pm|\langle u,v\rangle|)/2$, by the two-column Gram matrix. Adjacent rows have inner product $1-2p_i(x)$. This gives the first sum, and transposition gives the other.

**Proof of convexity.** For positive definite $A,D$ write $\mathcal L_D(V)=DV$, $\mathcal R_A(V)=VA$ on matrices with Hilbert–Schmidt inner product. These maps are positive, self-adjoint and commute. Using natural logs, the scalar integral for $-\ln u$ gives
$$
 \operatorname{tr} A(\ln A-\ln D)
 =\int_0^\infty\left[
    \langle A,(\mathcal L_D+t\mathcal R_A)^{-1} A\rangle
              -\frac{\operatorname{tr}A}{1+t}\right]dt .
$$
Indeed the left side is the quadratic form of $-\ln(\mathcal L_D\mathcal R_A^{-1})$ at $A^{1/2}$, by the commuting spectral decomposition. In the resolvent term insert $\mathcal R_A^{1/2}$ on both sides to obtain the stated form. For any strictly positive operator $K$, the form $\langle A,K^{-1}A\rangle$ equals the supremum over $V$ of $2\Re\langle V,A\rangle-\langle V,KV\rangle$ by completing the square. The integral on every compact interval therefore gives a convex function of $(A,D)$, and the limit is convex. For $D=(A+B')/2$, average this expression for $A$ and $B'$ with the same $D$ and divide by $\ln2$. The result is $J$. For singular states first mix both with a positive amount of the normalized identity and pass to the limit by continuity of entropy. No inverse is taken on a singular state.

For the second comparison in (3), fix $x,i$ and use the sign $u(y)=f(x,y)f(x+e_i,y)$. Its negative mass is $p_i(x)$, and its influence in direction $j$ is $\mathbb E_y Z_{ij}(x,y)$. For any sign $u$ the entropy of its output is at most $I(u)$ by the entropy chain rule. Specifically, write the mutual information of all the independent input bits with the output as a sum of the information of each current bit conditional on preceding bits. Conditioning also on the remaining independent input bits can only increase each summand. A fully conditioned bit supplies one bit exactly for a changing edge. Average and sum to obtain $\sum_i\mathbb E h_2(p_i)\le B$. The identical argument applies to the columns.

## 3. Two limitations

First, for the lift (1), $p_i$ and $q_i$ are constant and equal to $I_i(g)$. Thus (3) returns $H(g)\le\sum_i h_2(I_i(g))$ before the square estimate. This is the familiar entropy bound by one-bit marginals. The benefit of the matrix argument on a general split is conditioning on the other bits on the same side.

Second, consider $g=1-2\mathbf1_{\{0\}}$ with $n\ge2$, $N=2^n$. The matrix of signs for (1) has one negative entry in each row and in each column. This remains true under arbitrary permutations of rows and columns. Each pair of rows differs at two columns, so $p_i(x)=2/N$ and $I_X=I_Y=2n/N$. The sign of their pointwise product has two exceptional vertices on the column cube. Their one possible internal edge gives zero influence, so its total influence is either $4(n-1)/N$ for adjacent vertices or $4n/N$ otherwise. Thus every such ordering has
$$
                     B\ge4n(n-1)/N=(n-1)(I_X+I_Y).
$$
The natural ordering attains equality. Multiplying by separate row or column signs also leaves $B$ unchanged, although it may change the ordinary influence. The entropy of the conditional row disagreements divided by the original $I_X+I_Y$ is $(N/4)h_2(2/N)$, which diverges too. Therefore even optimizing the ordering on the two vertex sets cannot give a general linear comparison to the original influence via either cost in (3). The actual entropy is that of a single point flip in (1) and has bounded ratio.

[The stability calculation](STABILITY.md) identifies all equality cases for $E=B$ and gives a quantitative bound when the gap is small.
