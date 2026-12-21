# A trace formula on changing edges

**Status.** The identities and bounds here have direct proofs. They give necessary conditions for Boolean Fourier laws. No dimension-free bound on Shannon entropy follows here. No priority claim or independent certification is intended.

For background, [Huang's proof of the sensitivity conjecture](https://arxiv.org/abs/1907.00847) uses a signed cube adjacency squaring to a scalar. The connection of Fourier degree to trees and walks in the sensitivity graph is also studied in [Gopalan, Servedio, Tal and Wigderson](https://www.math.ias.edu/~avi/PUBLICATIONS/GopalanSeTaWi2016.pdf). The derivations below include all the linear algebra used here.

## 1. Local setting

Let $f$ take values in $\{-1,1\}$ on $\{0,1\}^n$. Fix a nonempty $T\subseteq[n]$, order its $k$ directions locally as $1,\ldots,k$, and fix the assignment $y$ off $T$. Throughout the face write $x$ for the $k$ free bits, $\chi(x)=(-1)^{|x|}$ and $g(x)=f(x,y)\chi(x)$. Define
$$
D_T f(y)=2^{-k}\sum_x g(x).
$$
In the full cube $\chi_T(X)=(-1)^{\sum_{i\in T}X_i}$. Thus $\mathbb E_y D_T f(y)=\widehat f(T)$ and $\mathbb E_y(D_T f(y))^2=\sum_{U\supseteq T}\widehat f(U)^2$ by orthogonality. All probabilities are uniform on input points unless otherwise specified.

Use real symmetric signed flips
$$
\Gamma_i e_x=(-1)^{\sum_{j<i}x_j} e_{x\oplus e_i},
\qquad A=\sum_i z_i\Gamma_i,\qquad r=\sum_i z_i^2 .
$$
Here the first $e_x$ denotes a basis vector indexed by an input and $x\oplus e_i$ means flipping coordinate $i$. Each flip squares to the identity. For two different directions swapping their order changes exactly one sign. Thus $A^2=r\,\mathrm{Id}$ for any real weights.

Let $F,G$ be the diagonal matrices of $f$ and $g$ on the face, respectively. Set
$$
B=(A-FAF)/2,\qquad L=(A+FAF)/2.
$$
The matrix $B$ keeps the changing edges and $L$ keeps the unchanged edges. On the former $g$ is constant, and on the latter $g$ changes. It follows that
$$
GB=BG,\quad GL=-LG,\quad B^2+L^2=r\,\mathrm{Id},\quad BL=-LB.
$$
For the last two identities square $B+L=A$ and $L-B=FAF$. For any integer $j\ge1$, cyclically moving one $L$ in $\operatorname{tr}(G L^{2j})$ past $G$ negates the trace. Expanding $B^{2m}=(r\,\mathrm{Id}-L^2)^m$ now gives
$$
\boxed{\operatorname{tr}(G B^{2m})=r^m\operatorname{tr}G}\qquad(m\ge1).
$$
## 2. Walks with two steps in each direction

Let $W_T(x,y)$ be the diagonal coefficient $[\prod_{i\in T}z_i^2](B^{2k})_{xx}/k!$. Equivalently sum signs of all walks starting at $x$ along changing edges of this face that use each direction exactly twice, then divide by $k!$. They are automatically closed. Joining the two occurrences of each letter by a chord, the sign is $(-1)^{\#\text{ crossing pairs}}$. Indeed, moving one occurrence next to its mate costs a minus sign for each intervening different letter. A pair nested inside contributes two moves and a crossing contributes one, after which the equal flips cancel. This computation uses the signed flips for the particular admissible walk.

Extracting the coefficient at $m=k$ gives
$$
D_T f(y)=2^{-k}\sum_x g(x) W_T(x,y).
$$
In particular a nonzero top coefficient on this face forces at least one such walk. This argument does not assert the existence of a tree using each direction exactly once. The two traversals in a direction can use distinct edges.

Every diagonal monomial is even in each variable because the walk closes. Thus inclusion-exclusion, evaluating at $z=\mathbf1_R$ for all $R\subseteq T$, picks out exactly the stated coefficient. At that specialization $0\preceq B^2\preceq |R|\,\mathrm{Id}$. Hence
$$
|W_T|\le (k!)^{-1}\sum_{R\subseteq T}|R|^k\le (2e)^k.
$$
**Two failures of positivity.** Index the vertices by binary masks with the least significant bit first. Put $g=1$ on $K$ and $g=-1$ elsewhere and use $f=g\chi$. In both examples $K$ is a connected component of the changing edges. Direct enumeration in [witnesses.py](witnesses.py) gives the following integer values before division by $k!$.

* For $k=5$ and $K=\{0,1,2,3,4,9,18\}$, values at $0,1,2,3$ are $2,0,0,-2$ and the other three values on $K$ are zero. Thus even a nonzero Fourier coefficient can have individual negative walk sums in its representation.
* For $k=6$ add $35$ to this set. The four vertices of the square each contribute $-4$ and its four attached leaves each contribute $-2$. The component total is $-24$. In fact the only contributing walks on this component traverse the square in cyclic order and make one forced excursion to each leaf. Each sign is negative because the square directions interlace once. There are two orientations and twelve cyclic starting positions. At a given corner there are two possible positions per orientation and at a leaf there is one.

## 3. A nonnegative replacement

Assume $r>0$. Let $P$ be the orthogonal projection onto $\ker L$. Equivalently it is the spectral projection of $B^2$ at $r$, since $L^2=r\,\mathrm{Id}-B^2$. The limit of $(B^2/r)^m$ is $P$. Thus $\operatorname{tr}(GP)=\operatorname{tr}G$. For $q_T(x,y)=P_{xx}$ we get
$$
0\le q_T(x,y)\le \frac{(B^2)_{xx}}r=
  \frac{\sum_{i\in T}z_i^2\,\mathbf1_{\{i\text{ changes }f\text{ at }(x,y)\}}}{r}\le1,\qquad
D_T f(y)=2^{-k}\sum_x g(x) q_T(x,y).
$$
The inequality follows by comparing eigenvalues of $P$ and $B^2/r$. These identities hold for every face and any choice of nonzero weight vector on that face. In either representation one can multiply the face identity by any character on the fixed coordinates and average. Thus $\widehat{f q_T}(U)=\widehat{f W_T}(U)=\widehat f(U)$ for **every** $U\supseteq T$.

Suppose all the weights are nonzero. Let $K$ be a component of the graph of changing edges on this face. The matrix $B$ is block diagonal over such $K$. If direction $i$ never occurs on $K$, the block stays unchanged on setting $z_i=0$ and its squared norm is at most $r-z_i^2$. It cannot support any of $P$. Write $M_T(X)$ for the event that the component of $X$ on its $T$-face uses every direction of $T$. We have $q_T=0$ off $M_T$. On each component $g$ has a constant value $g_K$, so
$$
\sum_K g_K b_K=\sum_x g(x),\qquad b_K=\operatorname{rank}(P|_K).
$$
In particular at least $2^k |D_T f(y)|$ vertices of the face lie in components using all the directions. The rank $b_K$ can also be calculated as
$$
b_K=|K|-\operatorname{rank} A[K^c,K].
$$
Indeed for a vector $u$ supported on $K$, the unchanged edges carry $Lu$ to the complement and all edges leaving $K$ are unchanged. Thus $Lu=0$ exactly when the displayed rectangular matrix kills its coordinates on $K$. Because $P$ is block diagonal the dimensions add.

For $r>0$ each $b_K$ is even. On the projected space $B$ is invertible with square $r\,\mathrm{Id}$ and exchanges the even and odd vertex subspaces because every edge reverses parity. The subspaces are preserved by $P$ since it is a function of $B^2$. Thus they have equal dimension there.

For any chosen $i\in T$, let $z_i=1$ and the other weights tend to zero through positive values. The support condition holds at each positive choice, so the diagonal upper bound gives
$$
|D_T f(y)|\le \Pr_x[M_T(x,y),\,i\text{ changes }f\text{ at }(x,y)].
$$
This argument only takes a limit on the scalar right-hand side. A discontinuity of the projection at a zero weight is harmless. It also works with the best $i$ chosen separately on each face. Consequently for any fixed $i\in T$,
$$
\max\left\{\max_{U\supseteq T}|\widehat f(U)|,\ \sum_{U\supseteq T}\widehat f(U)^2\right\}
\le \mathbb E_y |D_Tf(y)|\le \Pr_X[M_T(X),\, i\text{ changes }f\text{ at }X].
$$
The first line uses $|D_T f|\le1$. For $k=1$ the induced upper-set mass equals the flip probability exactly.

## 4. Products

On disjoint blocks, if $f=f_1f_2$ order the face directions by block. Denote the parity diagonal of the first block by $J_1$. Then
$$
B=B_1\otimes\mathrm{Id}+J_1\otimes B_2,\qquad
B^2=B_1^2\otimes\mathrm{Id}+\mathrm{Id}\otimes B_2^2.
$$
Changing an input in its own block changes the product precisely when that factor changes. The two terms of $B$ anticommute because $J_1$ anticommutes with $B_1$. Thus when each weight is nonzero the top projection is the tensor product of the two projections. Extracting the coefficient of the product of all squared variables in the binomial expansion also gives $W_T=W_{T_1}^{f_1} W_{T_2}^{f_2}$. An empty block has diagonal weight one in both formulas. The identity is independent of the choice of order since closed-walk signs are.

**Limitation.** Different $T$ can charge the very same input many times. Even for a sign with one exceptional vertex, every $T$ has a component there using all directions in $T$. The individual upper-set estimates do not constitute an entropy estimate. In particular the normalized projection diagonals for different $T$ are not asserted to be the joint inclusion probabilities of any random subset.
