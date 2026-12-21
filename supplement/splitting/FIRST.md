# A random first coordinate and the cost of a rare switch

## 1. The entropy of one randomly chosen member of a Fourier label

Let $S$ have the squared spectrum of a Boolean sign. Output a sentinel if $S$ is empty, otherwise choose one member uniformly. The output $Z$ has entropy
$$
                      H(Z)\le (3+1/e) I(f)/\ln2                       \tag{1}
$$
in bits. This concerns one position, not the whole sample.

For a proof put $\mu_i=I_i(f)$ and take the signed derivative $h_i$ on the other inputs with values $0,\pm1$. Its mean square and first absolute moment are both $\mu_i$. For $0\le t<1$ write $g=T_{\sqrt{1-t}} h_i$, where $T_\rho$ multiplies the degree-$k$ coefficients by $\rho^k$. Equivalently it averages over independent input flips of probability $(1-\rho)/2$, so $\mathbb E|g|\le\mu_i$. Put
$$
 s_i(t)=\mathbb E g^2=\sum_{S\ni i} p_S(1-t)^{|S|-1},\qquad
 q_i=\Pr(Z=i)=\int_0^1s_i(t)\,dt .
$$
Omit zero influences. By Jensen under density $g^2/s_i$ and the [two-point logarithmic Sobolev proof](../smoothing/THINNING.md) in nats,
$$
 s_i\ln(s_i/\mu_i^2)\le
 \mathbb E g^2\ln(g^2/s_i)\le 2\sum_T |T|\widehat g(T)^2=-2(1-t)s'_i(t).
$$
Thus $y=\ln(s_i/\mu_i^2)$ satisfies $y'\le-y/[2(1-t)]$. Dividing by $\sqrt{1-t}$ shows $y/\sqrt{1-t}$ is nonincreasing. Starting at $s_i(0)=\mu_i$ gives
$s_i(t)\le\mu_i^{2-\sqrt{1-t}}\le\mu_i^{1+t/2}$. In particular $q_i\ln(1/\mu_i)\le2\mu_i$, including $\mu_i=1$. Since $q_i\ln(\mu_i/q_i)\le\mu_i/e$, the contribution from nonsentinel outcomes is at most $(2+1/e)I$ in nats. The sentinel contributes at most $1-p_\emptyset\le I$, proving (1).

If the members are uniformly permuted and the list padded by sentinels, the same proof bounds the entropy of each specified position. Its mass at $i$ is at most $q_i$. Summing (1) for a fixed number of positions costs that number of copies of the bound. It does not supply a uniform estimate on all positions together. Conditioning on earlier members can change the derivative law used in the proof. For instance for a one-exception sign on $n$ bits the law conditional on a specified bit being present is uniform on the remaining labels. It arises from a normalized one-point indicator on the remaining inputs, whose first absolute moment is strictly below its mean square of one for $n>1$. This breaks the precise derivative normalization if it is imposed on every subsequent state. The example does not refute a different conditional argument.

## 2. A rank-two split can have a logarithmic loss

For a split of the coordinates into two groups $X,Y$ let
$$
 \Delta=H(f)-\mathbb E H(f|X)-\mathbb E H(f|Y),
$$
where $f|X$ means fixing all $X$ inputs uniformly. Let $(\lambda_j)$ be the squared singular values of the matrix of sign values divided by the square root of its number of entries, ordered decreasingly. They sum to one. A candidate bound charges a constant times
$\delta[1+H((\lambda_j/\delta)_{j\ge2})]$, with $\delta=1-\lambda_1$ and zero charge at $\delta=0$. It treats an exceptional component of very small weight as costing order its weight if that component has rank one. This candidate fails.

Take $m\ge2$ even, $N=2^m$, $p=1/N$, $x\in\mathbb F_2^m$, $y\in\mathbb F_2$ and
$$
 u(x)=(-1)^{x_1x_2+x_3x_4+\cdots+x_{m-1}x_m},\qquad
 f(x,y)=u(x)(-1)^{\mathbf1_{\{x=0\}}y}.
$$
All $\widehat u(T)$ have magnitude $1/\sqrt N$ by the product of the two-bit transforms and $u(0)=1$. The two columns have normalized Gram matrix
$\frac12\left(\begin{smallmatrix}1&1-2p\\1-2p&1\end{smallmatrix}\right)$, so the weights are $1-p,p$. The proposed charge before its constant factor is just $p$.

The joint Fourier coefficients in the two $y$ labels are $\widehat u(T)-p$ and $p$. The $y$ frequency bit has probability $p$ of one, with uniform conditional law on $T$ there. When it is zero the law on $T$ is $Q_T=(\widehat u(T)-p)^2/(1-p)$. Hence
$$
 H(f)=h_2(p)+p m+(1-p)H(Q).
$$
For any law $Q$ on $N$ atoms, $m-H(Q)\le N\sum_T (Q_T-p)^2/\ln2$ by $\ln z\le z-1$. Here $\sum_T\widehat u(T)=1$ and $\sum_T\widehat u(T)^2=1$, so the right side is $4p/[(1-p)\ln2]$. Fixing $x$ leaves a one-bit character, while fixing $y$ leaves $u$ or $u-2\mathbf1_{\{0\}}$. The latter law has masses $(\widehat u(T)-2p)^2$, with entropy deficit at most $16p(1-p)/\ln2$ by the same calculation. Thus
$$
      h_2(p)-4p/\ln2\le\Delta\le h_2(p)+8p/\ln2 .
$$
In particular $\Delta/p$ is unbounded. The joint activation probability of the two frequency groups is $p(1-p)$, also too small to pay this loss. For the influence calculation, in $u$ the edge from zero is nonchanging in every direction, so flipping the single vertex **increases** each influence by $2p$ on the $y=1$ branch. Including the $y$ direction gives $m/2+(m+1)p$.

For the opposite sign of the loss, let $f(x,y)=g(x+y)$ with equal-sized groups and binary vector addition. Its joint spectrum is supported on $(T,T)$ with weights $\widehat g(T)^2$. Fixing either group leaves a translate of $g$. Thus $\Delta=-H(g)$. Neither example provides large FEI ratios from the split mechanism.
