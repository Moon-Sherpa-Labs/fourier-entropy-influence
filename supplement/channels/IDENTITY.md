# A restriction identity with arbitrary noisy observations

Use nats. For a sign $f$ on independent fair signs let $a_S=\mathbb E f(x)\prod_{i\in S}x_i$ and let $S$ have law $p_S=a_S^2$. Use the same symbol for a set and its vector of membership bits. Then $I_i=\Pr(i\in S)$ is the probability that flipping input $i$ changes $f$ by Parseval on its signed half-difference. Write $I=\sum I_i$, $H=H(S)$, and use $\mathsf I$ for mutual information. On the undirected input cube each changing edge contributes at both endpoints, each internal edge contributes zero.

Pass each $S_i$ through its own fixed stochastic channel $K_i$ with finite output alphabet, independently given $S$. Let $Y$ be the output vector. Define
$$
 W_K(f)=\mathsf I(S;Y),\quad R_K(f)=H(S\mid Y),\qquad
 D(B)=H(B)-\sum_i H(B_i\mid B_{-i}).
$$
These are unconditional numbers, including any averaging over the channel. $D$ is the dual total correlation. By the chain rule it equals $\sum_i \mathsf I(B_i;B_{>i}\mid B_{<i})$, so is nonnegative. Under a product of channels $D(Y)\le D(S)$. To prove monotonicity, process one coordinate at a time. Put that coordinate **last** in the chain identity so earlier conditioning sets are unchanged. Every affected term then has it among the variables after the current one, and data processing applies with the conditioning unchanged. Equivalently the drop on replacing $B_k$ by $Y_k$ is
$$
       \sum_{j\ne k}\mathsf I(B_j;B_k\mid B_{-\{j,k\}},Y_k).
$$
This follows directly from $D(B)=H(B_{-k})-\sum_{j\ne k}H(B_j\mid B_{-j})$. It also covers a one-coordinate vector.

## 1. Complementary exact differences

For a functional $L$ write $\Delta_i L=L(f)-\frac12\sum_{x=\pm1} L(f|_{x_i=x})$ dropping the channel at $i$ in the children. For each index $i$ introduce an experiment **specific to that index**. On pairs $T,T+i$, $T\not\ni i$, use $a=a_T$, $b=a_{T+i}$, $w=a^2+b^2$. The law of $(X_i,S_{-i})$ is
$$
         \Pr(X_i=x,S_{-i}=T)=\tfrac12(a+xb)^2 .
$$
It is normalized, has a fair first marginal by the Boolean property, and the other marginal is the original one with masses $w$. Apply the other channels to $S_{-i}$ to obtain $Y_{-i}$. Write
$$
       U_i(K)=\mathsf I(X_i;Y_{-i}),\qquad U_i=\mathsf I(X_i;S_{-i}).
$$
There is no assumption of a simultaneous joint distribution of all these experiments.

Then the following two identities hold, including zero masses.
$$
 \begin{split}
     \sum_i\Delta_i W_K-W_K
                   &=\sum_i U_i(K)-D(Y),\\
     \sum_i\Delta_i R_K-R_K
                   &=\sum_i[U_i-U_i(K)]-[D(S)-D(Y)].              \tag{1}
 \end{split}
$$
Both right sides are differences of nonnegative quantities. Indeed the output on the other sites given $X_i=x$ is exactly the output generated from the restricted sign. Thus
$$
 \Delta_i W_K=H(Y_i\mid Y_{-i})-H(Y_i\mid S_i)+U_i(K).
$$
The child noise entropies average to the original ones at all other sites. Sum and use $H(Y\mid S)=\sum_i H(Y_i\mid S_i)$. Apply the result also to the identity channels for which $W=H$, then subtract. In particular these equations keep the loss of conditional information about the input bit and the loss of dual total correlation distinct.

For the binary entropy $h$ put $\psi(m)=\ln2-h((1+m)/2)$. Under the pair law define $L_i(T)=2ab/w$ for $w>0$, zero for $w=0$. This is the conditional mean of $X_i$. Thus
$$
 U_i(K)=\mathbb E\psi(\mathbb E[L_i(T)\mid Y_{-i}]),\qquad
       0\le U_i(K)\le U_i\le2\sum_T\min(a^2,b^2)\le2I_i.         \tag{2}
$$
Use Jensen and $\psi(m)\le1-\sqrt{1-m^2}$, obtained by integrating $\operatorname{atanh}(m)\le m/\sqrt{1-m^2}$ on $[0,1)$. More precisely, for $Z=\mathbb E[L_i(T)\mid Y_{-i}]$,
$\mathbb E Z^2/2\le U_i(K)\le(\ln2)\mathbb E Z^2$ by the positive series for $\psi$. The sign of the product $ab$ can matter significantly after observation.

## 2. Integrating

Retain each coordinate with probability $r$, fixing the others to fair values independently. Write $g_r$ for the resulting sign and keep the channels only on retained sites. For either functional $L=W_K,R_K$ put $B_L(r)=\mathbb E L(g_r)/r$. Differentiate in separate retention probabilities and then set them all equal. This gives
$$
 r^2 B'_L(r)=\mathbb E\left[\sum_{i\text{ retained}}\Delta_i L(g_r)-L(g_r)\right].
$$
Every sign on at most one bit has just one positive Walsh probability. Hence $B_L(0)=0$ by polynomial continuation and $L(f)$ is the integral of the corresponding right side of (1) divided by $r^2$ on $0<r<1$. The separate terms are integrable at zero since both support sizes zero and one give zero. Adding these expressions gives the ordinary signed formula of [FLOW](../splitting/FLOW.md), converted to nats.

For a nonconstant sign maximizing $L/I$ through its own dimension with the same channel at every site, $\Delta_i L\ge (L/I) I_i$ since the mean child influence is $I-I_i$. Thus for a maximizer of $W_K/I$, $D(Y)\le\sum_i U_i(K)$. For a maximizer of $R_K/I$, $D(S)-D(Y)\le\sum_i[U_i-U_i(K)]$. These are two separate claims. An entropy maximizer need not maximize either term individually. At such a maximizer the old conclusion $D(S)\le2I$ always holds.
