# Random fair faces, the linear error and rare inputs

The following estimates apply to **one arbitrary sign gate**, at any finite arity and any product bias. They improve the constant in [GATES §3](GATES.md) and control low-level coefficient tails by the excess of influence over variance. These are written mathematical arguments. The estimates do not use a search or an assumption on FEI.

Use $b_S=\mathbb E\partial_S g$, $v_S=\prod_{i\in S}(1-x_i^2)$, $w_S=v_S b_S^2$ as in GATES. Put $h_i=|b_i|$, $R=\sum_{|S|\ge2}w_S$, and
$$
 D=I_x(g)-V_g=\sum_{|S|\ge2}(|S|-1)w_S,
   \qquad I_x(g)=\sum_i v_i\pi_i.
$$
The raw derivatives use the uniform signed average in the differentiated directions. All other expectations use the specified bias. Substitute constant inputs first. On a fair cube $I_x$ is the original flip influence.

## 1. A projection of a biased gate to a random fair sign

Independently for each coordinate draw two independent copies of its input. If equal fix that value. If different leave the bit free with a new independent fair input of its own. Write $B$ for the free set and $f$ for this restricted sign. Thus $\Pr(i\in B)=v_i/2$, and conditional on $T\subseteq B$ the mean of $\widehat f(T)$ is $b_T$. The rare values of the exterior inputs have not been made fair. They have been represented by the sampled mask and the fixed values.

For every $T$ one has the exact identity
$$
        \mathbb E[\mathbf1_{\{T\subseteq B\}}\widehat f(T)^2]
                 =\sum_{S\supseteq T}2^{-|S|} w_S .                 \tag{1}
$$
Indeed a centered variable $X_i-x_i$ becomes the sum of a constant and a free-bit term on a sampled face. The constant is the mean of the paired inputs minus $x_i$, of expectation zero and second moment $v_i/2$. The free coefficient is $\mathbf1_{\{i\in B\}}$, also of second moment $v_i/2$. In the squared coefficient at $T$, distinct monomials in the multiaffine expansion have vanishing cross terms from a centered constant on some index outside $T$. Independence across directions proves (1). Consequently
$$
 \begin{aligned}
 \mathbb E R(f)&=\sum_{d\ge2}(1-(d+1)2^{-d})w_S,\\
 \mathbb E D(f)&=\sum_{d\ge2}(d/2-1+2^{-d})w_S\le D/2,\\
 \mathbb E\sum_{i\in B}(\widehat f(i)-b_i)^2
                         &=\sum_{d\ge2}d\,2^{-d}w_S .
 \end{aligned}                                                     \tag{2}
$$
Here and below $d=|S|$ in label sums. In the last equality use the conditional mean for $T=\{i\}$, and remove the singleton terms of (1).

## 2. Improving the linear-term constant

First work with a fair sign $f$. Write $c_0,c_1,\ldots,c_n$ for the constant and linear coefficients. Set $A=\sum_{j=0}^n c_j^2=1-R(f)$ and, when $A>0$, let $u_j=c_j/\sqrt A$, $b=\sum u_j^4$. The [fourth and sixth moment calculation](../splitting/LOCALIZED.md) gives
$$
                1-b\le (3+\sqrt5)R(f).                             \tag{3}
$$
Here is the argument to make clear the normalization. For independent fair signs $Y_j$, put $X=\sum u_jY_j$ and $F=Y_0 f(Y_0Y_1,\ldots,Y_0Y_n)$. Then $\mathbb E FX=\sqrt A$. With $Q=X^2-1$ one has $v=\mathbb E Q^2=2(1-b)$ and
$$
  \mathbb E X^2 Q^2=10-26b+16\sum u_j^6\le5v ,
$$
by expanding the even moments. Since $F^2=1$, Cauchy–Schwarz gives
$v=\mathbb E[(X-\sqrt A F)(X+\sqrt A F)Q]\le\sqrt{R(f)}(\sqrt5+\sqrt A)\sqrt v$. This proves (3), including $v=0$.

Thus for $K_0=7/2+\sqrt5$,
$$
 \begin{aligned}
 \sum_{i\ge1}c_i^2(1-|c_i|)
 &\le A-A^{3/2}\sum_{j\ge0}|u_j|^3
 \le A(1-\sqrt A)+A^{3/2}(1-b) \le K_0 R(f).
 \end{aligned}                                                      \tag{4}
$$
We used $A/(1+\sqrt A)\le1/2$ and $|u_j|^3\ge u_j^4$. If $A=0$ the sum is zero.

For a biased sign $g$, use convexity of $3x^2-|x|^3$ on $[-1,1]$ under the conditional averages of the free bits in §1. This is $x^2(1-|x|)+2x^2$. After subtracting the quadratic and applying (2), (4),
$$
 \begin{aligned}
 \tfrac12\sum_i v_i h_i^2(1-h_i)
 &\le K_0\,\mathbb E R(f)+2\,\mathbb E\sum_{i\in B}(\widehat f(i)-b_i)^2\\
 &\le \sum_{d\ge2}\big[K_0(1-(d+1)2^{-d})+2d\,2^{-d}\big] w_S
 \le K_0 R .
 \end{aligned}
$$
In particular
$$
            \boxed{\displaystyle \sum_i v_i h_i^2(1-h_i)
                         \le (7+2\sqrt5)R.}                         \tag{5}
$$
With an AND of two inputs both positive with probability $p$, $R=4p^2(1-p)^2$ and the left side of (5) is $8p^3(1-p)^2$. Their ratio is $2p$ and tends to two. Thus the best constant lies between two and $7+2\sqrt5$. No assertion of equality at two is made.

Using (5) in the calculation of GATES §4 permits the improved parameters
$$
              s=2-1/(128\ln(64k)),\qquad z=1/64.                   \tag{6}
$$
Indeed the linear increase costs at most $(1/32+6(7+2\sqrt5)/128)R$ and the higher terms still cost at most $2R/31$. The total is below $R$. The directional estimate is unchanged with the new value of $2-s$. This reduces the degree threshold in GATES §5.

## 3. A bound at every fixed higher degree for all product biases

For every integer $d\ge2$,
$$
   \boxed{\displaystyle
     \sum_{|S|=d} v_S |b_S|^{2-1/d}
          \le 2^{d-1}(7+2\sqrt5)L_d\,D .}                          \tag{7}
$$
Here $L_d$ is as in GATES §5. In particular if $D=0$ the left side vanishes. The estimate uses the **excess** $D$, which can be much smaller than $I_x$ close to a dictator.

First work on the fair face with sign $f$. Put $M=\max_{j\ge0} c_j^2$. From (3), $b\le M/A$ yields $A-M\le(3+\sqrt5)R(f)$, also valid when $A=0$. We choose a real function $u$ agreeing with $f$ at all degrees at least two. It will have $\|u\|_2\le1$, every nonzero half-difference of absolute value at least one, and energy $W(u)=\sum_S |S|\widehat u(S)^2\le(7+2\sqrt5)D(f)$.

* If $M\ge1/4$, take $u=f-\chi$ with $\chi$ the signed constant or signed dictator in a direction achieving $M$, oriented so $\langle f,\chi\rangle=\sqrt M$. Then $\|u\|_2^2=2(1-\sqrt M)\le1$, and $u$ takes values in $\{0,\pm2\}$. Its degree-one energy is bounded by
$$
 (A-M)+(1-\sqrt M)^2
 \le (3+\sqrt5)R(f)+(1-M)/3
 \le [(3+\sqrt5)+(4+\sqrt5)/3]R(f).
$$
The higher levels contribute at most $2D(f)$ to energy since $d\le2(d-1)$ there. Adding these bounds and using $R(f)\le D(f)$ gives the claimed estimate.
* If $M<1/4$, take $u=f$. If $A\ge1/2$, then $b\le M/A\le1/2$ and $D(f)\ge R(f)\ge1/[2(3+\sqrt5)]$ by (3). This last bound also holds when $A<1/2$ since $R(f)>1/2$. Consequently $W(u)=V(f)+D(f)\le1+D(f)\le(7+2\sqrt5)D(f)$.

Apply the [clipping proof](../selection/ENDPOINT.md) to $u$ at degree $d\ge2$. The clipping argument uses the mean absolute value of each derivative only through its upper bound by its mean square, which holds for our $u$. It therefore gives
$\sum_{|S|=d}|\widehat f(S)|^{2-1/d}\le L_d(7+2\sqrt5)D(f)$.
Finally apply Jensen conditional on $S\subseteq B$ with probability $v_S/2^d$, sum over $S$, and use (2). This proves (7). The growth of the constant with $d$ obstructs summing it to obtain FEI directly.
