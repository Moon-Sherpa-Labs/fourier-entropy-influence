# Exact nonuniformity for a cap on the logarithmic price

The approximation in [CUTOFF](CUTOFF.md) removed small retention parameters. Here we instead cap the individual $\Omega$ terms in [BALL (2)](BALL.md) at a height $B\ge0$, obtaining $Y_f^{[B]}(q)$ and its $[0,Q]$ average $\mathcal Z^{[B]}(f)$. Use nats and $Q=2/3$. This section gives an explicit loss after integration over the biases. The fair adjacent-coefficient law in [ADDRESS](../neighbors/ADDRESS.md) uses a different sign with an extra selector and a flat branch.

Let $y$ be $k$ address bits, $x_j$ be independent data signs indexed by $j\in\{-1,1\}^k$, and
$$
               f_k(y,x)=x_y,\qquad
               c=\frac{\pi}{4}-\frac12+\frac{\ln2}{2}.
$$
The fair spectrum has one data bit and an arbitrary address subset, all $4^k$ coefficients of magnitude $2^{-k}$. Thus $I_k=1+k/2$, $H_k=2k\ln2$. The following limits hold:
$$
 \boxed{\begin{aligned}
   \lim_{B\to\infty}\liminf_{k\to\infty}
             \frac{\mathcal Z(f_k)-\mathcal Z^{[B]}(f_k)}{I_k}
   &=\lim_{B\to\infty}\limsup_{k\to\infty}
             \frac{\mathcal Z(f_k)-\mathcal Z^{[B]}(f_k)}{I_k}=Q c,\\
   \lim_{k\to\infty}\lim_{B\to\infty}
             \frac{\mathcal Z(f_k)-\mathcal Z^{[B]}(f_k)}{I_k}&=0 .
 \end{aligned}}                                                    \tag{1}
$$
The positive loss $Qc$ is about $0.4213$ nats per unit influence. This concerns the error, not the order of the suprema of the capped values. Monotone convergence of capped **values** for each sign immediately gives convergence of their all-dimension suprema to $W$.

## 1. Conditional law at a data mark

The total measure $u_T b^2$ in BALL (2), summed over data marks, is one. Only exterior labels $T$ consisting entirely of address bits contribute there. Fix address biases $z$ and write
$$
    r_j=\partial_T\prod_{\ell=1}^k(1+j_\ell z_\ell)/2^k
       \quad\text{meaning }\quad
    r_j=2^{-k}\prod_{\ell\in T}j_\ell
                 \prod_{\ell\notin T}(1+j_\ell z_\ell),\quad
    L_T=\sum_j r_j^2,\quad w_j=r_j^2/L_T .
$$
Use $w$ only for $u_T L_T>0$. Choose $T$ with probability $u_T L_T$ and $j$ by $w$. In this experiment $b=r_j$ and $a=\sum_{\ell\ne j}r_\ell X_\ell$ with $X_\ell$ the independent random **biases** of the other data signs. In particular no bias of the marked data bit occurs. Given $z$, the law of $T$ is a product, with membership probabilities $(1-z_i^2)/2$ and absence probabilities $m_i=(1+z_i^2)/2$. Without conditioning, $|T|\sim{\rm Bin}(k,q/2)$. Given $T,z$, the address of the data mark has independent bits, uniform on $T$ and with probabilities $(1\pm z_i)^2/(4m_i)$ off $T$. Hence
$$
  \max_j w_j\le 2^{-|T|},\qquad \mathbb E H(w)=k q c .              \tag{2}
$$
To compute the entropy, one site contributes $q\ln2/2$ on membership. On absence the endpoint contribution vanishes. For a uniform $z_i$, write $p=(1+z_i)^2/4$, $p'=(1-z_i)^2/4$ and $m=p+p'$. The weighted entropy is $\eta(p)+\eta(p')+m\ln m$, $\eta(s)=-s\ln s$. The mean of the first two terms is $4/9$. For the last term,
$$
 \int_0^1\frac{1+t^2}{2}\ln\frac{1+t^2}{2}\,dt
       =-\int_0^1 \frac{t^2+t^4/3}{1+t^2}\,dt
       =\pi/6-7/9 .
$$
Multiply the sum by $3q/2$ and add the membership term. This proves (2).

## 2. The size of the other data contributions

Write $R=a/\sqrt{L_T}$. Conditional on $z,T,j$ it has variance $(1-q)(1-w_j)\le1$ and mean zero. The upper bound of BALL and Jensen give
$$
     \mathbb E[\Omega(a/b)\mid z,T,j]\le
        -\ln w_j+2/3+\ln(1+3w_j/5).
$$
We also need a lower estimate, since the other data contributions are signed. Here is an elementary concentration argument.

For independent symmetric biases $X_\ell$ and weights $v_\ell=r_\ell/\sqrt{L_T}$ with $\ell\ne j$, $R=\sum v_\ell X_\ell$. If $\sum_{\ell\ne j}v_\ell^2\ge1/2$ and $h\ge\max_{\ell\ne j}|v_\ell|$, then
$$
                      \Pr(|R|\le h)\le C_1 h                       \tag{3}
$$
for an absolute constant. Indeed for $|t|\le1/h$, the individual characteristic functions are expectations of $\cos(tv_\ell X_\ell)$, nonnegative and at most $\exp(-t^2v_\ell^2/12)$ since $1-\cos u\ge u^2/4$ for $|u|\le1$ and $\mathbb E X_\ell^2=1-q\ge1/3$. Their product is at most $e^{-t^2/24}$. The function $\int_{-1}^1(1-|s|)e^{isu}ds=(\sin(u/2)/(u/2))^2$ is nonnegative and at least $1/2$ on $[-1,1]$. Apply it to $R/h$, take expectation and substitute $s=th$ to prove (3), for example with $C_1=2\sqrt{24\pi}$.

For each fixed $0<q\le Q$ the event $|T|\ge kq/4$ has probability tending to one by the binomial variance bound. There $\max |v_\ell|\le2^{-kq/8}$, and (3) applies for $h=e^{-\sqrt k}$ once $k$ is large enough. Outside $|R|\le h$ use $\Omega(a/b)\ge\ln(1+R^2/w_j)\ge-\ln w_j-2\sqrt k$. The expected information $-\ln w_j$ on the omitted small-$T$ event is at most $k\ln2$ times that event's probability by conditioning first on $T,z$. On the good $T$ event the small-$R$ exclusion costs at most $C_1 h k\ln2$ by conditioning also on $j$. Thus if $Y_{\rm data}$ denotes the data marks' part of $Y_{f_k}$,
$$
      \lim_{k\to\infty}Y_{\rm data}(q)/k=q c                         \tag{4}
$$
also at zero by direct evaluation. The upper estimate gives the uniform domination $0\le Y_{\rm data}(q)/k\le q c+2/k$. Integrating gives $\lim_k (Q I_k)^{-1}\int_0^Q Y_{\rm data}(q)dq=Qc$.

## 3. The cap

At any fixed finite $B$, the retained data contribution is at most $B$ since its marked mass is one. On an address bit, for any $q$,
$$
   \sum_T u_T b^2(\Omega(a/b)-B)_+
           \le e^{2/3-B}\sum_T u_T(a^2+b^2)=e^{2/3-B}
$$
at each exterior bias, since $(z-B)_+\le e^{z-B}$ and by BALL (1). Use the fair marked bit for the last Parseval equality. Thus the contribution to the normalized loss from the $k$ address bits is at most $2e^{2/3-B}$. Together with (4) this proves the first line of (1). For every fixed $k$ the same exponential estimate on all $2^k+k$ coordinates proves the reverse order.

This also excludes replacing the first moment of $\Omega$ by any uniform bound on a nonnegative increasing superlinear function of $\Omega$ whose ratio to its argument tends to infinity. Such a bound would imply vanishing normalized tail loss. The example still has $H_k/I_k<4\ln2$. A proof of the first-moment bound remains necessary.


## 4. Total prices on the same family

The following calculation separates the tail loss from the total price. It is independent of the use of (3) in the proof of (1). Use [AMPLITUDE](AMPLITUDE.md). We obtain
$$
 \boxed{\begin{aligned}
   \lim_k\mathcal X(f_k)/I_k &=4/3-\pi/6+(5/3)\ln2,\\
   \lim_k\mathcal Z(f_k)/I_k &=-7/6+\pi/3+(5/3)\ln2 .
 \end{aligned}}                                                    \tag{5}
$$
For the first line, at fixed $q$ the labels with one data bit contribute $q\,\mathbb E\sum_{j,T}u_T\eta(r_j^2)$ to $\bar G$. The labels with none contribute
$$
     (1-q)\,\mathbb E\sum_T u_T\eta(L_T)+O(1).
$$
Indeed their coefficients are $\sum_j r_j X_j$. Normalize by $\sqrt{L_T}$ and use second moment $1-q$ and fourth moment at most 3, by independence, symmetry and the bound $\mathbb E X_j^4\le1$ in the fourth-power expansion. The absolute expected entropy term of the normalized square is bounded by $1/e+3$ using $|\eta(z)|\le1/e+z^2$. Restore the factor $L_T$ and sum. Since $\sum_j\eta(r_j^2)=\eta(L_T)+L_T H(w)$, equation (2) now gives
$$
      \bar G(q)=k q c_0 + k q^2 c + O(1),\qquad
                       c_0=7/6-\pi/4+(\ln2)/2 .
$$
For the first term here, $L_T$ factors with one-site factors $m_i$ off $T$ and $1/2$ on $T$. Average the log of their reciprocal under the label law $u_T L_T$ using the same integral of $m\ln m$ as in §1. This gives $k q c_0$. Apply at $Q$, subtract $I_k/3$ after dividing by $Q$, and divide by $I_k$ to obtain the first line.

For the difference of the two lines we compute $J_{f_k}(q)$. The data marks contribute at most 2 by $\Gamma(a,b)\le 2b^2$. At a fixed address mark $i$, first use labels containing one data bit. Then $|a|=|b|$ and $\Gamma(a,b)=3b^2/2$. The total squared derivative weight of these labels is $q/2$ after averaging, since every data derivative has the other address indicator times a factor $1/2$ and there are two values of the distinguished address sign.

On labels with no data, leave out the marked address bit and use the law $u_T L_T$ of §1 on the other $k-1$ address bits. Let $R_+,R_-$ be independent sums of the data biases for the two values of the address bit, each with the same weights $r_j/\sqrt{L_T}$ computed on those $k-1$ bits. Homogeneity leaves precisely the expectation of
$$
              \Gamma((R_++R_-)/2,(R_+-R_-)/2).
$$
For each fixed $0<q\le Q$, this converges to $(1-q)\Upsilon/2$, where $\Upsilon=\mathbb E\Gamma(N_1,N_2)$ for two independent real standard normal variables.

Here are details of the limiting step. For bounded smooth test functions of the pair with bounded third derivatives replace each independent summand by a normal of the same variance. Taylor expansion through order two conditional on all other summands bounds the total error by a test-dependent constant times $\sum_j |r_j/\sqrt{L_T}|^3$, since first and second moments match and both types have bounded third absolute moments before weighting. The sum is at most $\max_j \sqrt{w_j}$, tending to zero in mean by (2) on $k-1$ bits. Both pairs have uniformly bounded fourth moments, so truncating the continuous quadratic-growth test outside a ball of radius $R$ with a continuous cutoff costs $O(R^{-2})$. Approximate the compactly supported test uniformly by convolution with a smooth density supported on a small ball. This justifies the replacement for the displayed test as well. The Gaussian sum and difference divided by two are independent with variance $(1-q)/2$ by orthogonal invariance.

Polar integration, using that the mean squared radius is two, gives for $|t|<1$
$$
 \mathbb E\frac{N_1^2N_2^2}{N_1^2+N_2^2+2tN_1 N_2}
        =\frac{(1-t^2)^{-1/2}-1}{2t^2}
$$
with the continuous value at zero. Indeed the angular average is half the average of $\sin^2\theta/(1+t\sin\theta)$. Divide the numerator and use that the mean reciprocal of $1+t\sin\theta$ is $(1-t^2)^{-1/2}$ by the tangent half-angle substitution after shifting sine to cosine. Integrate the nonnegative expression from the kernel identity of BALL §2 to get
$$
   \Upsilon=\frac34\int_{-1}^1
       \frac{\sqrt{1-t^2}-(1-t^2)}{t^2}\,dt=3-3\pi/4 .
$$
The last equality follows by integration by parts on $(0,1)$ and symmetry. Thus $J_{f_k}(q)/I_k\to 3q/2+(1-q)\Upsilon$ for positive $q$. It is bounded by 2, so the mean on $[0,Q]$ tends to $5/2-\pi/2$. Subtract to prove (5). In particular the part lost in (1) is a strictly positive fraction of the full limiting $\mathcal Z$ price.
