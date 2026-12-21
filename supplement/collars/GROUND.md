# Charging for the event that the Walsh label is nonempty

For [the matrices](MATRIX.md) with arbitrary finite weights $y_e\ge0$ we prove an operator estimate separating the constant vector from its orthogonal complement. It will give an upper bound for [a class of periodic weights](PERIODS.md). No bound on the maximum or variation of the input diagonal is assumed.

Identify ordinary Euclidean vectors with functions on the uniform cube by multiplying by $\sqrt N$. The inner product is now expectation. Put $P_0$ for projection onto constants, $P_+=1-P_0$ for the complementary projection and $V(x)=\sum_{e\ni x}e^{-y_e}$. For scalar $u$ write $b_i(u)=(u_+-u_-)/2$ as in [LOCAL](LOCAL.md), and $y_i(x)$ for the weight of the $i$ edge through $x$. In this normalization,
$$
 \langle u,B_k u\rangle=
 \mathbb E Vu^2+\sum_i\mathbb E( y_i+k-1)b_i(u)^2,\qquad
 I(u)=\sum_i\mathbb E b_i(u)^2 .
$$
In products with functions of all the bits take $b_i(u)$ constant along the pair. For $n\ge1$ put
$$
 \lambda=\min(1,\lambda_{\min}(B_{10})),\qquad t=\ln(1/\lambda).
$$
The potential is strictly positive, so $0<\lambda\le1$. We show
$$
 \boxed{\displaystyle
 B_{16}\ \succeq\ \tfrac{\lambda}{16}\,{\rm Id}+(t-10)_+P_+ .}    \tag{1}
$$
One cannot simply average a ground estimate with an estimate on $P_+$ with a fixed positive mixing weight. That would lose the coefficient one on $t$ as $t\to\infty$.

## 1. A weighted variance estimate

Set $r(x)=\min(1,V(x))$, $\mu=\mathbb E r(x)$, $T_0=\ln(1/\mu)$. We have $\mu\le2\lambda$. Indeed write $u=a+v$ with $a=\mathbb E u$ and $\mathbb E v=0$. Then $u^2\ge a^2/2-v^2$, so
$$
 \langle u,B_{10}u\rangle\ge \mu a^2/2-\mathbb E v^2+9I(u)
                               \ge(\mu/2)\mathbb E u^2
$$
by the Fourier variance bound. The cap at one does not affect the conclusion.

For any $u$ we claim
$$
       \sum_i\mathbb E(8+y_i)b_i(u)^2
                \ge (T_0-8)_+\operatorname{Var}u
                \ge (t-9)_+\operatorname{Var}u .                 \tag{2}
$$
To prove the first part assume $T_0\ge8$ and $\sigma^2=\operatorname{Var} u>0$. Set $h=\mathcal N^{-1}(u-\mathbb E u)$ on nonconstant Walsh modes, zero on the constant mode, and
$$
      g=\sum_i b_i(h)^2,\qquad
      m=\mathbb E g=\sum_{s\ne0}\widehat u(s)^2/|s|\le\sigma^2 .
$$
For this particular function of the derivatives one has
$$
            \operatorname{Ent}(g)\le2(\sigma^2-m).
$$
Use (3) of LOCAL on the vector with components $b_i(h)$ on the full cube. Its total energy is $\sum_{s\ne0}|s|(|s|-1)\widehat u(s)^2/|s|^2$, since the $i$th derivative drops the $i$th site. This subtraction of $m$ matters in the coefficient of $T_0$.

Here is the exponential estimate used with that entropy. Put $z=\ln(1/r)\ge0$. Then
$$
              \ln\mathbb E \exp\!\left(\frac{2T_0}{8+z}\right)
                             \le2+\frac9{T_0}.                    \tag{3}
$$
Indeed $\Pr(T_0-z>x)\le e^{-x}$ for $x\ge0$ by Markov. On $z\ge T_0/2$ the exponent is at most $2+4(T_0-z)_+/T_0$. Integrating the tail gives an expectation for the exponential of the second term at most $1+4/(T_0-4)\le1+8/T_0$. The remaining region has probability at most $e^{-T_0/2}$ and the exponential there is at most $e^{T_0/4}$. Thus the mean is at most $e^2(1+8/T_0)+e^{-T_0/4}\le e^2(1+9/T_0)$. This gives (3).

The entropy variational bound $\mathbb E g b\le\operatorname{Ent}(g)+m\ln\mathbb E e^b$ follows by Jensen under density $g/m$. Since $y_i\ge z$ for each $i$, (3) implies
$$
 \begin{split}
 2T_0\sum_i\mathbb E\frac{b_i(h)^2}{8+y_i}
 &\le 2(\sigma^2-m)+m(2+9/T_0)
 \le 2\sigma^2(1+9/(2T_0)).
 \end{split}
$$
Now $\sum_i\mathbb E b_i(u)b_i(h)=\sigma^2$ by the chosen inverse. Weighted Cauchy–Schwarz gives the lower bound $\sigma^2 T_0/(1+9/(2T_0))$ on the left side of (2). This implies (2), with the second comparison from $\mu\le2\lambda$.

## 2. Retaining the price of the constant mode

By homogeneity normalize $\mathbb E u^2=1$ and take $a=\mathbb E u\ge0$ by changing the overall sign. If $t\le10$, the ground estimate alone proves (1). If $\sigma^2\ge\lambda$, (2) and one additional unit of $I(u)$ suffice. Suppose then $t>10$ and $\sigma^2<\lambda=e^{-t}$.

Clip $u$ to $[a/2,3a/2]$ and call the result $w$. Let $b=u-w+a/2$. Both $w$ and $b$ are nondecreasing functions of $u$, so on every edge their increments have nonnegative product. Also $|b|\le|u|$ pointwise, and $\|b\|_2\ge a/2-\sigma\ge1/4$, since $|u-w|\le|u-a|$. These facts give
$$
 \langle u,B_{10}u\rangle
       \ge \langle b,B_{10}b\rangle
                        +\sum_i\mathbb E(8+y_i)b_i(w)^2
       \ge \lambda/16+(t-9)\operatorname{Var} w .                \tag{4}
$$
The constant part has been charged to a different function using the actual edge inequality.

It remains to control the variance lost in clipping. With $v=u-a$,
$$
  \sigma^2-\operatorname{Var}w
    \le\mathbb E v^2\mathbf1_{\{|v|>a/2\}}
             +(\mathbb E(w-a))^2
    \le 2\mathbb E v^2\mathbf1_{\{|v|>a/2\}} .
$$
Indeed $\mathbb E(w-a)=\mathbb E(w-u)$, so the square of the mean is bounded by the lost tail second moment. For $\sigma=0$ the loss is zero. Otherwise on that tail $v^2/\sigma^2\ge e^t/8$ since $a^2=1-\sigma^2\ge1/2$. Outside the tail the integrand $v^2\ln(v^2/\sigma^2)$ is at least $-\sigma^2/e$. By (3) of LOCAL applied to $v$,
$$
   \mathbb E v^2\mathbf1_{\{|v|>a/2\}}
       \le \frac{2 I(u)+\sigma^2/e}{t-\ln8}.
$$
Thus $(t-9)(\sigma^2-\operatorname{Var}w)\le(4+2/e)I(u)<6I(u)$ for positive energy. Adding $6\mathcal N$ to (4) proves (1), with the constant case included by the zero-loss observation.

This proof uses only finite weights. Infinite choices used to minimize the edge formulas in MATRIX are approached after proving the relevant inequality for every finite assignment. The case of an empty cube is handled directly, without defining $T_0$.
