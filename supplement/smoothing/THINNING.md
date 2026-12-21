# Smoothed derivatives at a fixed retention probability

**A direct upper-bound reduction for review.** The [public abstract on noisy generalized influences](https://aixiv.online/abs/2611.01208) discusses a related cross-entropy question. The argument below uses the ratio of two different norms of the same smoothed derivative, with a quantitative comparison and a list test. It is self-contained. Neither the norm-ratio estimate needed for finiteness nor the list test is proved universally here.

## 1. Joint law of a center and a thinned Fourier label

Write $f:\{-1,1\}^n\to\{-1,1\}$ and use $\chi_S(x)=\prod_{i\in S}x_i$, $a_S=\widehat f(S)$ and $p_S=a_S^2$. For $0<q<1$, put $\rho=\sqrt{1-q}$,
$$
 g_T(x)=\sum_{S\supseteq T} a_S \rho^{|S|-|T|}\chi_{S\setminus T}(x),
 \quad s_T=\mathbb E_x g_T^2,\quad u_T=\mathbb E_x|g_T|,
 \quad \nu(T)=q^{|T|}s_T.
$$
Here $g_T$ is obtained by averaging the signed derivative $D_T f=\mathbb E_{y_T}[\chi_T(y)f(y)]$ over independent flips of its remaining inputs of probability $(1-\rho)/2$. This gives $|g_T|\le1$. By Parseval, $\nu$ is the probability law obtained by drawing $S\sim p$ and retaining each of its members independently with probability $q$. In particular $\mathbb E_\nu |T|=qI$.

The normalization also holds at every center.
$$
                     \sum_T q^{|T|}g_T(x)^2=1\qquad\text{for every }x.       \tag{1}
$$
Indeed, with the center $x$ fixed, sample independent signs $Y_i$ with means $\rho x_i$. The products of $(Y_i-\rho x_i)/\sqrt q$ are an orthonormal basis, and expanding $f(Y)$ gives coefficients $q^{|T|/2}g_T(x)$. Use $f(Y)^2=1$. Thus we may first choose a uniform center $X$ and then draw $T$ with probabilities $\pi_x(T)=q^{|T|}g_T(x)^2$. The conditional density of $X$ given $T$ relative to uniform is $g_T^2/s_T$. Omit zero-mass terms everywhere below.

## 2. A norm-ratio bound

Set $R_q=\sum_T\nu(T)\log_2(u_T/s_T)$ and $H_q=H(\nu)$. Then
$$
 \boxed{\quad
 \frac{H_q+q I\log_2 q}{2}-\frac{1-q}{\ln2} I
 \ \le R_q\le\ \frac{H_q+q I\log_2 q}{2}.
 \quad}                                                        \tag{2}
$$
We give all details of the comparison. For any real function $g$ on a uniform cube with $s=\mathbb E g^2>0$, define
$$
 \mathcal E(g)=\sum_A |A|\widehat g(A)^2,\qquad
 L(g)=\mathbb E g^2\log_2(g^2/s).
$$
The inequalities
$$
               0\le \log_2\frac{\sqrt{s}}{\mathbb E|g|}
                  \le\frac{L(g)}{2s}
                  \le\frac{\mathcal E(g)}{s\ln2}
$$
follow from Cauchy-Schwarz, Jensen for $-\log$ with weights $g^2/s$ and the two-point logarithmic Sobolev inequality. For a proof of the last step, entropy of a density relative to a product law is at most the sum of coordinate conditional relative entropies, by the entropy chain rule and conditioning on all other bits. On a single bit with values $a,b$ replace them by their absolute values, which can only reduce the squared difference. Put $z=|a^2-b^2|/(a^2+b^2)$ when the denominator is positive. The relative entropy in nats after normalization is
$$
 \tfrac12[(1+z)\ln(1+z)+(1-z)\ln(1-z)]\le1-\sqrt{1-z^2}.
$$
Differentiate using $\operatorname{atanh}z\le z/\sqrt{1-z^2}$, itself verified by differentiation from zero. Multiplying by the mass $(a^2+b^2)/2$ bounds the entropy by $(a-b)^2/2$, which is twice the edge energy. The all-zero case is immediate. Summing proves $L(g)\le2\mathcal E(g)/\ln2$.

Now
$$
 \sum_T q^{|T|}\mathcal E(g_T)
  =\sum_S p_S\sum_{T\subseteq S}q^{|T|}(1-q)^{|S|-|T|}(|S|-|T|)
  =(1-q) I .
$$
Also $\sum_T\nu(T)\log_2(1/s_T)=H_q+qI\log_2 q$. Subtract the bound for the mean log ratio $\sqrt{s_T}/u_T$ to obtain (2). The very same proof gives
$$
              I(X;T)=\sum_T q^{|T|} L(g_T)\le (2/\ln2)(1-q) I. \tag{3}
$$
Thus using the averaged label law instead of the mean of the biased spectral entropies costs at most a linear term.

Averaging the entropy of $S$ restricted to a random coordinate set of density $q$ gives at least $qH(f)$ by the chain rule in a fixed order, since fewer previous labels are conditioned on. Conditioning on that random set can only reduce $H_q$. The other direction follows by generating $T$ given $S$. Hence
$$
 qH(f)\le H_q\le H(f)+h_2(q)I .
$$
In particular
$$
 H(f)\le\frac{2}{q} R_q+
 \left(\log_2(1/q)+\frac{2(1-q)}{q\ln 2}\right)I.                \tag{4}
$$
At $q=1/2$ the coefficients are $4$ and $1+2/\ln 2$. The [stronger thinning inequality](CONTAINMENT.md) improves the second coefficient to $2/\ln 2$. Conversely $2R_q\le H(f)-(1-q)I\log_2(1-q)$. This establishes equivalence of finite bounds for any fixed $q\in(0,1)$.

## 3. What integrality would have to control

At the unsmoothed endpoint $\rho=1$, every derivative of positive order $k$ takes values in $2^{1-k}\mathbb Z$. Consequently its first absolute moment divided by its second moment is at most $2^{k-1}$. Smoothing need not preserve that bound. Define the excess
$$
 B_q=\mathbb E_\nu\left[\log_2(u_T/s_T)-|T|\right]_+ ,
$$
where the positive part is applied **inside** the expectation. Then $R_q\le B_q+qI$ and $B_q\le R_q$, because $s_T\le u_T$. Thus finite $B_q/I$ would suffice, with (4) giving an explicit constant.

One may weaken a pointwise bound even further. For fixed $K<\infty$ it suffices that some fixed $\delta>0$ always satisfy
$$
        \nu\{T:u_T/s_T\le 2^{K I(f)}\}\ge\delta .                \tag{5}
$$
The laws, both norms and their ratio factor on products of functions, and $I$ adds. Apply (5) to independent copies of a fixed sign. If $R_q>K I$, the weak law makes the probability tend to zero, a contradiction. Conversely a mean bound implies a test of this form by Markov with a doubled constant. No lower bound on every individual label is required.

## 4. Tests that fail

**One nonempty label can be arbitrarily bad.** Let $f(x,y)=x$ if all $r$ other bits $y$ are $+1$ and $f=1$ otherwise. For the label consisting of $x$ alone, $D_{\{x\}} f$ is the event indicator, and
$$
 u_{\{x\}}=2^{-r},\qquad s_{\{x\}}=((1+\rho^2)/4)^r,\qquad
 u_{\{x\}}/s_{\{x\}}=(2/(2-q))^r .
$$
The ratio diverges at every fixed $q>0$. Its weight is only $q s_{\{x\}}$. The ratio $H/I$ of this family tends to four since it is a point flip up to a change of input signs.

**A large-degree term need not incur a multiplicity loss.** For a character on $d$ designated bits, $|g_T|=\rho^{d-|T|}$ for $T$ inside these bits. The law is binomial thinning and $R_q=-(1-q)d\log_2(1-q)/2$. In particular the argument counts its mean unretained degree rather than the number of all its subsets. The geometric averaging in $R_q$ matters.

**Replacing the mean of logarithms by a single logarithm can fail severely.** The replacement would be
$$
        \log_2\mathbb E_\nu(u_T/s_T)
           =\log_2\sum_T q^{|T|}u_T .
$$
Here $u_T\ge|\widehat f(T)|$. For majority on $n=2a+1$ bits and $|T|=2j+1$, the absolute coefficient is
$$
 |\widehat f(T)|=\frac{\binom{2a}a}{4^a}
                     \frac{\binom aj}{\binom{2a}{2j}} .
$$
Indeed the derivative in one of those bits is the tie indicator on the others. On a tie the sum of all order-$2j$ products is the coefficient of $z^{2j}$ in $(1+z)^a(1-z)^a$. Averaging this over the $\binom{2a}{2j}$ subsets proves the formula. Thus
$$
 \sum_T q^{|T|}u_T\ge
   q\,\frac{\binom{2a}a}{4^a}(1+q^2)^a ,
$$
since $\binom{2a+1}{2j+1}/\binom{2a}{2j}\ge1$. The central binomial fraction is at least $1/(2a+1)$ by averaging, and at most $1/\sqrt{a+1}$ by induction. Consequently the log of this sum grows linearly in $n$ while $I(f)=(2a+1)\binom{2a}a/4^a=O(\sqrt n)$. This refutes a proposed shortcut, not the geometric-mean estimate.

**Open step.** Control the upper tail of the *log* ratio under $\nu$ without replacing it by the arithmetic average of the ratios. The preceding examples require preserving its coupling to the actual label probabilities.
